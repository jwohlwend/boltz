import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from boltz.data import const
from boltz.data.parse.schema import (
    ParsedAtom,
    ParsedChain,
    ParsedResidue,
    parse_boltz_schema,
    token_spec_to_ids,
)


def _make_ala_mol() -> Chem.Mol:
    """Create a minimal in-memory RDKit molecule for ALA with named ref atoms."""
    mol = Chem.MolFromSmiles("CC(N)C(=O)O")
    mol = AllChem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=0)
    mol = AllChem.RemoveHs(mol)

    # Atom order in SMILES "CC(N)C(=O)O": CB(0), CA(1), N(2), C(3), O(4), OXT(5)
    atom_names = ["CB", "CA", "N", "C", "O", "OXT"]
    for atom, name in zip(mol.GetAtoms(), atom_names):
        atom.SetProp("name", name)
    return mol


def _make_dummy_polymer_chain(
    num_residues: int,
    chain_type: int = const.chain_type_ids["PROTEIN"],
) -> ParsedChain:
    residues = [
        ParsedResidue(
            name="ALA",
            type=0,
            idx=i,
            atoms=[],
            bonds=[],
            orig_idx=None,
            atom_center=0,
            atom_disto=0,
            is_standard=True,
            is_present=True,
        )
        for i in range(num_residues)
    ]
    return ParsedChain(
        entity="0",
        type=chain_type,
        residues=residues,
        cyclic_period=0,
    )


def _make_dummy_ligand_chain(atom_names: list[str]) -> ParsedChain:
    atoms = [
        ParsedAtom(
            name=name,
            element=6,
            charge=0,
            coords=(0.0, 0.0, 0.0),
            conformer=(0.0, 0.0, 0.0),
            is_present=True,
            chirality=0,
        )
        for name in atom_names
    ]
    residue = ParsedResidue(
        name="LIG1",
        type=0,
        idx=0,
        atoms=atoms,
        bonds=[],
        orig_idx=None,
        atom_center=0,
        atom_disto=0,
        is_standard=False,
        is_present=True,
    )
    return ParsedChain(
        entity="1",
        type=const.chain_type_ids["NONPOLYMER"],
        residues=[residue],
        cyclic_period=0,
    )


def _base_schema(constraints: list[dict]) -> dict:
    return {
        "version": 1,
        "sequences": [
            {
                "protein": {
                    "id": "A",
                    "sequence": "AAAAA",
                    "msa": "empty",
                }
            },
            {
                "ligand": {
                    "id": "B",
                    "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
                }
            },
        ],
        "constraints": constraints,
    }


def test_token_spec_to_ids_valid_polymer_bounds() -> None:
    """Valid 1-based polymer indices resolve to 0-based residue indices."""
    chains = {"A": _make_dummy_polymer_chain(5)}
    chain_to_idx = {"A": 0}
    atom_idx_map: dict[tuple[str, int, str], tuple[int, int, int]] = {}

    assert token_spec_to_ids("A", 1, chain_to_idx, atom_idx_map, chains) == (0, 0)
    assert token_spec_to_ids("A", 5, chain_to_idx, atom_idx_map, chains) == (0, 4)
    assert token_spec_to_ids(
        "A", np.int64(3), chain_to_idx, atom_idx_map, chains
    ) == (0, 2)


@pytest.mark.parametrize("bad_index", [0, -1, -10, 6, 9999])
def test_token_spec_to_ids_out_of_range_polymer_raises(bad_index: int) -> None:
    """Out-of-range, zero, and negative polymer residue indices raise ValueError."""
    chains = {"A": _make_dummy_polymer_chain(5)}
    chain_to_idx = {"A": 0}

    with pytest.raises(ValueError, match=r"out of range.*'A'.*1\.\.5"):
        token_spec_to_ids("A", bad_index, chain_to_idx, {}, chains)


@pytest.mark.parametrize("bad_value", ["CA", "1", 1.5, True, False])
def test_token_spec_to_ids_non_integer_polymer_raises(bad_value: object) -> None:
    """Non-integer or boolean residue specs on polymer chains raise TypeError."""
    chains = {"A": _make_dummy_polymer_chain(5)}
    chain_to_idx = {"A": 0}

    with pytest.raises(TypeError, match="expected a 1-based integer index"):
        token_spec_to_ids("A", bad_value, chain_to_idx, {}, chains)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    "chain_type",
    [
        const.chain_type_ids["PROTEIN"],
        const.chain_type_ids["DNA"],
        const.chain_type_ids["RNA"],
    ],
)
def test_token_spec_to_ids_all_polymer_types_checked(chain_type: int) -> None:
    """Bounds checks apply to protein, DNA, and RNA polymer chains."""
    chains = {"P": _make_dummy_polymer_chain(3, chain_type=chain_type)}
    chain_to_idx = {"P": 0}

    assert token_spec_to_ids("P", 3, chain_to_idx, {}, chains) == (0, 2)
    with pytest.raises(ValueError, match=r"out of range.*'P'.*1\.\.3"):
        token_spec_to_ids("P", 4, chain_to_idx, {}, chains)


def test_token_spec_to_ids_nonpolymer_ligand_atom() -> None:
    """Valid non-polymer atom names resolve and invalid names raise ValueError."""
    chains = {"B": _make_dummy_ligand_chain(["C1", "O1"])}
    chain_to_idx = {"B": 1}
    atom_idx_map = {
        ("B", 0, "C1"): (1, 5, 25),
        ("B", 0, "O1"): (1, 5, 26),
    }

    assert token_spec_to_ids("B", "C1", chain_to_idx, atom_idx_map, chains) == (1, 25)
    assert token_spec_to_ids("B", "O1", chain_to_idx, atom_idx_map, chains) == (1, 26)

    with pytest.raises(ValueError, match="not found in non-polymer chain 'B'"):
        token_spec_to_ids("B", "NO_ATOM", chain_to_idx, atom_idx_map, chains)


def test_token_spec_to_ids_unknown_chain_raises() -> None:
    """Referencing an unknown chain raises ValueError."""
    chains = {"A": _make_dummy_polymer_chain(5)}
    with pytest.raises(ValueError, match="Chain 'Z' not found"):
        token_spec_to_ids("Z", 1, {"A": 0}, {}, chains)


def test_parse_boltz_schema_valid_pocket_constraint() -> None:
    """Valid polymer pocket contacts parse cleanly into 0-based indices."""
    ccd = {"ALA": _make_ala_mol()}
    schema = _base_schema(
        [
            {
                "pocket": {
                    "binder": "B",
                    "contacts": [["A", 1], ["A", 5]],
                    "max_distance": 6.0,
                }
            }
        ]
    )

    target = parse_boltz_schema("valid_pocket", schema, ccd=ccd, boltz_2=True)
    assert target.record.inference_options is not None
    assert target.record.inference_options.pocket_constraints == [
        (1, [(0, 0), (0, 4)], 6.0, False)
    ]


@pytest.mark.parametrize("boltz_2", [False, True])
@pytest.mark.parametrize("bad_index", [0, -1, 6, 9999])
def test_parse_boltz_schema_pocket_out_of_range_raises(
    *,
    boltz_2: bool,
    bad_index: int,
) -> None:
    """Out-of-range pocket residue index raises ValueError instead of being ignored."""
    ccd = {"ALA": _make_ala_mol()}
    schema = _base_schema(
        [
            {
                "pocket": {
                    "binder": "B",
                    "contacts": [["A", bad_index]],
                    "max_distance": 6.0,
                }
            }
        ]
    )

    with pytest.raises(ValueError, match=r"out of range.*'A'.*1\.\.5"):
        parse_boltz_schema("bad_pocket", schema, ccd=ccd, boltz_2=boltz_2)


def test_parse_boltz_schema_valid_ligand_pocket_contact() -> None:
    """Valid ligand atom pocket contacts continue to parse without error."""
    ccd = {"ALA": _make_ala_mol()}
    # Determine a valid generated atom name on the SMILES ligand first
    base_target = parse_boltz_schema(
        "probe", _base_schema([]), ccd=ccd, boltz_2=True
    )
    ligand_chain = base_target.structure.chains[1]
    atom_start = int(ligand_chain["atom_idx"])
    ligand_atom_name = str(base_target.structure.atoms[atom_start]["name"])

    schema = _base_schema(
        [
            {
                "pocket": {
                    "binder": "A",
                    "contacts": [["B", ligand_atom_name]],
                    "max_distance": 6.0,
                }
            }
        ]
    )

    target = parse_boltz_schema("ligand_pocket", schema, ccd=ccd, boltz_2=True)
    assert target.record.inference_options is not None
    assert target.record.inference_options.pocket_constraints == [
        (0, [(1, atom_start)], 6.0, False)
    ]


def test_parse_boltz_schema_contact_constraint_bounds() -> None:
    """Contact constraints validate polymer residue indices via token_spec_to_ids."""
    ccd = {"ALA": _make_ala_mol()}
    valid_schema = _base_schema(
        [
            {
                "contact": {
                    "token1": ["A", 1],
                    "token2": ["A", 5],
                    "max_distance": 6.0,
                }
            }
        ]
    )
    target = parse_boltz_schema("valid_contact", valid_schema, ccd=ccd, boltz_2=True)
    assert target.record.inference_options is not None
    assert target.record.inference_options.contact_constraints == [
        ((0, 0), (0, 4), 6.0, False)
    ]

    invalid_schema = _base_schema(
        [
            {
                "contact": {
                    "token1": ["A", 1],
                    "token2": ["A", 99],
                    "max_distance": 6.0,
                }
            }
        ]
    )
    with pytest.raises(ValueError, match=r"out of range.*'A'.*1\.\.5"):
        parse_boltz_schema("bad_contact", invalid_schema, ccd=ccd, boltz_2=True)
