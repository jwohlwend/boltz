from pathlib import Path

from rdkit import Chem

from boltz.data.parse.mmcif import compute_interfaces, parse_mmcif
from boltz.data.parse.pdb import parse_pdb

_MINIMAL_DIMER_CIF = """data_TEST
_entry.id TEST
loop_
_entity.id
_entity.type
1 polymer
2 polymer
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_strand_id
1 polypeptide(L) A
2 polypeptide(L) B
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 ALA
2 1 ALA
loop_
_struct_asym.id
_struct_asym.entity_id
A 1
B 2
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N  N  . ALA A 1 1 ? 0.000 0.000 0.000 1.00 20.00 1 ALA A N  1
ATOM 2 C  CA . ALA A 1 1 ? 1.458 0.000 0.000 1.00 20.00 1 ALA A CA 1
ATOM 3 C  C  . ALA A 1 1 ? 2.009 1.420 0.000 1.00 20.00 1 ALA A C  1
ATOM 4 O  O  . ALA A 1 1 ? 1.251 2.390 0.000 1.00 20.00 1 ALA A O  1
ATOM 5 C  CB . ALA A 1 1 ? 1.986 -0.770 -1.210 1.00 20.00 1 ALA A CB 1
ATOM 6 N  N  . ALA B 2 1 ? 3.500 0.000 0.000 1.00 20.00 1 ALA B N  1
ATOM 7 C  CA . ALA B 2 1 ? 4.958 0.000 0.000 1.00 20.00 1 ALA B CA 1
ATOM 8 C  C  . ALA B 2 1 ? 5.509 1.420 0.000 1.00 20.00 1 ALA B C  1
ATOM 9 O  O  . ALA B 2 1 ? 4.751 2.390 0.000 1.00 20.00 1 ALA B O  1
ATOM 10 C CB . ALA B 2 1 ? 5.486 -0.770 -1.210 1.00 20.00 1 ALA B CB 1
"""

_MINIMAL_DIMER_PDB = """\
SEQRES   1 A    1  ALA
SEQRES   1 B    1  ALA
ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N
ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 20.00           C
ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00 20.00           C
ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00 20.00           O
ATOM      5  CB  ALA A   1       1.986  -0.770  -1.210  1.00 20.00           C
TER
ATOM      6  N   ALA B   1       3.500   0.000   0.000  1.00 20.00           N
ATOM      7  CA  ALA B   1       4.958   0.000   0.000  1.00 20.00           C
ATOM      8  C   ALA B   1       5.509   1.420   0.000  1.00 20.00           C
ATOM      9  O   ALA B   1       4.751   2.390   0.000  1.00 20.00           O
ATOM     10  CB  ALA B   1       5.486  -0.770  -1.210  1.00 20.00           C
TER
END
"""


def _make_ala_mol() -> Chem.Mol:
    mol = Chem.MolFromSmiles("CC(N)C(=O)O")
    for atom, name in zip(mol.GetAtoms(), ["CB", "CA", "N", "C", "O", "OXT"]):
        atom.SetProp("name", name)
        atom.SetProp("leaving_atom", "1" if name == "OXT" else "0")
    return mol


def test_parse_mmcif_compute_interfaces_enabled(tmp_path: Path) -> None:
    """Verify parse_mmcif computes interfaces when compute_interfaces=True."""
    cif_path = tmp_path / "dimer.cif"
    cif_path.write_text(_MINIMAL_DIMER_CIF)
    mols = {"ALA": _make_ala_mol()}
    expected_chains = 2

    parsed = parse_mmcif(
        str(cif_path),
        mols=mols,
        use_assembly=False,
        compute_interfaces=True,
    )
    assert len(parsed.data.chains) == expected_chains
    assert len(parsed.data.interfaces) == 1
    assert parsed.info.num_interfaces == 1
    assert tuple(parsed.data.interfaces[0].tolist()) == (0, 1)

    parsed_no_iface = parse_mmcif(
        str(cif_path),
        mols=mols,
        use_assembly=False,
        compute_interfaces=False,
    )
    assert len(parsed_no_iface.data.interfaces) == 0
    assert parsed_no_iface.info.num_interfaces == 0

    # Module-level compute_interfaces helper remains importable and callable.
    direct = compute_interfaces(parsed.data.atoms, parsed.data.chains)
    assert direct.tolist() == parsed.data.interfaces.tolist()


def test_parse_pdb_compute_interfaces_default(tmp_path: Path) -> None:
    """Verify parse_pdb works with default compute_interfaces=True."""
    pdb_path = tmp_path / "dimer.pdb"
    pdb_path.write_text(_MINIMAL_DIMER_PDB)
    expected_chains = 2

    parsed = parse_pdb(
        str(pdb_path),
        mols={"ALA": _make_ala_mol()},
        use_assembly=False,
    )
    assert len(parsed.data.chains) == expected_chains
    assert len(parsed.data.interfaces) == 1
    assert parsed.info.num_interfaces == 1
