# ruff: noqa: INP001
import importlib.util
import sys
import types

import pytest
from rdkit import Chem
from scipy.spatial import KDTree

if importlib.util.find_spec("Bio") is None:
    for _mod in ("Bio", "Bio.Align"):
        sys.modules.setdefault(_mod, types.ModuleType(_mod))
    sys.modules["Bio"].Align = sys.modules["Bio.Align"]
if importlib.util.find_spec("chembl_structure_pipeline") is None:
    for _mod in (
        "chembl_structure_pipeline",
        "chembl_structure_pipeline.exclude_flag",
        "chembl_structure_pipeline.standardizer",
    ):
        sys.modules.setdefault(_mod, types.ModuleType(_mod))
    sys.modules["chembl_structure_pipeline.exclude_flag"].exclude_flag = (
        lambda *_a, **_kw: False
    )
    sys.modules["chembl_structure_pipeline.standardizer"].standardize_mol = (
        lambda m: m
    )
if importlib.util.find_spec("mashumaro") is None:
    for _mod in ("mashumaro", "mashumaro.mixins", "mashumaro.mixins.dict"):
        sys.modules.setdefault(_mod, types.ModuleType(_mod))
    sys.modules["mashumaro.mixins.dict"].DataClassDictMixin = type(
        "DataClassDictMixin", (), {}
    )
if importlib.util.find_spec("sklearn") is None:
    for _mod in ("sklearn", "sklearn.neighbors"):
        sys.modules.setdefault(_mod, types.ModuleType(_mod))
    sys.modules["sklearn.neighbors"].KDTree = KDTree

from boltz.data.parse.schema import parse_boltz_schema  # noqa: E402
from boltz.data.write.pdb import to_pdb  # noqa: E402


@pytest.mark.parametrize("boltz2", [False, True])
def test_smiles_two_letter_elements_stay_within_four_chars(boltz2: bool) -> None:
    """Verify 2-letter elements in >=100-atom SMILES stay within 4 characters."""
    cl_peptide = (
        "C[C@@H]1NC(=O)CNC(=O)[C@@H]2CCCN2C(=O)[C@H](Cc2ccc(Cl)cc2)"
        + "NC(=O)[C@H](CC(C)C)" * 6
        + "NC1=O"
    )
    tms_peptide = (
        "C[C@@H]1NC(=O)CNC(=O)[C@@H]2CCCN2C(=O)[C@H](Cc2ccc([Si](C)(C)C)cc2)"
        + "NC(=O)[C@H](CC(C)C)" * 2
        + "NC1=O"
    )
    for smi, expected in ((cl_peptide, "CL1"), (tms_peptide, "SI1")):
        target = parse_boltz_schema(
            "lig", {"sequences": [{"ligand": {"id": "L", "smiles": smi}}]}, {}, None, boltz2
        )
        mol_names = [a.GetProp("name") for a in target.extra_mols["LIG1"].GetAtoms()]
        assert expected in mol_names
        assert all(len(n) <= 4 for n in mol_names)
        assert len(mol_names) == len(set(mol_names))
        pdb_str = to_pdb(target.structure, boltz2=boltz2)
        assert expected in pdb_str


def test_smiles_atom_names_are_canonical_and_reject_true_overflow() -> None:
    """Verify canonical per-element atom naming and >4-character overflow check."""
    base = "Clc1ccc(Br)c(C(=O)NCCO)c1"
    permuted = Chem.MolToSmiles(Chem.MolFromSmiles(base), doRandom=True)
    t1 = parse_boltz_schema(
        "a", {"sequences": [{"ligand": {"id": "L", "smiles": base}}]}, {}, None, True
    )
    t2 = parse_boltz_schema(
        "b", {"sequences": [{"ligand": {"id": "L", "smiles": permuted}}]}, {}, None, True
    )
    adj1 = {
        a.GetProp("name"): (
            a.GetSymbol(),
            sorted(nb.GetProp("name") for nb in a.GetNeighbors()),
        )
        for a in t1.extra_mols["LIG1"].GetAtoms()
    }
    adj2 = {
        a.GetProp("name"): (
            a.GetSymbol(),
            sorted(nb.GetProp("name") for nb in a.GetNeighbors()),
        )
        for a in t2.extra_mols["LIG1"].GetAtoms()
    }
    assert adj1 == adj2
    assert adj1["CL1"][0] == "Cl"
    assert adj1["BR1"][0] == "Br"

    too_many_cl = "Cl" + "C(Cl)" * 99
    with pytest.raises(ValueError, match="CL100"):
        parse_boltz_schema(
            "ovf",
            {"sequences": [{"ligand": {"id": "L", "smiles": too_many_cl}}]},
            {},
            None,
            True,
        )
