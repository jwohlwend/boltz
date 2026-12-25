# ruff: noqa: INP001, ANN001, ANN003, ANN202
import importlib.util
from pathlib import Path
import sys
import types

import pytest
from rdkit import Chem
from scipy.spatial import KDTree

if importlib.util.find_spec("mashumaro") is None:
    for _m in ("mashumaro", "mashumaro.mixins", "mashumaro.mixins.dict"):
        sys.modules.setdefault(_m, types.ModuleType(_m))
    sys.modules["mashumaro.mixins.dict"].DataClassDictMixin = type("D", (), {})
if importlib.util.find_spec("sklearn") is None:
    class _KDT(KDTree):
        def __init__(self, data, **_kw) -> None:
            super().__init__(data)

        def query_radius(self, x, r):
            return self.query_ball_point(x, r)

    for _m in ("sklearn", "sklearn.neighbors"):
        sys.modules.setdefault(_m, types.ModuleType(_m))
    sys.modules["sklearn.neighbors"].KDTree = _KDT

from boltz.data import const  # noqa: E402
from boltz.data.parse.mmcif import parse_mmcif  # noqa: E402
from boltz.data.parse.mmcif_with_constraints import parse_mmcif as parse_wc  # noqa: E402
from boltz.data.parse.pdb import parse_pdb  # noqa: E402

_CIF_HDR = (
    "loop_\n_atom_site.type_symbol\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n"
    "_atom_site.auth_asym_id\n_atom_site.label_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
)


def _mols() -> dict[str, Chem.Mol]:
    out: dict[str, Chem.Mol] = {}
    for res in ("GLY", "ALA"):
        rw, conf = Chem.RWMol(), Chem.Conformer(len(const.ref_atoms[res]))
        for i, name in enumerate(const.ref_atoms[res]):
            at = Chem.Atom({"N": 7, "C": 6, "O": 8}[name[0]])
            at.SetProp("name", name)
            rw.AddAtom(at)
            conf.SetAtomPosition(i, (float(i), 0.0, 0.0))
        mol = rw.GetMol()
        mol.AddConformer(conf, assignId=True)
        out[res] = mol
    return out


@pytest.mark.parametrize("parser", [parse_mmcif, parse_wc])
def test_empty_and_pymol_multiblock_mmcif(tmp_path: Path, parser) -> None:
    """Empty or water-only CIFs raise ValueError; PyMOL/Phenix CIFs parse."""
    for i, bad in enumerate(("#\n", "data_e\n", f"data_w\n{_CIF_HDR}O O HOH A . 1 2 3\n")):
        p = tmp_path / f"b{i}.cif"
        p.write_text(bad)
        with pytest.raises(ValueError, match="No "):
            parser(str(p), mols=_mols(), use_assembly=False)
    ok = tmp_path / "pymol.cif"
    ok.write_text(
        f"data_h\n_entry.id h\ndata_m\n{_CIF_HDR}N N GLY A 1 0 0 0\nC CA GLY A 1 1 0 0\n"
        "C C GLY A 1 2 1 0\nO O GLY A 1 2 2 0\nN N ALA A 2 3 1 0\nC CA ALA A 2 4 2 0\n"
        "C C ALA A 2 5 2 0\nO O ALA A 2 6 1 0\nC CB ALA A 2 4 3 1\n"
    )
    assert len(parser(str(ok), mols=_mols(), use_assembly=False).data.residues) == 2


def test_empty_and_seqres_less_multimodel_pdb(tmp_path: Path) -> None:
    """Empty PDB raises ValueError; SEQRES-less multi-model PDB parses."""
    ep, mp = tmp_path / "e.pdb", tmp_path / "m.pdb"
    ep.write_text("REMARK empty\nEND\n")
    with pytest.raises(ValueError, match="No structure models"):
        parse_pdb(str(ep), mols=_mols(), use_assembly=False)
    row = "ATOM  {:5d}  {:<3s} GLY A  10    {:8.3f}   0.000   0.000  1.00 20.00           {}\n"
    mdl = "".join(row.format(i, a, float(i), a[0]) for i, a in enumerate(("N", "CA", "C", "O"), 1))
    mp.write_text(f"MODEL 1\n{mdl}ENDMDL\nMODEL 2\n{mdl}ENDMDL\nEND\n")
    assert len(parse_pdb(str(mp), mols=_mols(), use_assembly=False).data.ensemble) == 2
