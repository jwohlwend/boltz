"""Unit and regression tests for post-prediction ligand R/S chirality auditing."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from boltz.data.write.chirality_check import (
    audit_ligand_chirality,
    audit_mmcif_ligand_chirality,
)

if TYPE_CHECKING:
    from pathlib import Path

S_IBUPROFEN = "CC(C)Cc1ccc([C@@H](C)C(=O)O)cc1"
QUININE = "C=C[C@H]1CN2CC[C@H]1C[C@H]2[C@H](O)c1ccnc2ccc(OC)cc12"
QUININE_CHIRAL_CENTERS = 4


def _embed_3d_coords(smiles: str, seed: int = 42) -> tuple[list[str], np.ndarray]:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    assert AllChem.EmbedMolecule(mol, params) == 0
    AllChem.MMFFOptimizeMolecule(mol)
    mol_no_h = Chem.RemoveHs(mol)
    conf = mol_no_h.GetConformer()
    elements = [a.GetSymbol().upper() for a in mol_no_h.GetAtoms()]
    coords = np.array(
        [list(conf.GetAtomPosition(i)) for i in range(mol_no_h.GetNumAtoms())],
        dtype=np.float64,
    )
    return elements, coords


def test_single_chiral_center_enantiomer_inversion() -> None:
    """Verify (S)-ibuprofen preservation natively and mirror inversion to (R)."""
    elements, coords = _embed_3d_coords(S_IBUPROFEN)

    res_ok = audit_ligand_chirality(
        S_IBUPROFEN,
        pred_coords=coords,
        pred_elements=elements,
    )
    assert res_ok.n_chiral_ref == 1
    assert res_ok.all_preserved is True

    mirrored = coords.copy()
    mirrored[:, 0] *= -1.0
    res_inv = audit_ligand_chirality(
        S_IBUPROFEN,
        pred_coords=mirrored,
        pred_elements=elements,
    )
    assert res_inv.n_chiral_ref == 1
    assert res_inv.n_inverted == 1
    assert res_inv.all_preserved is False


def test_multi_chiral_natural_product_and_so3_invariance() -> None:
    """Verify 4-stereocenter quinine under proper SO(3) rotation and reflection."""
    elements, coords = _embed_3d_coords(QUININE)

    theta = 1.23
    rot = np.array(
        [
            [np.cos(theta), -np.sin(theta), 0.0],
            [np.sin(theta), np.cos(theta), 0.0],
            [0.0, 0.0, 1.0],
        ]
    )
    transformed = coords @ rot.T + np.array([25.0, -40.0, 13.5])

    res_rot = audit_ligand_chirality(
        QUININE,
        pred_coords=transformed,
        pred_elements=elements,
    )
    assert res_rot.n_chiral_ref == QUININE_CHIRAL_CENTERS
    assert res_rot.n_preserved == QUININE_CHIRAL_CENTERS
    assert res_rot.all_preserved is True

    res_mir = audit_ligand_chirality(
        QUININE,
        pred_coords=coords * np.array([-1.0, 1.0, 1.0]),
        pred_elements=elements,
    )
    assert res_mir.n_inverted == QUININE_CHIRAL_CENTERS
    assert res_mir.all_preserved is False


def test_arbitrary_heavy_atom_permutation() -> None:
    """Verify arbitrary permutation of heavy-atom order preserves R/S mapping."""
    elements, coords = _embed_3d_coords(QUININE)
    rng = np.random.default_rng(7)
    perm = rng.permutation(len(elements))
    perm_elements = [elements[i] for i in perm]
    perm_coords = coords[perm]

    res = audit_ligand_chirality(
        QUININE,
        pred_coords=perm_coords,
        pred_elements=perm_elements,
    )
    assert res.n_chiral_ref == QUININE_CHIRAL_CENTERS
    assert res.n_preserved == QUININE_CHIRAL_CENTERS
    assert res.all_preserved is True


def test_achiral_ligand_passes_cleanly() -> None:
    """Verify achiral molecules report 0 chiral centers and all_preserved=True."""
    aspirin = "CC(=O)Oc1ccccc1C(=O)O"
    elements, coords = _embed_3d_coords(aspirin)
    res = audit_ligand_chirality(aspirin, pred_coords=coords, pred_elements=elements)
    assert res.n_chiral_ref == 0
    assert res.n_inverted == 0
    assert res.all_preserved is True


def test_mmcif_end_to_end_audit(tmp_path: Path) -> None:
    """Verify end-to-end mmCIF parsing and R/S stereocenter auditing."""
    elements, coords = _embed_3d_coords(S_IBUPROFEN)

    cif_lines = [
        "data_test",
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.type_symbol",
        "_atom_site.label_atom_id",
        "_atom_site.label_comp_id",
        "_atom_site.auth_asym_id",
        "_atom_site.auth_seq_id",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
    ]
    cif_lines.extend(
        f"HETATM {i} {el} {el}{i} LIG B 1 {x:.4f} {y:.4f} {z:.4f}"
        for i, (el, (x, y, z)) in enumerate(zip(elements, coords, strict=True), start=1)
    )

    cif_file = tmp_path / "sample_model_0.cif"
    cif_file.write_text("\n".join(cif_lines) + "\n", encoding="utf-8")

    res = audit_mmcif_ligand_chirality(
        cif_file,
        ref_smiles=S_IBUPROFEN,
        ligand_chain="B",
    )
    assert res.n_chiral_ref == 1
    assert res.all_preserved is True
