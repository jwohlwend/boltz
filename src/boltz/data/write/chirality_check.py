"""Post-prediction 3D R/S ligand stereochemistry audit utilities for Boltz.

Lightweight, non-breaking helpers to verify that predicted 3D ligand coordinates
(from mmCIF outputs or raw coordinate arrays) preserve every assigned CIP (R/S)
chiral center specified in the input SMILES string.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

MIN_BOND_DIST_A = 0.6
MAX_BOND_DIST_A = 1.85


@dataclass(frozen=True)
class ChiralAuditResult:
    """Summary of 3D R/S stereocenter fidelity against a reference SMILES."""

    n_chiral_ref: int
    n_preserved: int
    n_inverted: int
    preserved: tuple[tuple[int, str], ...]
    inverted: tuple[tuple[int, str, str], ...]

    @property
    def all_preserved(self) -> bool:
        """Return True when zero stereocenter inversions are detected."""
        return self.n_inverted == 0


def _coords_to_distance_molblock(
    elements: list[str],
    coords: np.ndarray,
) -> str:
    """Build a V2000 MolBlock with distance-inferred bonds for template matching."""
    n_atoms = len(elements)
    bonds: list[tuple[int, int]] = []
    for i in range(n_atoms):
        for j in range(i + 1, n_atoms):
            dist = float(np.linalg.norm(coords[i] - coords[j]))
            if MIN_BOND_DIST_A < dist < MAX_BOND_DIST_A:
                bonds.append((i + 1, j + 1))

    lines = [
        "boltz_predicted_ligand",
        "  RDKit",
        "",
        f"{n_atoms:3d}{len(bonds):3d}  0  0  0  0  0  0  0  0999 V2000",
    ]
    zero_pad = "0  0  0  0  0  0  0  0  0  0  0  0"
    for el, (x, y, z) in zip(elements, coords, strict=True):
        el_fmt = el[0].upper() + (el[1:].lower() if len(el) > 1 else "")
        lines.append(f"{x:10.4f}{y:10.4f}{z:10.4f} {el_fmt:<3s} {zero_pad}")
    lines.extend(f"{a:3d}{b:3d}  1  0  0  0  0" for a, b in bonds)
    lines.append("M  END")
    return "\n".join(lines)


def extract_ligand_heavy_atoms_from_mmcif(
    cif_path: str | Path,
    ligand_chain: str = "B",
) -> tuple[list[str], np.ndarray]:
    """Read non-hydrogen ligand elements and coordinates for a chain from mmCIF.

    Parameters
    ----------
    cif_path : str | Path
        Path to a Boltz output mmCIF file.
    ligand_chain : str, default="B"
        Chain identifier of the ligand to extract.

    Returns
    -------
    tuple[list[str], np.ndarray]
        Heavy-atom element symbols and ``(N, 3)`` Cartesian coordinates.

    """
    cols: list[str] = []
    in_loop = False
    elements: list[str] = []
    coords: list[list[float]] = []

    lines = Path(cif_path).read_text(encoding="utf-8", errors="ignore").splitlines()
    idx = 0
    while idx < len(lines):
        line = lines[idx].strip()
        if line == "loop_":
            cols = []
            j = idx + 1
            while j < len(lines) and lines[j].strip().startswith("_atom_site."):
                cols.append(lines[j].strip())
                j += 1
            if cols:
                in_loop = True
                idx = j
                continue
        if in_loop:
            if not line or line.startswith(("#", "loop_", "_")):
                in_loop = False
                continue
            parts = line.split()
            if len(parts) < len(cols):
                idx += 1
                continue
            row = dict(zip(cols, parts, strict=False))
            chain = row.get(
                "_atom_site.auth_asym_id",
                row.get("_atom_site.label_asym_id", ""),
            )
            elem = row.get("_atom_site.type_symbol", "").upper()
            if chain == ligand_chain and elem != "H":
                elements.append(elem)
                coords.append(
                    [
                        float(row["_atom_site.Cartn_x"]),
                        float(row["_atom_site.Cartn_y"]),
                        float(row["_atom_site.Cartn_z"]),
                    ]
                )
        idx += 1

    if not elements:
        msg = f"No heavy atoms found for chain '{ligand_chain}' in {cif_path}"
        raise ValueError(msg)
    return elements, np.asarray(coords, dtype=np.float64)


def _build_predicted_mol(
    ref_mol: Chem.Mol,
    pred_coords: np.ndarray | None,
    pred_elements: list[str] | None,
    pred_molblock: str | None,
) -> Chem.Mol:
    """Construct an RDKit Mol with template bond orders and predicted 3D coordinates."""
    if pred_molblock is not None:
        raw_pred = Chem.MolFromMolBlock(pred_molblock, removeHs=True)
        if raw_pred is None:
            msg = "Could not parse predicted 3D MolBlock."
            raise ValueError(msg)
        return AllChem.AssignBondOrdersFromTemplate(ref_mol, raw_pred)

    if pred_coords is not None and pred_elements is not None:
        mb = _coords_to_distance_molblock(
            pred_elements,
            np.asarray(pred_coords, dtype=np.float64),
        )
        raw_pred = Chem.MolFromMolBlock(mb, removeHs=True)
        if raw_pred is None:
            msg = "Could not build 3D molecule from predicted elements and coordinates."
            raise ValueError(msg)
        return AllChem.AssignBondOrdersFromTemplate(ref_mol, raw_pred)

    if pred_coords is not None:
        arr = np.asarray(pred_coords, dtype=np.float64)
        expected = (ref_mol.GetNumAtoms(), 3)
        if arr.shape != expected:
            msg = f"Expected shape {expected}, got {arr.shape}"
            raise ValueError(msg)
        pred_mol = Chem.Mol(ref_mol)
        conf = Chem.Conformer(pred_mol.GetNumAtoms())
        for atom_idx, (x, y, z) in enumerate(arr):
            conf.SetAtomPosition(atom_idx, (float(x), float(y), float(z)))
        pred_mol.RemoveAllConformers()
        pred_mol.AddConformer(conf, assignId=True)
        return pred_mol

    msg = "Provide either pred_coords or pred_molblock."
    raise ValueError(msg)


def audit_ligand_chirality(
    ref_smiles: str,
    pred_coords: np.ndarray | None = None,
    pred_elements: list[str] | None = None,
    pred_molblock: str | None = None,
) -> ChiralAuditResult:
    """Compare R/S stereocenters of predicted 3D ligand geometry against SMILES.

    Parameters
    ----------
    ref_smiles : str
        Canonical or isomeric reference SMILES string with stereo annotations.
    pred_coords : np.ndarray | None, default=None
        Predicted ``(N, 3)`` heavy-atom coordinates.
    pred_elements : list[str] | None, default=None
        Element symbols matching ``pred_coords`` (in arbitrary atom order).
    pred_molblock : str | None, default=None
        Optional V2000/V3000 3D MolBlock of the predicted ligand.

    Returns
    -------
    ChiralAuditResult
        Preserved and inverted stereocenter counts and atom indices.

    """
    ref_mol = Chem.MolFromSmiles(ref_smiles)
    if ref_mol is None:
        msg = f"Invalid reference SMILES: {ref_smiles}"
        raise ValueError(msg)

    Chem.AssignStereochemistry(ref_mol, cleanIt=True, force=True)
    ref_centers = {
        atom_idx: cip
        for atom_idx, cip in Chem.FindMolChiralCenters(
            ref_mol,
            includeUnassigned=True,
        )
        if cip in {"R", "S"}
    }

    pred_mol = _build_predicted_mol(
        ref_mol,
        pred_coords,
        pred_elements,
        pred_molblock,
    )
    Chem.AssignStereochemistryFrom3D(pred_mol, replaceExistingTags=True)
    pred_centers = dict(Chem.FindMolChiralCenters(pred_mol, includeUnassigned=True))

    sub_match = pred_mol.GetSubstructMatch(ref_mol)
    if not sub_match:
        msg = "Predicted 3D ligand connectivity does not match reference SMILES."
        raise ValueError(msg)

    preserved: list[tuple[int, str]] = []
    inverted: list[tuple[int, str, str]] = []
    for atom_idx, ref_cip in sorted(ref_centers.items()):
        pred_idx = sub_match[atom_idx]
        pred_cip = pred_centers.get(pred_idx, "?")
        if pred_cip == ref_cip:
            preserved.append((atom_idx, ref_cip))
        else:
            inverted.append((atom_idx, ref_cip, pred_cip))

    return ChiralAuditResult(
        n_chiral_ref=len(ref_centers),
        n_preserved=len(preserved),
        n_inverted=len(inverted),
        preserved=tuple(preserved),
        inverted=tuple(inverted),
    )


def audit_mmcif_ligand_chirality(
    cif_path: str | Path,
    ref_smiles: str,
    ligand_chain: str = "B",
) -> ChiralAuditResult:
    """Run end-to-end R/S stereocenter audit directly from a Boltz mmCIF output.

    Parameters
    ----------
    cif_path : str | Path
        Path to a Boltz output mmCIF file.
    ref_smiles : str
        Reference ligand SMILES string.
    ligand_chain : str, default="B"
        Ligand chain identifier in the mmCIF file.

    Returns
    -------
    ChiralAuditResult
        Audit summary indicating preserved and inverted stereocenters.

    """
    elements, coords = extract_ligand_heavy_atoms_from_mmcif(
        cif_path,
        ligand_chain=ligand_chain,
    )
    return audit_ligand_chirality(
        ref_smiles=ref_smiles,
        pred_coords=coords,
        pred_elements=elements,
    )
