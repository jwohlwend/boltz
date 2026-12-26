import ast
from pathlib import Path
from types import SimpleNamespace

import numpy as np


def _load_stereochemistry_helpers():
    script_path = (
        Path(__file__).resolve().parents[1]
        / "scripts"
        / "eval"
        / "physcialsim_metrics.py"
    )
    tree = ast.parse(script_path.read_text())
    funcs = [
        node
        for node in tree.body
        if isinstance(node, ast.FunctionDef)
        and node.name in {"compute_torsion_angles", "check_ligand_stereochemistry"}
    ]
    namespace = {"np": np}
    exec(compile(ast.Module(body=funcs, type_ignores=[]), str(script_path), "exec"), namespace)
    return namespace["check_ligand_stereochemistry"]


def _eval_single_chiral_center(coords, is_r, **kwargs):
    check = _load_stereochemistry_helpers()
    structure = SimpleNamespace(coords={"coords": np.asarray(coords, dtype=np.float32)})
    constraints = SimpleNamespace(
        chiral_atom_constraints=np.array(
            [([0, 1, 2, 3], True, is_r)],
            dtype=[("atom_idxs", "4i4"), ("is_reference", "?"), ("is_r", "?")],
        ),
        stereo_bond_constraints=np.array(
            [],
            dtype=[("atom_idxs", "4i4"), ("is_reference", "?"), ("is_e", "?")],
        ),
    )
    return int(check(structure, constraints, **kwargs)["num_chiral_atom_violations"])


def test_tetrahedral_chiral_centers():
    tet_r = [[1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]]
    tet_s = [[1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    assert _eval_single_chiral_center(tet_r, True) == 0
    assert _eval_single_chiral_center(tet_r, False) == 1
    assert _eval_single_chiral_center(tet_s, False) == 0
    assert _eval_single_chiral_center(tet_s, True) == 1


def test_planar_and_degenerate_chiral_centers_flagged():
    # Exact 0 rad coplanar (cis)
    planar_0 = [[1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]]
    assert _eval_single_chiral_center(planar_0, True) == 1
    assert _eval_single_chiral_center(planar_0, False) == 1

    # Exact pi rad coplanar (trans)
    planar_pi = [[1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 1.0, 0.0]]
    assert _eval_single_chiral_center(planar_pi, True) == 1
    assert _eval_single_chiral_center(planar_pi, False) == 1

    # Near-planar (below default 1e-3 rad tolerance)
    near_planar = [[1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 1e-4]]
    assert _eval_single_chiral_center(near_planar, True) == 1
    assert _eval_single_chiral_center(near_planar, False) == 1

    # Coincident atoms (NaN torsion)
    coincident = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]]
    assert _eval_single_chiral_center(coincident, True) == 1
    assert _eval_single_chiral_center(coincident, False) == 1
