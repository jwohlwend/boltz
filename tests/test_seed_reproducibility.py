import pickle
import random
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

import numpy as np
import pytest
import torch
from pytorch_lightning import LightningModule, seed_everything
from rdkit import Chem
from rdkit.Geometry import Point3D

from boltz.data import const
from boltz.data.module.inference import (
    BoltzInferenceDataModule,
    PredictionDataset as Boltz1PredictionDataset,
)
from boltz.data.module.inferencev2 import (
    Boltz2InferenceDataModule,
    PredictionDataset as Boltz2PredictionDataset,
)
from boltz.data.types import (
    AffinityInfo,
    Atom,
    AtomV2,
    Bond,
    BondV2,
    Chain,
    ChainInfo,
    Connection,
    Coords,
    Ensemble,
    Interface,
    Manifest,
    Record,
    Residue,
    Structure,
    StructureInfo,
    StructureV2,
)
from boltz.main import check_inputs, predict, process_inputs
from boltz.model.models.boltz1 import Boltz1
from boltz.model.models.boltz2 import Boltz2


def _make_gly_mol_with_conformers() -> Chem.Mol:
    """Create a synthetic GLY RDKit molecule with 3 distinct conformers."""
    rw_mol = Chem.RWMol()
    atom_specs = [("N", 7), ("CA", 6), ("C", 6), ("O", 8)]
    for name, atomic_num in atom_specs:
        atom = Chem.Atom(atomic_num)
        atom.SetProp("name", name)
        rw_mol.AddAtom(atom)
    rw_mol.AddBond(0, 1, Chem.BondType.SINGLE)
    rw_mol.AddBond(1, 2, Chem.BondType.SINGLE)
    rw_mol.AddBond(2, 3, Chem.BondType.DOUBLE)
    mol = rw_mol.GetMol()

    base_coords = [
        (0.0, 0.0, 0.0),
        (1.45, 0.0, 0.0),
        (2.0, 1.4, 0.0),
        (3.2, 1.6, 0.0),
    ]
    for conf_idx in range(3):
        conf = Chem.Conformer(len(atom_specs))
        conf.SetId(conf_idx)
        offset = float(conf_idx) * 2.5
        for atom_idx, (x, y, z) in enumerate(base_coords):
            conf.SetAtomPosition(
                atom_idx, Point3D(x + offset, y - offset * 0.5, z + offset * 0.25)
            )
        mol.AddConformer(conf, assignId=False)
    return mol


def _write_canonical_mols(mol_dir: Path) -> None:
    """Write minimal canonical RDKit molecule pickles to mol_dir."""
    mol_dir.mkdir(parents=True, exist_ok=True)
    Chem.SetDefaultPickleProperties(Chem.PropertyPickleOptions.AllProps)
    gly_mol = _make_gly_mol_with_conformers()
    empty_mol = Chem.Mol()
    for token in const.canonical_tokens:
        mol = gly_mol if token == "GLY" else empty_mol
        with (mol_dir / f"{token}.pkl").open("wb") as f:
            pickle.dump(mol, f)


def _encode_atom_name(name: str) -> tuple[int, int, int, int]:
    """Encode atom name into Boltz-1 4i1 format."""
    chars = [ord(c) - 32 for c in name.strip()]
    chars.extend([0] * (4 - len(chars)))
    return tuple(chars)


def _make_record(record_id: str, num_residues: int) -> Record:
    """Create a minimal single-chain protein Record."""
    return Record(
        id=record_id,
        structure=StructureInfo(num_chains=1, num_interfaces=0),
        chains=[
            ChainInfo(
                chain_id=0,
                chain_name="A",
                mol_type=const.chain_type_ids["PROTEIN"],
                cluster_id=-1,
                msa_id=-1,
                num_residues=num_residues,
                valid=True,
                entity_id=0,
            )
        ],
        interfaces=[],
    )


def _make_structure_v2(num_residues: int) -> StructureV2:
    """Create a minimal Boltz-2 StructureV2 with `num_residues` GLY residues."""
    atom_names = ["N", "CA", "C", "O"]
    base_coords = [
        (0.0, 0.0, 0.0),
        (1.45, 0.0, 0.0),
        (2.0, 1.4, 0.0),
        (3.2, 1.6, 0.0),
    ]
    atoms = []
    residues = []
    for r_idx in range(num_residues):
        atom_start = len(atoms)
        shift = float(r_idx) * 3.8
        for name, (x, y, z) in zip(atom_names, base_coords):
            atoms.append((name, (x + shift, y, z), True, 0.0, 1.0))
        residues.append(
            (
                "GLY",
                const.token_ids["GLY"],
                r_idx,
                atom_start,
                len(atom_names),
                atom_start + 1,  # CA
                atom_start + 1,  # CA
                True,
                True,
            )
        )

    atoms_arr = np.array(atoms, dtype=AtomV2)
    residues_arr = np.array(residues, dtype=Residue)
    chains_arr = np.array(
        [
            (
                "A",
                const.chain_type_ids["PROTEIN"],
                0,
                0,
                0,
                0,
                len(atoms),
                0,
                num_residues,
                0,
            )
        ],
        dtype=Chain,
    )
    coords_arr = np.array([(c,) for c in atoms_arr["coords"]], dtype=Coords)
    ensemble_arr = np.array([(0, len(atoms))], dtype=Ensemble)
    return StructureV2(
        atoms=atoms_arr,
        bonds=np.array([], dtype=BondV2),
        residues=residues_arr,
        chains=chains_arr,
        interfaces=np.array([], dtype=Interface),
        mask=np.array([True], dtype=bool),
        coords=coords_arr,
        ensemble=ensemble_arr,
    )


def _make_structure_v1(num_residues: int) -> Structure:
    """Create a minimal Boltz-1 Structure with `num_residues` GLY residues."""
    atom_specs = [
        ("N", 7, (0.0, 0.0, 0.0)),
        ("CA", 6, (1.45, 0.0, 0.0)),
        ("C", 6, (2.0, 1.4, 0.0)),
        ("O", 8, (3.2, 1.6, 0.0)),
    ]
    atoms = []
    residues = []
    for r_idx in range(num_residues):
        atom_start = len(atoms)
        shift = float(r_idx) * 3.8
        for name, element, (x, y, z) in atom_specs:
            coord = (x + shift, y, z)
            atoms.append((_encode_atom_name(name), element, 0, coord, coord, True, 0))
        residues.append(
            (
                "GLY",
                const.token_ids["GLY"],
                r_idx,
                atom_start,
                len(atom_specs),
                atom_start + 1,
                atom_start + 1,
                True,
                True,
            )
        )

    atoms_arr = np.array(atoms, dtype=Atom)
    residues_arr = np.array(residues, dtype=Residue)
    chains_arr = np.array(
        [
            (
                "A",
                const.chain_type_ids["PROTEIN"],
                0,
                0,
                0,
                0,
                len(atoms),
                0,
                num_residues,
                0,
            )
        ],
        dtype=Chain,
    )
    return Structure(
        atoms=atoms_arr,
        bonds=np.array([], dtype=Bond),
        residues=residues_arr,
        chains=chains_arr,
        connections=np.array([], dtype=Connection),
        interfaces=np.array([], dtype=Interface),
        mask=np.array([True], dtype=bool),
    )


def _assert_feature_dicts_equal(feat_a: dict, feat_b: dict) -> None:
    """Assert two feature dicts have identical keys and bit-identical tensors."""
    assert set(feat_a.keys()) == set(feat_b.keys())
    for key in feat_a:
        if key == "record":
            continue
        val_a, val_b = feat_a[key], feat_b[key]
        if isinstance(val_a, torch.Tensor):
            assert torch.equal(val_a, val_b), f"Mismatch in tensor feature {key!r}"
        else:
            assert val_a == val_b, f"Mismatch in feature {key!r}"


def _setup_boltz2_fixture(tmp_path: Path) -> tuple[Path, Path, Path, Record, Record]:
    """Create disk fixtures for Boltz-2 inference dataset tests."""
    target_dir = tmp_path / "structures"
    msa_dir = tmp_path / "msa"
    mol_dir = tmp_path / "mols"
    target_dir.mkdir(parents=True, exist_ok=True)
    msa_dir.mkdir(parents=True, exist_ok=True)
    _write_canonical_mols(mol_dir)

    rec_a = _make_record("input_a", num_residues=2)
    rec_b = _make_record("input_b", num_residues=3)
    _make_structure_v2(2).dump(target_dir / "input_a.npz")
    _make_structure_v2(3).dump(target_dir / "input_b.npz")
    return target_dir, msa_dir, mol_dir, rec_a, rec_b


def _setup_boltz1_fixture(tmp_path: Path) -> tuple[Path, Path, Record, Record]:
    """Create disk fixtures for Boltz-1 inference dataset tests."""
    target_dir = tmp_path / "structures"
    msa_dir = tmp_path / "msa"
    target_dir.mkdir(parents=True, exist_ok=True)
    msa_dir.mkdir(parents=True, exist_ok=True)

    rec_a = _make_record("input_a", num_residues=2)
    rec_b = _make_record("input_b", num_residues=3)
    _make_structure_v1(2).dump(target_dir / "input_a.npz")
    _make_structure_v1(3).dump(target_dir / "input_b.npz")
    return target_dir, msa_dir, rec_a, rec_b


class _DummyBoltz2(Boltz2):
    """Lightweight Boltz2 subclass for testing predict_step RNG reset logic."""

    def __init__(self, predict_args: dict) -> None:
        LightningModule.__init__(self)
        self.predict_args = predict_args
        self.confidence_prediction = False
        self.affinity_prediction = False
        self.affinity_ensemble = False
        self.alpha_pae = 0.0

    def forward(
        self,
        feats: dict,
        recycling_steps: int = 0,
        num_sampling_steps: int | None = None,
        diffusion_samples: int = 1,
        max_parallel_samples: int | None = None,
        run_confidence_sequentially: bool = False,
    ) -> dict[str, torch.Tensor]:
        num_atoms = feats["atom_pad_mask"].shape[1]
        # Consume variable RNG draws depending on input size (like real diffusion/MSA).
        perm = torch.randperm(num_atoms).float()
        coords = torch.stack(
            [
                torch.randn(num_atoms, 3)
                + float(np.random.rand())
                + float(random.random())
                + perm.unsqueeze(-1) * 0.01
                for _ in range(diffusion_samples)
            ],
            dim=0,
        )
        return {
            "sample_atom_coords": coords,
            "s": torch.randn(1, num_atoms, 4),
            "z": torch.randn(1, num_atoms, num_atoms, 2),
        }


class _DummyBoltz1(Boltz1):
    """Lightweight Boltz1 subclass for testing predict_step RNG reset logic."""

    def __init__(self, predict_args: dict) -> None:
        LightningModule.__init__(self)
        self.predict_args = predict_args

    def forward(
        self,
        feats: dict,
        recycling_steps: int = 0,
        num_sampling_steps: int | None = None,
        diffusion_samples: int = 1,
        max_parallel_samples: int | None = None,
        run_confidence_sequentially: bool = False,
    ) -> dict[str, torch.Tensor]:
        num_atoms = feats["atom_pad_mask"].shape[1]
        perm = torch.randperm(num_atoms).float()
        coords = torch.stack(
            [
                torch.randn(num_atoms, 3)
                + float(np.random.rand())
                + float(random.random())
                + perm.unsqueeze(-1) * 0.01
                for _ in range(diffusion_samples)
            ],
            dim=0,
        )
        return {
            "sample_atom_coords": coords,
            "s": torch.randn(1, num_atoms, 4),
            "z": torch.randn(1, num_atoms, num_atoms, 2),
        }


# ---------------------------------------------------------------------------
# Dataset & DataModule reproducibility tests
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("seed", [0, 123])
def test_boltz2_dataset_second_item_matches_solo(tmp_path: Path, seed: int) -> None:
    target_dir, msa_dir, mol_dir, rec_a, rec_b = _setup_boltz2_fixture(tmp_path)

    multi_ds = Boltz2PredictionDataset(
        manifest=Manifest([rec_a, rec_b]),
        target_dir=target_dir,
        msa_dir=msa_dir,
        mol_dir=mol_dir,
        seed=seed,
    )
    solo_ds = Boltz2PredictionDataset(
        manifest=Manifest([rec_b]),
        target_dir=target_dir,
        msa_dir=msa_dir,
        mol_dir=mol_dir,
        seed=seed,
    )

    torch.manual_seed(9999)
    _ = multi_ds[0]
    multi_b = multi_ds[1]

    torch.manual_seed(1111)
    solo_b = solo_ds[0]

    _assert_feature_dicts_equal(multi_b, solo_b)

    # Confirm the seed actually drives featurization randomness (not stuck on 42).
    other_seed = 42 if seed == 0 else 456
    other_ds = Boltz2PredictionDataset(
        manifest=Manifest([rec_b]),
        target_dir=target_dir,
        msa_dir=msa_dir,
        mol_dir=mol_dir,
        seed=other_seed,
    )
    other_b = other_ds[0]
    assert not torch.equal(solo_b["ref_pos"], other_b["ref_pos"])


def test_boltz2_dataset_does_not_mutate_caller_rng(tmp_path: Path) -> None:
    target_dir, msa_dir, mol_dir, rec_a, rec_b = _setup_boltz2_fixture(tmp_path)
    ds = Boltz2PredictionDataset(
        manifest=Manifest([rec_a, rec_b]),
        target_dir=target_dir,
        msa_dir=msa_dir,
        mol_dir=mol_dir,
        seed=123,
    )

    seed_everything(777, verbose=False)
    torch_state_before = torch.get_rng_state().clone()
    np_state_before = np.random.get_state()
    py_state_before = random.getstate()

    _ = ds[0]
    _ = ds[1]

    assert torch.equal(torch.get_rng_state(), torch_state_before)
    assert np_state_before[0] == np.random.get_state()[0]
    assert np.array_equal(np_state_before[1], np.random.get_state()[1])
    assert np_state_before[2:] == np.random.get_state()[2:]
    assert random.getstate() == py_state_before


def test_boltz2_dataset_seed_none_preserves_default_behavior(tmp_path: Path) -> None:
    target_dir, msa_dir, mol_dir, rec_a, rec_b = _setup_boltz2_fixture(tmp_path)
    ds = Boltz2PredictionDataset(
        manifest=Manifest([rec_a, rec_b]),
        target_dir=target_dir,
        msa_dir=msa_dir,
        mol_dir=mol_dir,
        seed=None,
    )
    torch.manual_seed(777)
    state_before = torch.get_rng_state().clone()
    item = ds[0]
    assert "ref_pos" in item
    # Without seed, center_random_augmentation advances the caller's PyTorch RNG.
    assert not torch.equal(torch.get_rng_state(), state_before)


@pytest.mark.parametrize("num_workers", [0, pytest.param(2, marks=pytest.mark.skipif(sys.platform == "win32", reason="Spawning torch/numba DataLoader workers on Windows is slow"))])
def test_boltz2_datamodule_matches_solo_across_workers(
    tmp_path: Path, num_workers: int
) -> None:
    target_dir, msa_dir, mol_dir, rec_a, rec_b = _setup_boltz2_fixture(tmp_path)

    solo_dm = Boltz2InferenceDataModule(
        manifest=Manifest([rec_b]),
        target_dir=target_dir,
        msa_dir=msa_dir,
        mol_dir=mol_dir,
        num_workers=0,
        seed=123,
    )
    multi_dm = Boltz2InferenceDataModule(
        manifest=Manifest([rec_a, rec_b]),
        target_dir=target_dir,
        msa_dir=msa_dir,
        mol_dir=mol_dir,
        num_workers=num_workers,
        seed=123,
    )

    solo_batches = list(solo_dm.predict_dataloader())
    multi_batches = list(multi_dm.predict_dataloader())

    assert len(solo_batches) == 1
    assert len(multi_batches) == 2
    assert multi_batches[1]["record"][0].id == "input_b"
    _assert_feature_dicts_equal(multi_batches[1], solo_batches[0])


def test_boltz2_datamodule_threads_seed_with_num_workers_2(tmp_path: Path) -> None:
    target_dir, msa_dir, mol_dir, rec_a, rec_b = _setup_boltz2_fixture(tmp_path)
    dm = Boltz2InferenceDataModule(
        manifest=Manifest([rec_a, rec_b]),
        target_dir=target_dir,
        msa_dir=msa_dir,
        mol_dir=mol_dir,
        num_workers=2,
        seed=123,
    )
    loader = dm.predict_dataloader()
    assert loader.num_workers == 2
    assert loader.dataset.seed == 123

    # Simulate independent worker RNG states (as DataLoader sets per worker).
    torch.manual_seed(1001)
    _ = loader.dataset[0]
    torch.manual_seed(2002)
    worker_b = loader.dataset[1]

    solo_ds = Boltz2PredictionDataset(
        manifest=Manifest([rec_b]),
        target_dir=target_dir,
        msa_dir=msa_dir,
        mol_dir=mol_dir,
        seed=123,
    )
    torch.manual_seed(3003)
    solo_b = solo_ds[0]
    _assert_feature_dicts_equal(worker_b, solo_b)


@pytest.mark.parametrize("seed", [0, 123])
def test_boltz1_dataset_second_item_matches_solo(tmp_path: Path, seed: int) -> None:
    target_dir, msa_dir, rec_a, rec_b = _setup_boltz1_fixture(tmp_path)

    multi_ds = Boltz1PredictionDataset(
        manifest=Manifest([rec_a, rec_b]),
        target_dir=target_dir,
        msa_dir=msa_dir,
        seed=seed,
    )
    solo_ds = Boltz1PredictionDataset(
        manifest=Manifest([rec_b]),
        target_dir=target_dir,
        msa_dir=msa_dir,
        seed=seed,
    )

    torch.manual_seed(9999)
    _ = multi_ds[0]
    multi_b = multi_ds[1]

    torch.manual_seed(1111)
    solo_b = solo_ds[0]

    _assert_feature_dicts_equal(multi_b, solo_b)

    other_seed = 42 if seed == 0 else 456
    other_ds = Boltz1PredictionDataset(
        manifest=Manifest([rec_b]),
        target_dir=target_dir,
        msa_dir=msa_dir,
        seed=other_seed,
    )
    other_b = other_ds[0]
    assert not torch.equal(solo_b["ref_pos"], other_b["ref_pos"])


def test_boltz1_dataset_does_not_mutate_caller_rng(tmp_path: Path) -> None:
    target_dir, msa_dir, rec_a, rec_b = _setup_boltz1_fixture(tmp_path)
    ds = Boltz1PredictionDataset(
        manifest=Manifest([rec_a, rec_b]),
        target_dir=target_dir,
        msa_dir=msa_dir,
        seed=123,
    )

    seed_everything(777, verbose=False)
    torch_state_before = torch.get_rng_state().clone()
    np_state_before = np.random.get_state()
    py_state_before = random.getstate()

    _ = ds[0]
    _ = ds[1]

    assert torch.equal(torch.get_rng_state(), torch_state_before)
    assert np_state_before[0] == np.random.get_state()[0]
    assert np.array_equal(np_state_before[1], np.random.get_state()[1])
    assert np_state_before[2:] == np.random.get_state()[2:]
    assert random.getstate() == py_state_before


@pytest.mark.parametrize("num_workers", [0, pytest.param(2, marks=pytest.mark.skipif(sys.platform == "win32", reason="Spawning torch/numba DataLoader workers on Windows is slow"))])
def test_boltz1_datamodule_matches_solo_across_workers(
    tmp_path: Path, num_workers: int
) -> None:
    target_dir, msa_dir, rec_a, rec_b = _setup_boltz1_fixture(tmp_path)

    solo_dm = BoltzInferenceDataModule(
        manifest=Manifest([rec_b]),
        target_dir=target_dir,
        msa_dir=msa_dir,
        num_workers=0,
        seed=123,
    )
    multi_dm = BoltzInferenceDataModule(
        manifest=Manifest([rec_a, rec_b]),
        target_dir=target_dir,
        msa_dir=msa_dir,
        num_workers=num_workers,
        seed=123,
    )

    solo_batches = list(solo_dm.predict_dataloader())
    multi_batches = list(multi_dm.predict_dataloader())

    assert len(solo_batches) == 1
    assert len(multi_batches) == 2
    assert multi_batches[1]["record"][0].id == "input_b"
    _assert_feature_dicts_equal(multi_batches[1], solo_batches[0])


def test_boltz1_datamodule_threads_seed_with_num_workers_2(tmp_path: Path) -> None:
    target_dir, msa_dir, rec_a, rec_b = _setup_boltz1_fixture(tmp_path)
    dm = BoltzInferenceDataModule(
        manifest=Manifest([rec_a, rec_b]),
        target_dir=target_dir,
        msa_dir=msa_dir,
        num_workers=2,
        seed=123,
    )
    loader = dm.predict_dataloader()
    assert loader.num_workers == 2
    assert loader.dataset.seed == 123

    # Simulate independent worker RNG states (as DataLoader sets per worker).
    torch.manual_seed(1001)
    _ = loader.dataset[0]
    torch.manual_seed(2002)
    worker_b = loader.dataset[1]

    solo_ds = Boltz1PredictionDataset(
        manifest=Manifest([rec_b]),
        target_dir=target_dir,
        msa_dir=msa_dir,
        seed=123,
    )
    torch.manual_seed(3003)
    solo_b = solo_ds[0]
    _assert_feature_dicts_equal(worker_b, solo_b)


# ---------------------------------------------------------------------------
# predict_step per-input seed reset tests (Boltz2 & Boltz1)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("model_cls", [_DummyBoltz2, _DummyBoltz1])
@pytest.mark.parametrize("seed", [0, 123])
def test_predict_step_resets_seed_per_input(model_cls: type, seed: int) -> None:
    predict_args = {
        "recycling_steps": 1,
        "sampling_steps": 5,
        "diffusion_samples": 3,
        "max_parallel_samples": 3,
        "write_confidence_summary": False,
        "write_full_pae": False,
        "write_full_pde": False,
        "seed": seed,
    }
    model = model_cls(predict_args)

    batch_a = {
        "atom_pad_mask": torch.ones(1, 8),
        "token_pad_mask": torch.ones(1, 2),
    }
    batch_b = {
        "atom_pad_mask": torch.ones(1, 12),
        "token_pad_mask": torch.ones(1, 3),
    }

    # Multi-input folder run: batch_a followed by batch_b
    seed_everything(seed, verbose=False)
    _ = model.predict_step(batch_a, batch_idx=0)
    multi_out_b = model.predict_step(batch_b, batch_idx=1)

    # Solo run for batch_b from a different starting RNG state
    seed_everything(seed + 999, verbose=False)
    solo_out_b = model.predict_step(batch_b, batch_idx=0)

    assert multi_out_b["exception"] is False
    assert solo_out_b["exception"] is False
    assert torch.equal(multi_out_b["coords"], solo_out_b["coords"])
    assert torch.equal(multi_out_b["s"], solo_out_b["s"])
    assert torch.equal(multi_out_b["z"], solo_out_b["z"])

    # Within a single input, diffusion samples still advance RNG and remain distinct.
    assert not torch.equal(solo_out_b["coords"][0], solo_out_b["coords"][1])
    assert not torch.equal(solo_out_b["coords"][1], solo_out_b["coords"][2])


@pytest.mark.parametrize("model_cls", [_DummyBoltz2, _DummyBoltz1])
@pytest.mark.parametrize("include_seed_key", [True, False])
def test_predict_step_without_seed_does_not_reset_rng(
    model_cls: type, include_seed_key: bool
) -> None:
    predict_args = {
        "recycling_steps": 1,
        "sampling_steps": 5,
        "diffusion_samples": 1,
        "max_parallel_samples": 1,
        "write_confidence_summary": False,
        "write_full_pae": False,
        "write_full_pde": False,
    }
    if include_seed_key:
        predict_args["seed"] = None

    model = model_cls(predict_args)
    batch_a = {
        "atom_pad_mask": torch.ones(1, 8),
        "token_pad_mask": torch.ones(1, 2),
    }
    batch_b = {
        "atom_pad_mask": torch.ones(1, 12),
        "token_pad_mask": torch.ones(1, 3),
    }

    seed_everything(123, verbose=False)
    _ = model.predict_step(batch_a, batch_idx=0)
    multi_out_b = model.predict_step(batch_b, batch_idx=1)

    seed_everything(123, verbose=False)
    solo_out_b = model.predict_step(batch_b, batch_idx=0)

    assert not torch.equal(multi_out_b["coords"], solo_out_b["coords"])


# ---------------------------------------------------------------------------
# Directory glob sorting and main.predict wiring tests
# ---------------------------------------------------------------------------


def test_check_inputs_returns_sorted_paths(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    files = [tmp_path / name for name in ("c.yaml", "a.yaml", "b.yaml")]
    for f in files:
        f.write_text("sequences: []\n")

    orig_glob = Path.glob

    def unsorted_glob(self: Path, pattern: str):
        if self == tmp_path and pattern == "*":
            return iter([tmp_path / "c.yaml", tmp_path / "a.yaml", tmp_path / "b.yaml"])
        return orig_glob(self, pattern)

    monkeypatch.setattr(Path, "glob", unsorted_glob)
    result = check_inputs(tmp_path)
    assert [p.name for p in result] == ["a.yaml", "b.yaml", "c.yaml"]


def test_process_inputs_writes_sorted_manifest(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    out_dir = tmp_path / "out"
    records_dir = out_dir / "processed" / "records"
    records_dir.mkdir(parents=True, exist_ok=True)
    mol_dir = tmp_path / "mols"
    _write_canonical_mols(mol_dir)

    for name in ("c", "a", "b"):
        _make_record(name, num_residues=2).dump(records_dir / f"{name}.json")

    input_paths = [tmp_path / f"{name}.yaml" for name in ("c", "a", "b")]
    for p in input_paths:
        p.write_text("sequences: []\n")

    orig_glob = Path.glob

    def unsorted_glob(self: Path, pattern: str):
        if self == records_dir and pattern == "*.json":
            return iter(
                [
                    records_dir / "c.json",
                    records_dir / "a.json",
                    records_dir / "b.json",
                ]
            )
        return orig_glob(self, pattern)

    monkeypatch.setattr(Path, "glob", unsorted_glob)

    # All inputs already processed: exercises both existing-records and final-records globs.
    process_inputs(
        data=input_paths,
        out_dir=out_dir,
        ccd_path=tmp_path / "ccd.pkl",
        mol_dir=mol_dir,
        msa_server_url="https://example.invalid",
        msa_pairing_strategy="greedy",
        boltz2=True,
        preprocessing_threads=1,
    )

    manifest = Manifest.load(out_dir / "processed" / "manifest.json")
    assert [r.id for r in manifest.records] == ["a", "b", "c"]


@pytest.mark.parametrize("model_name", ["boltz2", "boltz1"])
def test_main_predict_threads_seed(tmp_path: Path, model_name: str) -> None:
    input_file = tmp_path / "example.yaml"
    input_file.write_text("sequences: []\n")
    out_dir = tmp_path / "results"
    cache_dir = tmp_path / "cache"
    cache_dir.mkdir(parents=True, exist_ok=True)

    rec = Record(
        id="example",
        structure=StructureInfo(num_chains=1, num_interfaces=0),
        chains=[
            ChainInfo(
                chain_id=0,
                chain_name="A",
                mol_type=const.chain_type_ids["PROTEIN"],
                cluster_id=-1,
                msa_id=-1,
                num_residues=2,
                valid=True,
                entity_id=0,
            )
        ],
        interfaces=[],
        affinity=AffinityInfo(chain_id=0, mw=100.0) if model_name == "boltz2" else None,
    )
    manifest = Manifest([rec])

    dm_v2_calls: list[dict] = []
    dm_v1_calls: list[dict] = []
    model_v2_calls: list[dict] = []
    model_v1_calls: list[dict] = []

    def fake_dm_v2(**kwargs):
        dm_v2_calls.append(kwargs)
        return MagicMock()

    def fake_dm_v1(**kwargs):
        dm_v1_calls.append(kwargs)
        return MagicMock()

    def fake_load_v2(*args, **kwargs):
        model_v2_calls.append(kwargs)
        return SimpleNamespace(eval=lambda: None)

    def fake_load_v1(*args, **kwargs):
        model_v1_calls.append(kwargs)
        return SimpleNamespace(eval=lambda: None)

    fake_trainer = MagicMock()
    fake_trainer.callbacks = [MagicMock()]

    with (
        patch("boltz.main.download_boltz1"),
        patch("boltz.main.download_boltz2"),
        patch("boltz.main.process_inputs"),
        patch("boltz.main.Manifest.load", return_value=manifest),
        patch("boltz.main.Trainer", return_value=fake_trainer),
        patch("boltz.main.Boltz2InferenceDataModule", side_effect=fake_dm_v2),
        patch("boltz.main.BoltzInferenceDataModule", side_effect=fake_dm_v1),
        patch("boltz.main.Boltz2.load_from_checkpoint", side_effect=fake_load_v2),
        patch("boltz.main.Boltz1.load_from_checkpoint", side_effect=fake_load_v1),
    ):
        predict.callback(
            data=str(input_file),
            out_dir=str(out_dir),
            cache=str(cache_dir),
            accelerator="cpu",
            num_workers=0,
            seed=123,
            model=model_name,
        )

    if model_name == "boltz2":
        # Both structure and affinity predictions should receive seed=123.
        assert len(dm_v2_calls) == 2
        assert dm_v2_calls[0]["seed"] == 123
        assert dm_v2_calls[1]["seed"] == 123
        assert dm_v2_calls[1]["affinity"] is True
        assert len(model_v2_calls) == 2
        assert model_v2_calls[0]["predict_args"]["seed"] == 123
        assert model_v2_calls[1]["predict_args"]["seed"] == 123
    else:
        assert len(dm_v1_calls) == 1
        assert dm_v1_calls[0]["seed"] == 123
        assert len(model_v1_calls) == 1
        assert model_v1_calls[0]["predict_args"]["seed"] == 123
