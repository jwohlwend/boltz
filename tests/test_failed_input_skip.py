from pathlib import Path
from types import SimpleNamespace

import pytest
import torch

from boltz.data.module.inference import (
    PredictionDataset as PredictionDatasetV1,
    collate as collate_v1,
)
from boltz.data.module.inferencev2 import (
    PredictionDataset as PredictionDatasetV2,
    collate as collate_v2,
)
from boltz.data.types import Manifest, Record
from boltz.data.write.writer import BoltzAffinityWriter, BoltzWriter
from boltz.model.models.boltz1 import Boltz1
from boltz.model.models.boltz2 import Boltz2


def _record(rec_id: str) -> Record:
    return Record(id=rec_id, structure=None, chains=[], interfaces=[])


@pytest.mark.parametrize("v2", [False, True])
def test_failed_dataset_item_does_not_recurse_or_substitute_record_zero(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, v2: bool
):
    records = [_record("rec0"), _record("rec1"), _record("rec2")]
    manifest = Manifest(records=records)

    if v2:
        monkeypatch.setattr(
            "boltz.data.module.inferencev2.load_canonicals", lambda _d: {}
        )
        ds = PredictionDatasetV2(
            manifest=manifest,
            target_dir=tmp_path,
            msa_dir=tmp_path,
            mol_dir=tmp_path,
        )
    else:
        ds = PredictionDatasetV1(
            manifest=manifest,
            target_dir=tmp_path,
            msa_dir=tmp_path,
        )

    # Record 0 missing on disk must return an exception sentinel, not RecursionError.
    item0 = ds[0]
    assert item0["exception"] is True
    assert item0["record"].id == "rec0"

    # When record 0 succeeds and record 2 fails in the tokenizer/featurizer,
    # ds[2] must not substitute record 0's features.
    load_mod = (
        "boltz.data.module.inferencev2.load_input"
        if v2
        else "boltz.data.module.inference.load_input"
    )
    monkeypatch.setattr(load_mod, lambda *a, **kw: SimpleNamespace(extra_mols={}))

    def fake_tokenize(inp):
        raise ValueError("broken structure")

    monkeypatch.setattr(ds.tokenizer, "tokenize", fake_tokenize)
    item2 = ds[2]
    assert item2["exception"] is True
    assert item2["record"].id == "rec2"


@pytest.mark.parametrize("collate_fn", [collate_v1, collate_v2])
def test_collate_and_predict_step_skip_failed_records(tmp_path: Path, collate_fn):
    rec0, rec1, rec2 = _record("rec0"), _record("rec1"), _record("rec2")

    failed_batch = collate_fn([{"record": rec2, "exception": True}])
    assert failed_batch["exception"] is True
    assert [r.id for r in failed_batch["record"]] == ["rec2"]

    called = {"v1": 0, "v2": 0}
    dummy_v1 = SimpleNamespace(__call__=lambda *a, **kw: called.__setitem__("v1", 1))
    dummy_v2 = SimpleNamespace(__call__=lambda *a, **kw: called.__setitem__("v2", 1))

    pred_v1 = Boltz1.predict_step(dummy_v1, failed_batch, 0)
    pred_v2 = Boltz2.predict_step(dummy_v2, failed_batch, 0)
    assert pred_v1 == {"exception": True, "failed_count": 1}
    assert pred_v2 == {"exception": True, "failed_count": 1}
    assert called == {"v1": 0, "v2": 0}

    # Mixed batch (batch_size > 1) keeps valid record and reports failed_records.
    mixed = collate_fn(
        [
            {"record": rec0, "atom_pad_mask": torch.ones(2)},
            {"record": rec1, "exception": True},
        ]
    )
    assert not mixed.get("exception", False)
    assert [r.id for r in mixed["record"]] == ["rec0"]
    assert [r.id for r in mixed["failed_records"]] == ["rec1"]

    # Writers increment failed counter and leave existing rec0 files untouched.
    out_dir = tmp_path / "preds"
    rec0_dir = out_dir / "rec0"
    rec0_dir.mkdir(parents=True)
    rec0_cif = rec0_dir / "rec0_model_0.cif"
    rec0_aff = rec0_dir / "affinity_rec0.json"
    rec0_cif.write_text("ORIGINAL_STRUCTURE")
    rec0_aff.write_text('{"affinity_pred_value": 1.25}')

    writer = BoltzWriter(data_dir=str(tmp_path), output_dir=str(out_dir), boltz2=True)
    aff_writer = BoltzAffinityWriter(data_dir=str(tmp_path), output_dir=str(out_dir))

    writer.write_on_batch_end(None, None, pred_v2, [2], failed_batch, 2, 0)
    aff_writer.write_on_batch_end(None, None, pred_v2, [2], failed_batch, 2, 0)

    assert writer.failed == 1
    assert aff_writer.failed == 1
    assert rec0_cif.read_text() == "ORIGINAL_STRUCTURE"
    assert rec0_aff.read_text() == '{"affinity_pred_value": 1.25}'
    assert not (out_dir / "rec2").exists()
