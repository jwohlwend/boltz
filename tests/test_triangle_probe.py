"""CPU validation for the TriMul probe; no CUDA package or checkpoint required."""

import importlib.util
from pathlib import Path

import pytest
import torch

spec = importlib.util.spec_from_file_location(
    "probe", Path(__file__).parents[1] / "scripts" / "benchmark_triangle.py"
)
probe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(probe)


@pytest.mark.parametrize("direction", ["incoming", "outgoing"])
@pytest.mark.parametrize("mask_kind", ["full", "padded", "holes", "zero"])
def test_reference_against_explicit_contraction(direction, mask_kind):
    module, x, mask = probe.fixture(5, 32, direction, mask_kind, 2026)
    with torch.no_grad():
        normalized = module.norm_in(x)
        a, b = (
            module.p_in(normalized)
            * module.g_in(normalized).sigmoid()
            * mask.unsqueeze(-1)
        ).chunk(2, dim=-1)
        contraction = torch.zeros_like(x)
        for i in range(5):
            for j in range(5):
                if direction == "outgoing":
                    contraction[:, i, j] = (a[:, i] * b[:, j]).sum(1)
                else:
                    contraction[:, i, j] = (a[:, :, i] * b[:, :, j]).sum(1)
        expected = (
            module.p_out(module.norm_out(contraction))
            * module.g_out(normalized).sigmoid()
        )
        actual = module(x, mask, use_kernels=False)
    torch.testing.assert_close(actual, expected, atol=1e-6, rtol=1e-5)
    assert actual.abs().max() > 0  # even all-zero masks can have norm bias


def test_fixture_is_repeatable_and_mask_changes_result():
    m1, x1, mask1 = probe.fixture(6, 32, "outgoing", "full", 2026)
    m2, x2, mask2 = probe.fixture(6, 32, "outgoing", "holes", 2026)
    assert torch.equal(x1, x2)
    assert all(torch.equal(a, b) for a, b in zip(m1.parameters(), m2.parameters()))
    with torch.no_grad():
        assert not torch.allclose(m1(x1, mask1), m2(x2, mask2))


@pytest.mark.parametrize("value", [float("nan"), float("inf"), 2.0])
def test_numerical_failure_is_not_reported_as_success(value):
    result = probe.errors(torch.tensor([value]), torch.ones(1), 0.05, 0.05)
    assert not result["within_tolerance"]


@pytest.mark.parametrize("direction", ["outgoing", "incoming"])
def test_wrapper_preserves_parameter_storage_and_precision_default(
    monkeypatch, direction
):
    """Intercept the lazy vendor import at the real Boltz wrapper boundary."""
    import sys
    import types

    module, x, mask = probe.fixture(4, 32, direction, "holes", 2026)
    seen = {}
    sentinel = torch.zeros_like(x)

    def vendor(pair, **kwargs):
        seen.update(kwargs)
        assert pair is x
        return sentinel

    fake = types.ModuleType("cuequivariance_torch.primitives.triangle")
    fake.triangle_multiplicative_update = vendor
    monkeypatch.setitem(sys.modules, "cuequivariance_torch.primitives.triangle", fake)
    with torch.no_grad():
        assert module(x, mask, use_kernels=True) is sentinel
    assert "precision" not in seen
    expected = probe.operator_kwargs(module, mask, direction)
    assert seen.keys() == expected.keys()
    for key, value in expected.items():
        if isinstance(value, torch.Tensor):
            assert seen[key] is value
        else:
            assert seen[key] == value
    assert {p.dtype for p in module.parameters()} == {torch.float32}


def test_timing_units(monkeypatch):
    ticks = iter([0, 0.010, 1, 1.002, 2, 2.004])
    monkeypatch.setattr(probe.time, "perf_counter", lambda: next(ticks))
    result = probe.measure(lambda: torch.ones(1), torch.device("cpu"), 0, 2)
    assert result["first_measured_call_ms"] == pytest.approx(10)
    assert result["median_ms"] == pytest.approx(3)
    assert result["peak_allocated_bytes"] is None


@pytest.mark.parametrize("flag", ["--atol", "--rtol"])
@pytest.mark.parametrize("value", ["nan", "inf", "-1"])
def test_cli_rejects_invalid_tolerances(monkeypatch, flag, value):
    import sys

    monkeypatch.setattr(sys, "argv", ["benchmark_triangle.py", flag, value])
    with pytest.raises(SystemExit) as exc:
        probe.main()
    assert exc.value.code == 2
