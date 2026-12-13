"""Bounded TriMul inference probe; synthetic inputs are not a quality benchmark."""

import argparse
import copy
import importlib.metadata
import json
import math
import os
import platform
import statistics
import time
from pathlib import Path

import numpy as np
import torch

from boltz.model.layers.triangular_mult import (
    TriangleMultiplicationIncoming,
    TriangleMultiplicationOutgoing,
)


def fixture(length, channels, direction, mask_kind, seed):
    """Create nonzero, repeatable CPU inputs shared by every precision variant."""
    torch.manual_seed(seed)
    np.random.seed(seed)
    cls = (
        TriangleMultiplicationOutgoing
        if direction == "outgoing"
        else TriangleMultiplicationIncoming
    )
    module = cls(channels).eval()
    # Boltz initializes p_out to zero. Leaving it zero hides numerical failures.
    with torch.no_grad():
        for name, parameter in module.named_parameters():
            if name.endswith("weight") and "norm" in name:
                parameter.uniform_(0.8, 1.2)
            else:
                parameter.normal_(0, 0.1)
    x = torch.randn(1, length, length, channels)
    mask = torch.ones(1, length, length)
    if mask_kind == "padded":
        mask[:, -max(1, length // 4) :, :] = 0
        mask[:, :, -max(1, length // 4) :] = 0
    elif mask_kind == "holes":
        mask[:, ::3, 1::3] = 0
    elif mask_kind == "zero":
        mask.zero_()
    return module, x, mask


def operator_kwargs(module, mask, direction):
    """Use exactly the parameter leaves passed by Boltz's triangle wrapper."""
    return {
        "direction": direction,
        "mask": mask,
        "norm_in_weight": module.norm_in.weight,
        "norm_in_bias": module.norm_in.bias,
        "p_in_weight": module.p_in.weight,
        "g_in_weight": module.g_in.weight,
        "norm_out_weight": module.norm_out.weight,
        "norm_out_bias": module.norm_out.bias,
        "p_out_weight": module.p_out.weight,
        "g_out_weight": module.g_out.weight,
        "eps": 1e-5,
    }


def errors(actual, expected, atol, rtol):
    """Report finite-aware error and a screening tolerance, not quality evidence."""
    a, b = actual.float(), expected.float()
    finite = bool(torch.isfinite(a).all() and torch.isfinite(b).all())
    if not finite:
        return {
            "finite": False,
            "within_tolerance": False,
            "max_abs": None,
            "rms": None,
            "relative_l2": None,
        }
    delta = a - b
    return {
        "finite": True,
        "within_tolerance": bool(torch.allclose(a, b, atol=atol, rtol=rtol)),
        "max_abs": delta.abs().max().item(),
        "rms": delta.square().mean().sqrt().item(),
        "relative_l2": (delta.norm() / b.norm().clamp_min(1e-12)).item(),
    }


def measure(call, device, warmup, repeats):
    """Measure synchronized host latency; exclude initialization and profiling."""
    synchronize = torch.cuda.synchronize if device.type == "cuda" else lambda: None
    start = time.perf_counter()
    result = call()
    synchronize()
    first_ms = 1000 * (time.perf_counter() - start)
    del result
    for _ in range(warmup):
        call()
    synchronize()
    if device.type == "cuda":
        torch.cuda.reset_peak_memory_stats(device)
        before = torch.cuda.memory_allocated(device)
    samples = []
    for _ in range(repeats):
        synchronize()
        start = time.perf_counter()
        result = call()
        synchronize()
        samples.append(1000 * (time.perf_counter() - start))
        del result
    return {
        "first_measured_call_ms": first_ms,
        "median_ms": statistics.median(samples),
        "samples_ms": samples,
        "peak_allocated_bytes": (
            torch.cuda.max_memory_allocated(device) if device.type == "cuda" else None
        ),
        "incremental_peak_bytes": (
            torch.cuda.max_memory_allocated(device) - before
            if device.type == "cuda"
            else None
        ),
    }


def environment(device):
    """Record installed frontend and binary distributions separately."""
    versions = {}
    for name in (
        "boltz",
        "torch",
        "numpy",
        "scipy",
        "cuequivariance",
        "cuequivariance-torch",
        "cuequivariance-ops-cu12",
        "cuequivariance-ops-cu13",
        "cuequivariance-ops-torch-cu12",
        "cuequivariance-ops-torch-cu13",
        "triton",
    ):
        try:
            versions[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            versions[name] = None
    return {
        "python": platform.python_version(),
        "packages": versions,
        "torch_cuda": torch.version.cuda,
        "device": str(device),
        "gpu_name": torch.cuda.get_device_name(device)
        if device.type == "cuda"
        else None,
        "capability": (
            list(torch.cuda.get_device_capability(device))
            if device.type == "cuda"
            else None
        ),
        "compile": False,
        "cuda_graph_capture": False,
        "grad_enabled": torch.is_grad_enabled(),
        "matmul_precision": torch.get_float32_matmul_precision(),
        "tuning_env": {k: v for k, v in os.environ.items() if k.startswith("CUEQ_")},
    }


def run(args):
    """Compare unchanged wrapper, local override and triangle-only storage cast."""
    device = torch.device(args.device)
    if device.type == "cuda" and not torch.cuda.is_available():
        raise RuntimeError(
            "CUDA is unavailable; use --device cpu for reference checks only"
        )
    torch.set_float32_matmul_precision("highest")
    for key in ("CUEQ_DEFAULT_CONFIG", "CUEQ_DISABLE_AOT_TUNING"):
        os.environ.setdefault(key, "1")
    model, x, mask = fixture(
        args.length, args.channels, args.direction, args.mask, args.seed
    )
    model, x, mask = model.to(device), x.to(device), mask.to(device)
    with torch.no_grad():
        expected = model(x, mask, use_kernels=False)
        report = {
            "environment": environment(device),
            "arguments": vars(args).copy(),
            "shape": list(x.shape),
            "stride": list(x.stride()),
            "mask_dtype": str(mask.dtype),
            "mask_nonzero": int(mask.count_nonzero()),
            "checkpoint": None,
            "scope": "synthetic operator only",
            "cases": {},
        }
        variants = ["reference"] if device.type == "cpu" else args.variants
        for variant in variants:
            current = copy.deepcopy(model)
            pair = (
                x if variant == "reference" else x.to(getattr(torch, args.pair_dtype))
            )
            if variant == "bf16-storage":
                current.to(torch.bfloat16)
            kwargs = operator_kwargs(current, mask, args.direction)

            def call(current=current, pair=pair, kwargs=kwargs, variant=variant):
                if variant == "reference":
                    return current(pair, mask, use_kernels=False)
                with torch.autocast("cuda", dtype=torch.bfloat16):
                    if variant == "bf16-override":
                        from cuequivariance_torch.primitives.triangle import (
                            triangle_multiplicative_update,
                        )

                        return triangle_multiplicative_update(
                            pair, **kwargs, precision="bfloat16"
                        )
                    return current(pair, mask, use_kernels=True)

            entry = {
                "pair_dtype": str(pair.dtype),
                "parameter_dtypes": sorted(
                    {str(p.dtype) for p in current.parameters()}
                ),
                "autocast": variant != "reference",
                "precision_override": "bfloat16"
                if variant == "bf16-override"
                else None,
            }
            output = call()
            entry["error_vs_fp32_reference"] = errors(
                output, expected, args.atol, args.rtol
            )
            del output
            entry.update(measure(call, device, args.warmup, args.repeats))
            # A separate call records evidence; profiler overhead is not timed.
            if args.trace_dir and device.type == "cuda":
                path = Path(args.trace_dir)
                path.mkdir(parents=True, exist_ok=True)
                with torch.profiler.profile(
                    activities=[
                        torch.profiler.ProfilerActivity.CPU,
                        torch.profiler.ProfilerActivity.CUDA,
                    ]
                ) as prof:
                    call()
                    torch.cuda.synchronize()
                trace = path / f"{variant}.json"
                prof.export_chrome_trace(str(trace))
                entry["trace"] = str(trace)
                entry["cuda_kernel_names"] = sorted(
                    {
                        e.name
                        for e in prof.events()
                        if e.device_type == torch.autograd.DeviceType.CUDA
                    }
                )
            report["cases"][variant] = entry
            del call, current, kwargs, pair
    return report


def main():
    """Run a bounded probe and fail on numerical screening failures."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", choices=["cpu", "cuda"], default="cpu")
    parser.add_argument("--length", type=int, default=128)
    parser.add_argument("--channels", type=int, default=128)
    parser.add_argument(
        "--direction", choices=["incoming", "outgoing"], default="outgoing"
    )
    parser.add_argument(
        "--mask", choices=["full", "padded", "holes", "zero"], default="padded"
    )
    parser.add_argument(
        "--pair-dtype", choices=["float32", "bfloat16"], default="bfloat16"
    )
    parser.add_argument(
        "--variants",
        nargs="+",
        default=["reference", "baseline", "bf16-override", "bf16-storage"],
        choices=["reference", "baseline", "bf16-override", "bf16-storage"],
    )
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--warmup", type=int, default=2)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--atol", type=float, default=0.05)
    parser.add_argument("--rtol", type=float, default=0.05)
    parser.add_argument("--trace-dir")
    args = parser.parse_args()
    if not 2 <= args.length <= 512 or args.channels not in (32, 128):
        parser.error("bounded probe requires length 2..512 and channels 32 or 128")
    if not 0 <= args.warmup <= 20 or not 1 <= args.repeats <= 100:
        parser.error("warmup must be 0..20 and repeats 1..100")
    if not all(math.isfinite(t) and t >= 0 for t in (args.atol, args.rtol)):
        parser.error("tolerances must be finite and nonnegative")
    report = run(args)
    print(json.dumps(report, indent=2, allow_nan=False))
    if not all(
        c["error_vs_fp32_reference"]["within_tolerance"]
        for c in report["cases"].values()
    ):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
