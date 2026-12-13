# Checking triangle kernel performance

Boltz-2 prediction uses Lightning's `bf16-mixed` precision and requests
cuEquivariance kernels unless `--no_kernels` is set. The model disables these
kernels without CUDA or on devices with compute capability below 8. Installing
`boltz[cuda]` or seeing a cuEquivariance call does not prove that a particular
optimized implementation ran.

For example, [cuEquivariance 0.14 release notes](https://github.com/NVIDIA/cuEquivariance/blob/321bedc9bf66b9b8a8258dd220602a817d36c959/CHANGELOG.md)
require BF16 pair tensors **and parameters** for the extended TriMul kernels.
Mixed BF16 with FP32 parameters uses the older implementation. Boltz's wrapper
passes the original parameters without a precision override. The vendor also
limits coverage by exact GPU variant, shapes, gradient state and wheel build.
These rules are version-specific; consult the release notes of the installed
frontend **and** operator packages.

Do not cast the entire model to BF16 to address an operator dispatch condition.
The vendor's local `precision="bfloat16"` override also changes rounding before
LayerNorm. It needs operator and structural/confidence validation before being
adopted in prediction. No prediction precision default is changed here.

## Bounded operator probe

From a source checkout with the Boltz dependencies installed:

```sh
PYTHONPATH=src python scripts/benchmark_triangle.py --device cpu --length 16 --channels 32
PYTHONPATH=src python -m pytest tests/test_triangle_probe.py
```

CPU mode checks only the PyTorch reference; it does not emulate CUDA dispatch.
On an existing CUDA installation compatible with the vendor's support matrix:

```sh
PYTHONPATH=src python scripts/benchmark_triangle.py --device cuda \
  --length 128 --channels 128 --direction outgoing --mask padded \
  --trace-dir traces/outgoing > outgoing.json
PYTHONPATH=src python scripts/benchmark_triangle.py --device cuda \
  --length 128 --channels 128 --direction incoming --mask holes \
  --trace-dir traces/incoming > incoming.json
```

The four cases use the same fixed synthetic inputs and nonzero parameters:

| Case | Operation | Parameter storage |
| --- | --- | --- |
| `reference` | Boltz PyTorch formula, FP32 | FP32 |
| `baseline` | Unchanged Boltz wrapper under BF16 autocast | FP32 |
| `bf16-override` | Vendor call with local BF16 precision override | FP32 |
| `bf16-storage` | Boltz wrapper with only the triangle module cast | BF16 |

Pair inputs default to BF16 in the vendor cases; repeat with
`--pair-dtype float32` to test the other activation control. The reference always
uses the original FP32 inputs. The storage case with FP32 pairs intentionally
does not meet the all-BF16 rule. Also compare `--mask full`, `holes`, and `zero`;
no case converts a dense mask to lengths or changes layout. `--channels 32`
is a deliberately unsupported width for the extended 0.14 kernels. A supported
width alone is insufficient: use a documented GPU/shape for the eligible control.

JSON reports frontend and ops distributions separately, device name/capability,
shapes/strides, mask and parameter dtypes, no-grad state, tuning variables,
first-call and steady synchronized host milliseconds, and CUDA allocator peak
memory. It uses eager execution without CUDA graph capture. First-call time
includes initialization not already performed by the numerical check; it is
not a cold-process measurement. CUDA traces come from a separate untimed call;
inspect their kernel names to establish what executed. A successful call or a
small error is not proof of newest-kernel selection. Older installations that
do not accept the precision override can use `--variants reference baseline`.

Each result is compared to the FP32 reference. The default `atol=0.05`,
`rtol=0.05` is an explicit screening threshold for these synthetic tensors,
not an accuracy guarantee; failed or non-finite comparisons produce exit code 1.
Errors and traces are retained in the JSON/trace output when comparison fails.
The script does not download checkpoints or input data.

## Before proposing a prediction precision change

Record source SHA, checkpoint and input hashes, complete dependency lock,
GPU variant/driver and frontend/ops CUDA wheel versions. Separate a dependency
upgrade from a local override, triangle-only storage conversion, or mask/layout
change. Re-run each in a fresh process on the same device and fixtures.

Use fixed input features or local MSAs, seeds, recycling steps, sampling steps
and sample counts. Include an unchanged repeat to measure nondeterminism.
Compare atom-matched aligned structures, per-residue pLDDT and confidence
summaries, as well as end-to-end wall time and peak memory. Keep preprocessing,
compilation and warm inference times distinguishable. A synthetic TriMul timing
cannot establish Boltz-2 speed or preserved structural quality.
