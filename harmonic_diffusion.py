"""Analytic harmonic noising and target scores for the P01 h=0.1 model.

Coordinates are C-alpha positions in angstroms; scores are in inverse
angstroms. The 20-residue chain uses OU contraction and excludes global
translation. ``target_score`` evaluates the paired conditional kernel at
fixed H=0.1, including when training queries were sampled at another time.
Diffusion times here are independent of the physical MD timestep.

Pass reusable ``harmonic_parameters()`` results to avoid repeated
diagonalization. Functions accept [20, 3], [batch, 20, 3], or [batch, 60]
coordinates and preserve that shape. No networks, checkpoint loading,
simulations, random draws, or tensor construction run on import.

Formulas follow the frozen P01 implementation at
experiments/scratch/p01_1m_20ns/runtime/sources/model.py.
"""

import math
from typing import NamedTuple

import torch


N_ATOMS = 20
N_DIMENSIONS = 3
H = 0.1
BOND_LENGTH_ANGSTROM = 3.8
CHAIN_PRECISION = 3.0 / BOND_LENGTH_ANGSTROM**2
CONTRACT = True
USE_KDE = False
PROPOSAL_TIME_MIN = 0.01
# EigenFold's covariance KL cutoff of 2 nats for this 20-C-alpha chain.
PROPOSAL_TIME_MAX = 31.026561698297552


class HarmonicParameters(NamedTuple):
    """Centered modes and fixed-h buffers, in one floating dtype/device."""

    rates: torch.Tensor          # [19], positive eigenvalues of the precision
    modes: torch.Tensor          # [20, 19], orthonormal translation-free basis
    target_decay: torch.Tensor   # [19], exp(-H * rates / 2)
    target_std: torch.Tensor     # [19], sqrt((1 - exp(-H * rates)) / rates)
    score_norm: torch.Tensor     # scalar training-loss normalization


def chain_precision(*, dtype=torch.float64, device=None):
    """Return J=(3/3.8^2) B.T B, where B takes adjacent C-alpha differences."""
    identity = torch.eye(N_ATOMS, dtype=dtype, device=device)
    bonds = identity[1:] - identity[:-1]
    return CHAIN_PRECISION * (bonds.T @ bonds)


def harmonic_parameters(*, dtype=torch.float32, device=None):
    """Build the fixed-h buffers, computing in float64 before casting.

    This follows P01's constructor, including its score normalization
    sqrt(sum(1 / variance_h) / 20). Returned scores remain physical scores;
    ``score_norm`` is only a training-loss scale.
    """
    if dtype not in (torch.float32, torch.float64):
        raise ValueError("Use torch.float32 or torch.float64")
    rates, modes = torch.linalg.eigh(chain_precision())
    rates, modes = rates[1:], modes[:, 1:]
    variance = -torch.expm1(-H * rates) / rates
    values = (rates, modes, torch.exp(-0.5 * H * rates), variance.sqrt(),
              (variance.reciprocal().sum() / N_ATOMS).sqrt())
    return HarmonicParameters(*(value.to(dtype=dtype, device=device) for value in values))


def _atoms(coordinates):
    if not isinstance(coordinates, torch.Tensor) or coordinates.dtype not in (torch.float32, torch.float64):
        raise ValueError("Coordinates must be float32 or float64 PyTorch tensors")
    if coordinates.ndim == 2 and coordinates.shape == (N_ATOMS, N_DIMENSIONS):
        atoms = coordinates.unsqueeze(0)
    elif coordinates.ndim == 2 and coordinates.shape[1] == N_ATOMS * N_DIMENSIONS:
        atoms = coordinates.reshape(-1, N_ATOMS, N_DIMENSIONS)
    elif coordinates.ndim == 3 and coordinates.shape[1:] == (N_ATOMS, N_DIMENSIONS):
        atoms = coordinates
    else:
        raise ValueError("Expected [20,3], [batch,20,3], or [batch,60] coordinates")
    if not len(atoms) or not torch.isfinite(atoms).all():
        raise ValueError("Coordinates must be nonempty and finite")
    return atoms


def _parameters(coordinates, parameters):
    _atoms(coordinates)
    if parameters is None:
        return harmonic_parameters(dtype=coordinates.dtype, device=coordinates.device)
    if not isinstance(parameters, HarmonicParameters):
        raise TypeError("parameters must come from harmonic_parameters()")
    if any(value.dtype != coordinates.dtype or value.device != coordinates.device for value in parameters):
        raise ValueError("Parameters and coordinates must have matching dtype and device")
    return parameters


def center_coordinates(coordinates):
    """Subtract the arithmetic atom mean, preserving input shape/autograd."""
    atoms = _atoms(coordinates)
    return (atoms - atoms.mean(dim=1, keepdim=True)).reshape_as(coordinates)


def ou_parameters(time, parameters):
    """Return modal decay and variance at a nonnegative scalar or tensor time.

    a_k(t)=exp(-lambda_k*t/2); v_k(t)=-expm1(-lambda_k*t)/lambda_k.
    An input time shape [...] produces coefficient shape [..., 19].
    """
    time = torch.as_tensor(time, dtype=parameters.rates.dtype, device=parameters.rates.device)
    if not torch.isfinite(time).all() or (time < 0).any():
        raise ValueError("Diffusion times must be finite and nonnegative")
    exponent = -time[..., None] * parameters.rates
    return torch.exp(exponent / 2), -torch.expm1(exponent) / parameters.rates


def _batch_times(time, atoms):
    times = torch.as_tensor(time, dtype=atoms.dtype, device=atoms.device)
    if times.ndim == 0:
        times = times.expand(len(atoms))
    elif times.shape == (len(atoms), 1):
        times = times[:, 0]
    if times.shape != (len(atoms),):
        raise ValueError("Expected a scalar time or one time per structure")
    return times


def conditional_mean(clean, *, parameters=None):
    """Return the centered, OU-contracted target mean A_H clean at H=0.1."""
    parameters = _parameters(clean, parameters)
    modes = parameters.modes.T @ _atoms(center_coordinates(clean))
    return (parameters.modes @ (parameters.target_decay[None, :, None] * modes)).reshape_as(clean)


def sample_noisy(clean, time=H, *, parameters=None, noise=None, generator=None):
    """Sample x_t=U[a(t) U.T clean + sqrt(v(t)) epsilon].

    ``noise`` is optional standard-normal modal noise [batch,19,3]; supplying
    it avoids a random draw. Otherwise ``generator`` controls the draw.
    At time zero this returns the centered clean coordinates.
    """
    parameters = _parameters(clean, parameters)
    atoms = _atoms(center_coordinates(clean))
    decay, variance = ou_parameters(_batch_times(time, atoms), parameters)
    modal_clean = parameters.modes.T @ atoms
    if noise is None:
        noise = torch.randn(modal_clean.shape, dtype=atoms.dtype, device=atoms.device, generator=generator)
    elif (not isinstance(noise, torch.Tensor) or noise.shape != modal_clean.shape
          or noise.dtype != atoms.dtype or noise.device != atoms.device or not torch.isfinite(noise).all()):
        raise ValueError("noise must be finite [batch,19,3], matching coordinate dtype/device")
    noisy_modes = decay[..., None] * modal_clean + variance.sqrt()[..., None] * noise
    return (parameters.modes @ noisy_modes).reshape_as(clean)


def _target_residual(noisy, clean, parameters):
    atoms, parents = _atoms(noisy), _atoms(clean)
    if parents.dtype != atoms.dtype or parents.device != atoms.device:
        raise ValueError("Clean and noisy coordinates must match dtype and device")
    if len(parents) not in (1, len(atoms)):
        raise ValueError("Provide one clean parent or one parent per noisy structure")
    parent_modes = parameters.modes.T @ (parents - parents.mean(dim=1, keepdim=True))
    query_modes = parameters.modes.T @ (atoms - atoms.mean(dim=1, keepdim=True))
    return parameters.target_decay[None, :, None] * parent_modes - query_modes


def target_score(noisy, clean, *, parameters=None):
    """Return grad_x log q_H(x|clean), always using the fixed H=0.1 target.

    q_H has covariance U diag(target_std^2) U.T on centered coordinates.
    A single parent can broadcast over a batch of queries. No KDE mixture
    weights or learned network predictions enter this analytic target.
    """
    parameters = _parameters(noisy, parameters)
    residual = _target_residual(noisy, clean, parameters)
    score = parameters.modes @ (residual / parameters.target_std.square()[None, :, None])
    return score.reshape_as(noisy)


def conditional_energy(noisy, clean, *, parameters=None):
    """Return -log q_H up to an x-independent constant; shape [batch] or scalar."""
    parameters = _parameters(noisy, parameters)
    residual = _target_residual(noisy, clean, parameters)
    energy = 0.5 * (residual / parameters.target_std[None, :, None]).square().sum(dim=(1, 2))
    return energy[0] if noisy.shape == (N_ATOMS, N_DIMENSIONS) else energy


def sample_prior(count, *, parameters=None, generator=None):
    """Sample the centered harmonic prior with covariance J^+; return [count,20,3]."""
    if isinstance(count, bool) or not isinstance(count, int) or count < 1:
        raise ValueError("count must be a positive integer")
    parameters = harmonic_parameters() if parameters is None else parameters
    noise = torch.randn(count, N_ATOMS - 1, N_DIMENSIONS, dtype=parameters.rates.dtype,
                        device=parameters.rates.device, generator=generator)
    coordinates = parameters.modes @ (noise / parameters.rates.sqrt()[None, :, None])
    return coordinates - coordinates.mean(dim=1, keepdim=True)


def sample_query_times(count, *, parameters=None, generator=None):
    """Sample training proposal times log-uniformly; return [count,1]."""
    if isinstance(count, bool) or not isinstance(count, int) or count < 1:
        raise ValueError("count must be a positive integer")
    parameters = harmonic_parameters() if parameters is None else parameters
    times = torch.empty(count, 1, dtype=parameters.rates.dtype, device=parameters.rates.device)
    return times.uniform_(math.log(PROPOSAL_TIME_MIN), math.log(PROPOSAL_TIME_MAX), generator=generator).exp()


def noising_and_target(clean, *, parameters=None, times=None, noise=None, generator=None):
    """Return (noisy queries, fixed-h target scores, proposal times [batch,1]).

    Queries use their sampled/passed t; paired scores use H=0.1 independently
    of t, matching P01 training with contract=True and use_kde=False.
    """
    parameters = _parameters(clean, parameters)
    atoms = _atoms(clean)
    if times is None:
        times = sample_query_times(len(atoms), parameters=parameters, generator=generator)
    else:
        times = _batch_times(times, atoms)[:, None]
    noisy = sample_noisy(clean, times, parameters=parameters, noise=noise, generator=generator)
    return noisy, target_score(noisy, clean, parameters=parameters), times
