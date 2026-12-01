"""Harmonic score matching for the Trp-cage Cα chain."""

import math

import torch
import torch.nn.functional as F
from torch import Tensor, nn


class HarmonicGGFLoss(nn.Module):
    """Match the paired harmonic score at bandwidth h on centered coordinates."""

    num_residues = 20

    def __init__(
        self,
        h: float,
        sigma_min: float | None = None,
        sigma_max: float | None = None,
        conditioning_sigma: float | None = None,
        *,
        proposal: str = "ve",
        proposal_time_min: float | None = None,
        proposal_time_max: float | None = None,
    ) -> None:
        """Set the target bandwidth, proposal range, and fixed Boltz noise level."""
        super().__init__()
        if not math.isfinite(h) or h <= 0:
            msg = "h must be positive and finite."
            raise ValueError(msg)
        if proposal == "ve":
            lower, upper = sigma_min, sigma_max
            bounds = "sigma_min <= sigma_max"
        elif proposal == "harmonic":
            lower, upper = proposal_time_min, proposal_time_max
            bounds = "proposal_time_min <= proposal_time_max"
        else:
            msg = f"Unknown GGF proposal {proposal!r}. Expected 've' or 'harmonic'."
            raise ValueError(msg)
        if lower is None or upper is None or not (0 < lower <= upper < math.inf):
            msg = f"Expected 0 < {bounds} < infinity."
            raise ValueError(msg)
        if conditioning_sigma is None or not (0 < conditioning_sigma < math.inf):
            msg = "conditioning_sigma must be positive and finite."
            raise ValueError(msg)
        self.proposal = proposal
        self.log_proposal_min = math.log(lower)
        self.log_proposal_max = math.log(upper)
        self.conditioning_sigma = conditioning_sigma

        # An open Cα chain with an RMS bond length of 3.8 Å.
        identity = torch.eye(self.num_residues, dtype=torch.float64)
        bonds = identity[1:] - identity[:-1]
        rates, modes = torch.linalg.eigh((3 / 3.8**2) * (bonds.T @ bonds))
        # Omit the zero-eigenvalue mode for global translation.
        rates = rates[1:]
        decay = torch.exp(-0.5 * h * rates)
        variance = -torch.expm1(-h * rates) / rates
        precision = variance.reciprocal()
        score_norm = (precision.sum() / self.num_residues).sqrt()
        self.register_buffer("modes", modes[:, 1:].contiguous(), persistent=False)
        self.register_buffer("rates", rates[:, None], persistent=False)
        self.register_buffer("target_decay", decay[:, None], persistent=False)
        self.register_buffer("target_precision", precision[:, None], persistent=False)
        self.register_buffer("score_norm", score_norm, persistent=False)

    @torch.no_grad()
    def noising_and_target(self, clean_ca: Tensor) -> tuple[Tensor, Tensor]:
        """Draw proposal queries and return their paired fixed-h target scores."""
        if clean_ca.ndim != 3 or clean_ca.shape[1:] != (self.num_residues, 3):
            msg = f"Expected Cα coordinates with shape (batch, {self.num_residues}, 3)."
            raise ValueError(msg)

        clean_ca = clean_ca - clean_ca.mean(dim=1, keepdim=True)
        level = (
            clean_ca.new_empty((len(clean_ca), 1, 1))
            .uniform_(self.log_proposal_min, self.log_proposal_max)
            .exp()
        )
        modes = self.modes.to(clean_ca)
        clean_modes = modes.T @ clean_ca
        if self.proposal == "harmonic":
            rates = self.rates.to(clean_ca)
            exponent = -level * rates
            proposal_decay = torch.exp(0.5 * exponent)
            proposal_std = (-torch.expm1(exponent) / rates).sqrt()
            noise = torch.randn_like(clean_modes)
            query_modes = proposal_decay * clean_modes + proposal_std * noise
            noisy_ca = modes @ query_modes
        else:
            noise = torch.randn_like(clean_ca)
            noisy_ca = clean_ca + level * (noise - noise.mean(dim=1, keepdim=True))
            query_modes = modes.T @ noisy_ca

        decay = self.target_decay.to(clean_ca)
        precision = self.target_precision.to(clean_ca)
        target_score = modes @ ((decay * clean_modes - query_modes) * precision)
        return noisy_ca, target_score

    def forward(self, score: Tensor, target: Tensor) -> Tensor:
        """Return MSE in units of the harmonic score norm."""
        score_norm = self.score_norm.to(score)
        return F.mse_loss(score / score_norm, target / score_norm)
