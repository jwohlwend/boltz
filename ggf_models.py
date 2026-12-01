import math

import torch
from torch import nn
from torch.nn import functional as F

from ggf_score_matching import ggf_score_matching
from utils import TransformerLayer


class _GGFNetwork(nn.Module):
    def __init__(self, settings, n_atoms, *, potential=False):
        super().__init__()
        if not isinstance(n_atoms, int) or n_atoms < 2:
            raise ValueError('n_atoms must be >= 2')
        if settings.get('dropout', 0) or (not potential and settings.get('potential', False)):
            raise ValueError('Direct GGF requires potential=False; all models require dropout=0')

        width, depth = settings['width'], settings['depth']
        heads, head_dim = settings.get('heads', 8), settings.get('head_dim', 64)
        self.n_atoms = n_atoms
        self.register_buffer('node_identity', torch.eye(n_atoms))
        self.register_buffer('fixed_time_features', torch.tensor([-0.5, 1.0, 0.0, -1.0]))
        self.edge_embedding = nn.Linear(3, width)
        self.node_embedding = nn.Linear(n_atoms + 4, width)
        self.layers = nn.ModuleList(TransformerLayer(width, heads, head_dim) for _ in range(depth))
        self.node_decoder = (nn.Linear(width, 1, bias=False) if potential
                             else nn.Linear(n_atoms * width, 3 * n_atoms))
        self.apply(self._initialize)

    @staticmethod
    def _initialize(module):
        if isinstance(module, nn.Linear):
            std = math.sqrt(1 / module.in_features) / 0.87962566103423978
            nn.init.trunc_normal_(module.weight, std=std, a=-2 * std, b=2 * std)
            if module.bias is not None:
                nn.init.zeros_(module.bias)

    def _as_atoms(self, coordinates):
        n = self.n_atoms
        if coordinates.ndim not in (2, 3) or coordinates.shape[1:] not in ((3 * n,), (n, 3)):
            raise ValueError(f'Expected [B,{n},3] or [B,{3*n}]')
        return coordinates.reshape(coordinates.shape[0], n, 3)

    def _node_states(self, coordinates, time=None):
        n = self.n_atoms
        x = self._as_atoms(coordinates)
        x = x - x.mean(dim=1, keepdim=True)
        batch = x.shape[0]
        identity = self.node_identity.expand(batch, -1, -1)
        if time is None:
            features = self.fixed_time_features.expand(batch, n, -1)
        else:
            time = torch.as_tensor(time, dtype=x.dtype, device=x.device)
            if time.ndim == 0:
                time = time.expand(batch)
            if time.shape == (batch, 1):
                time = time[:, 0]
            if time.shape != (batch,):
                raise ValueError('Expected a scalar time or one time per structure')
            angle = 2 * math.pi * time
            features = torch.stack((time - 0.5, angle.cos(), angle.sin(),
                                    -(2 * angle).cos()), dim=-1)
            features = features[:, None].expand(-1, n, -1)
        nodes = self.node_embedding(torch.cat([identity, features], dim=-1))
        edges = self.edge_embedding(x[:, None] - x[:, :, None])
        for layer in self.layers:
            nodes = layer(nodes, edges)
        return nodes

    def forward(self, coordinates):
        return -self.node_decoder(self._node_states(coordinates).flatten(1)).reshape_as(coordinates)


class _VPModel(_GGFNetwork):
    """Shared VP schedule, centered perturbations, and variance-weighted DSM."""

    def __init__(self, settings, n_atoms=20, coordinate_std=1.0, *, beta_min=0.1,
                 beta_max=20.0, time_min=1e-5, time_max=1.0,
                 weight_midpoint=0.3, eval_time=1e-5, _potential=False):
        values = (coordinate_std, beta_min, beta_max, time_min, time_max, eval_time)
        if not all(math.isfinite(value) and value > 0 for value in values):
            raise ValueError('VP scales, times, and beta values must be positive and finite')
        if beta_max < beta_min or not time_min < time_max <= 1 or eval_time > 1:
            raise ValueError('Expected beta_min <= beta_max and 0 < time_min < time_max <= 1')
        if weight_midpoint is not None and not 0 < weight_midpoint < 1:
            raise ValueError('weight_midpoint must be between zero and one, or None')
        super().__init__(settings, n_atoms, potential=_potential)
        self.beta_min, self.beta_max = float(beta_min), float(beta_max)
        self.time_min, self.time_max = float(time_min), float(time_max)
        self.weight_midpoint, self.eval_time = weight_midpoint, float(eval_time)
        self.register_buffer('coordinate_std', torch.tensor(float(coordinate_std)))
        angle = 2 * math.pi * self.eval_time
        self.fixed_time_features.copy_(torch.tensor(
            [self.eval_time - 0.5, math.cos(angle), math.sin(angle), -math.cos(2 * angle)]
        ))

    def noise_parameters(self, time):
        """Return the VP conditional mean multiplier and normalized noise std."""
        log_alpha = -0.5 * self.beta_min * time - 0.25 * (self.beta_max - self.beta_min) * time.square()
        return log_alpha.exp(), (-torch.expm1(2 * log_alpha)).sqrt()

    def loss(self, data):
        with torch.no_grad():
            clean = self._as_atoms(data)
            clean = clean - clean.mean(dim=1, keepdim=True)
            time = data.new_empty(len(data)).uniform_(self.time_min, self.time_max)
            alpha, sigma = self.noise_parameters(time)
            noise = torch.randn_like(clean)
            noise -= noise.mean(dim=1, keepdim=True)
            std = sigma[:, None, None] * self.coordinate_std
            noisy = alpha[:, None, None] * clean + std * noise
        score = self._as_atoms(self(noisy.reshape_as(data), time))
        errors = (noise + std * score).square().mean(dim=(1, 2))
        if self.weight_midpoint is not None:
            midpoint = self.weight_midpoint
            errors = errors * torch.where(time <= midpoint, 1 / (2 * midpoint),
                                          1 / (2 * (1 - midpoint)))
        return errors.mean()

    def sample_prior(self, count, generator=None):
        if not isinstance(count, int) or count < 1:
            raise ValueError('count must be a positive integer')
        noise = torch.randn(count, self.n_atoms, 3, device=self.coordinate_std.device,
                            dtype=self.coordinate_std.dtype, generator=generator)
        return self.coordinate_std * (noise - noise.mean(dim=1, keepdim=True))


class VPDiffusionModel(_VPModel):
    """ScoreMD VP energy model returning ``-grad_x E`` in physical Å⁻¹.

    The coordinate derivative includes the normalization chain rule. Existing
    energy-head checkpoint names, initialization, loss, and scores are unchanged.
    """

    def __init__(self, settings, n_atoms=20, coordinate_std=1.0, **vp_settings):
        super().__init__(settings, n_atoms, coordinate_std, _potential=True, **vp_settings)

    def energy(self, coordinates, time=None):
        """Return one dimensionless scalar energy per structure."""
        nodes = self._node_states(coordinates / self.coordinate_std, time)
        return self.node_decoder(nodes).sum(dim=(1, 2))

    def energy_and_score(self, coordinates, time=None, create_graph=None):
        # MD only needs first coordinate derivatives. Training differentiates
        # those derivatives again to obtain parameter gradients for DSM.
        if create_graph is None:
            create_graph = self.training and torch.is_grad_enabled()
        with torch.inference_mode(False), torch.enable_grad():
            if torch.is_inference(coordinates):
                coordinates = coordinates.clone()
            if not coordinates.requires_grad:
                coordinates = coordinates.detach().requires_grad_(True)
            if isinstance(time, torch.Tensor) and torch.is_inference(time):
                time = time.clone()
            energy = self.energy(coordinates, time)
            score = -torch.autograd.grad(energy.sum(), coordinates, create_graph=create_graph)[0]
        return (energy, score) if create_graph else (energy.detach(), score.detach())

    def forward(self, coordinates, time=None):
        return self.energy_and_score(coordinates, time)[1]


class VPDirectScoreModel(_VPModel):
    """Predict a centered vector score directly, without a scalar energy head.

    The shared backbone sees unit-variance coordinates. Its flattened 3N
    decoder predicts the normalized-coordinate score; dividing by the fitted
    coordinate standard deviation returns a physical Å⁻¹ score. The VP DSM
    objective, time conditioning, and prior are shared with the energy model.
    """

    def forward(self, coordinates, time=None):
        nodes = self._node_states(coordinates / self.coordinate_std, time)
        prediction = -self.node_decoder(nodes.flatten(1)).reshape(-1, self.n_atoms, 3)
        prediction = prediction - prediction.mean(dim=1, keepdim=True)
        return (prediction / self.coordinate_std).reshape_as(coordinates)


class IsotropicGGFModel(_GGFNetwork):
    """Direct score model: forward(x) = bandwidth_z**2 * score(x)."""

    def __init__(self, settings, n_atoms=5, bandwidth_z=None):
        if bandwidth_z is None or not math.isfinite(bandwidth_z) or bandwidth_z <= 0:
            raise ValueError('Provide a positive, finite bandwidth_z')
        super().__init__(settings, n_atoms)
        self.bandwidth_z = float(bandwidth_z)

    def forward(self, coordinates):
        return self.bandwidth_z**2 * super().forward(coordinates)

    def loss(self, data):
        bandwidth_squared = self.bandwidth_z**2
        return ggf_score_matching(
            lambda coordinates: self(coordinates) / bandwidth_squared,
            data,
            sigma=self.bandwidth_z,
        )


def _harmonic_modes(n_atoms, precision):
    if precision is None:
        # EigenFold's C-alpha chain prior, with coordinates in angstroms.
        identity = torch.eye(n_atoms, dtype=torch.float64)
        bonds = identity[1:] - identity[:-1]
        precision = (3 / 3.8**2) * (bonds.T @ bonds)
    else:
        precision = torch.as_tensor(precision, dtype=torch.float64, device='cpu').detach()
        if precision.shape != (n_atoms, n_atoms) or not torch.isfinite(precision).all():
            raise ValueError('precision must be a finite [n_atoms, n_atoms] matrix')
        tolerance = 1e-7 * precision.abs().max().item()
        if not torch.allclose(precision, precision.T, atol=tolerance, rtol=0):
            raise ValueError('precision must be symmetric')
        if not (precision.sum(dim=1).abs() <= tolerance).all():
            raise ValueError('precision must have zero row sums')
        # Remove roundoff in the translation mode before diagonalizing.
        precision = (precision + precision.T) / 2
        row_mean = precision.mean(dim=1, keepdim=True)
        precision = precision - row_mean - row_mean.T + row_mean.mean()

    rates, modes = torch.linalg.eigh(precision)
    tolerance = n_atoms * torch.finfo(rates.dtype).eps * rates.abs().max()
    if rates[1] <= tolerance:
        raise ValueError('precision must be positive definite on centered coordinates')
    return rates[1:], modes[:, 1:]


def _eigenfold_max_time(rates):
    """Solve EigenFold's training covariance KL cutoff of 2 nats."""
    def covariance_kl(time):
        exponent = -rates * time
        return 1.5 * (-torch.log(-torch.expm1(exponent)) - exponent.exp()).sum().item()

    lower, upper = 0.0, rates[0].reciprocal().item()
    while covariance_kl(upper) > 2:
        upper *= 2
    for _ in range(60):
        midpoint = (lower + upper) / 2
        if covariance_kl(midpoint) > 2:
            lower = midpoint
        else:
            upper = midpoint
    return upper


def _ca_frames(coordinates):
    """Stable proper local frames for lifting residue templates onto a Cα trace."""
    before = torch.cat((coordinates[:, 1:2] - coordinates[:, :1],
                        coordinates[:, 1:] - coordinates[:, :-1]), dim=1)
    after = torch.cat((coordinates[:, 1:] - coordinates[:, :-1],
                       coordinates[:, -1:] - coordinates[:, -2:-1]), dim=1)
    tangent = before + after
    fallback = torch.zeros_like(tangent)
    fallback[..., 0] = 1
    tangent = torch.where(tangent.norm(dim=-1, keepdim=True) > 1e-7, tangent, fallback)
    tangent = F.normalize(tangent, dim=-1)
    normal = torch.linalg.cross(before, after, dim=-1)
    normal = normal - (normal * tangent).sum(dim=-1, keepdim=True) * tangent
    # Choose the least-aligned Cartesian axis for straight/degenerate traces.
    axis = F.one_hot(tangent.abs().argmin(dim=-1), num_classes=3).to(tangent.dtype)
    fallback = torch.linalg.cross(tangent, axis, dim=-1)
    threshold = 1e-6 * before.norm(dim=-1, keepdim=True) * after.norm(dim=-1, keepdim=True)
    normal = torch.where(normal.norm(dim=-1, keepdim=True) > threshold.clamp_min(1e-7), normal, fallback)
    normal = F.normalize(normal, dim=-1)
    return torch.stack((tangent, normal, torch.linalg.cross(tangent, normal, dim=-1)), dim=-1)


class HarmonicGGFModel(_GGFNetwork):
    """Predict the raw fixed-time harmonic score on centered coordinates.

    `h` sets the target kernel. Query times are log-uniform between 0.01
    and EigenFold's covariance KL cutoff, unless `proposal_time_max` is given.
    Set `settings['use_kde']` to mix all target kernels in the minibatch.
    Noise is additive by default. Set `settings['contract']` for OU contraction.
    Supply `precision` to replace the default C-alpha chain Laplacian.
    """

    proposal_time_min = 0.01

    def __init__(self, settings, n_atoms=5, h=0.01, *, precision=None, proposal_time_max=None,
                 all_atom_metadata_file=None):
        if not math.isfinite(h) or h <= 0:
            raise ValueError('h must be a positive, finite diffusion time')
        super().__init__(settings, n_atoms)
        self.all_atom = all_atom_metadata_file is not None
        self.edm_preconditioning = settings.get('edm_preconditioning', False)
        if type(self.edm_preconditioning) is not bool or self.edm_preconditioning and not self.all_atom:
            raise ValueError('EDM preconditioning requires an all-atom harmonic model')
        if self.all_atom:
            import numpy as np
            if precision is not None:
                raise ValueError('All-atom models retain the original C-alpha chain precision')
            with np.load(all_atom_metadata_file, allow_pickle=False) as metadata:
                ca_indices = torch.as_tensor(metadata['ca_indices'].copy(), dtype=torch.long)
                residues = torch.as_tensor(metadata['atom_residue_indices'].copy(), dtype=torch.long)
                template = torch.as_tensor(metadata['prior_template_angstrom'].copy(), dtype=torch.float64)
                sigma_data = float(metadata['edm_sigma_data'])
            if (ca_indices.shape != (20,) or len(ca_indices.unique()) != 20
                    or ca_indices.min() < 0 or ca_indices.max() >= n_atoms
                    or residues.shape != (n_atoms,) or residues.min() != 0 or residues.max() != 19
                    or not torch.equal(residues[ca_indices], torch.arange(20))
                    or template.shape != (n_atoms, 3) or not torch.isfinite(template).all()
                    or not math.isfinite(sigma_data) or sigma_data <= 0):
                raise ValueError('Invalid all-atom mapping, prior template, or training-only EDM scale')
            ca_rates, ca_modes = _harmonic_modes(20, None)
            embedded = torch.zeros(n_atoms, 19, dtype=torch.float64)
            embedded[ca_indices] = ca_modes
            # The complement has zero springs. Remove global translation once;
            # its finite-time variance remains h, rather than dividing by zero.
            span = torch.cat((torch.ones(n_atoms, 1, dtype=torch.float64) / math.sqrt(n_atoms), embedded), dim=1)
            complement = torch.linalg.qr(span, mode='complete').Q[:, 20:]
            rates = torch.cat((torch.zeros(n_atoms - 20, dtype=torch.float64), ca_rates))
            modes = torch.cat((complement, embedded), dim=1)
            self.register_buffer('ca_indices', ca_indices)
            self.register_buffer('atom_residue_indices', residues)
            self.register_buffer('ca_prior_rates', ca_rates.to(self.node_identity.dtype))
            self.register_buffer('ca_prior_modes', ca_modes.to(self.node_identity.dtype))
            template_ca = template[ca_indices]
            template_frames = _ca_frames(template_ca[None])[0]
            offsets = template - template_ca[residues]
            local = torch.einsum('ni,nij->nj', offsets, template_frames[residues])
            self.register_buffer('prior_residue_offsets', local.to(self.node_identity.dtype))
            self.register_buffer('edm_sigma_data', torch.tensor(sigma_data, dtype=self.node_identity.dtype))
            self.inference_batch_size = int(settings.get('inference_batch_size', 4))
            if self.inference_batch_size < 1:
                raise ValueError('inference_batch_size must be positive')
        else:
            rates, modes = _harmonic_modes(n_atoms, precision)
        if proposal_time_max is None:
            proposal_time_max = _eigenfold_max_time(rates[rates > 0] if self.all_atom else rates)
        if not math.isfinite(proposal_time_max) or proposal_time_max < self.proposal_time_min:
            raise ValueError('proposal_time_max must be finite and at least 0.01')
        self.proposal_time_max = float(proposal_time_max)
        self.use_kde = settings.get('use_kde', False)
        self.contract = settings.get('contract', False)

        if self.all_atom:
            target_variance = torch.where(rates > 0,
                -torch.expm1(-h * rates) / rates.clamp_min(torch.finfo(rates.dtype).tiny),
                torch.full_like(rates, h))
        else:
            target_variance = -torch.expm1(-h * rates) / rates
        dtype = self.node_identity.dtype
        self.register_buffer('rates', rates.to(dtype))
        self.register_buffer('modes', modes.to(dtype))
        target_decay = torch.exp(-0.5 * h * rates) if self.contract else torch.ones_like(rates)
        self.register_buffer('target_decay', target_decay.to(dtype))
        self.register_buffer('target_std', target_variance.sqrt().to(dtype))
        # EigenFold score_norm(h, adj=False), since the target is the raw score.
        self.register_buffer('score_norm', (target_variance.reciprocal().sum() / n_atoms).sqrt().to(dtype))
        if self.all_atom:
            # The same buffers exist in both arms; only forward preconditioning differs.
            data_variance = sigma_data ** 2
            self.register_buffer('edm_c_in', (data_variance + target_variance).rsqrt().to(dtype))
            self.register_buffer('edm_c_skip', (data_variance / (data_variance + target_variance)).to(dtype))
            self.register_buffer('edm_c_out', (sigma_data * target_variance.sqrt()
                                              / (data_variance + target_variance).sqrt()).to(dtype))

    def forward(self, coordinates):
        if self.edm_preconditioning:
            modes = self.modes.T @ self._as_atoms(coordinates)
            normalized = self.modes @ (self.edm_c_in[None, :, None] * modes)
            residual = self._as_atoms(super().forward(normalized.reshape_as(coordinates)))
            denoised = (self.edm_c_skip[None, :, None] * modes
                        + self.edm_c_out[None, :, None] * (self.modes.T @ residual))
            score = self.modes @ ((denoised - modes) / self.target_std.square()[None, :, None])
            return score.reshape_as(coordinates)
        prediction = self._as_atoms(super().forward(coordinates))
        prediction = prediction - prediction.mean(dim=1, keepdim=True)
        return (self.score_norm * prediction).reshape_as(coordinates)

    def sample_prior(self, count, generator=None):
        if not isinstance(count, int) or count < 1:
            raise ValueError('count must be a positive integer')
        if self.all_atom:
            noise = torch.randn(count, 19, 3, device=self.rates.device,
                                dtype=self.rates.dtype, generator=generator)
            ca = self.ca_prior_modes @ (noise / self.ca_prior_rates.sqrt()[None, :, None])
            frames = _ca_frames(ca)
            coordinates = (ca[:, self.atom_residue_indices]
                           + torch.einsum('nj,bnij->bni', self.prior_residue_offsets,
                                          frames[:, self.atom_residue_indices]))
            # Idealized local geometry only initializes the prior. No constraints
            # are imposed on the all-atom training targets or learned dynamics.
            coordinates[:, self.ca_indices] = ca
            return coordinates - coordinates.mean(dim=1, keepdim=True)
        noise = torch.randn(count, self.n_atoms - 1, 3, device=self.rates.device,
                            dtype=self.rates.dtype, generator=generator)
        coordinates = self.modes @ (noise / self.rates.sqrt()[None, :, None])
        return coordinates - coordinates.mean(dim=1, keepdim=True)

    def loss(self, data):
        with torch.no_grad():
            clean = self.modes.T @ self._as_atoms(data)
            times = data.new_empty(data.shape[0], 1).uniform_(
                math.log(self.proposal_time_min), math.log(self.proposal_time_max)
            ).exp()
            exponent = -times * self.rates
            if self.all_atom:
                proposal_variance = torch.where(self.rates > 0,
                    -torch.expm1(exponent) / self.rates.clamp_min(torch.finfo(self.rates.dtype).tiny), times)
                proposal_std = proposal_variance.sqrt()
            else:
                proposal_std = (-torch.expm1(exponent) / self.rates).sqrt()
            noisy = (exponent / 2).exp().unsqueeze(-1) * clean if self.contract else clean
            noisy = noisy + proposal_std.unsqueeze(-1) * torch.randn_like(clean)

            means = self.target_decay.unsqueeze(-1) * clean
            if self.use_kde:
                # Euclidean distances in whitened modes give Mahalanobis distances.
                std = self.target_std.unsqueeze(-1)
                distances = torch.cdist(
                    (noisy / std).flatten(1),
                    (means / std).flatten(1),
                    compute_mode='donot_use_mm_for_euclid_dist',
                )
                weights = torch.softmax(-0.5 * distances.square(), dim=1)
                means = (weights @ means.flatten(1)).reshape_as(means)

            target = self.modes @ ((means - noisy) / self.target_std.square().unsqueeze(-1))
            coordinates = (self.modes @ noisy).reshape_as(data)

        return F.mse_loss(self(coordinates) / self.score_norm, target.reshape_as(data) / self.score_norm)


def build_model(model_config, n_atoms, coordinate_std=None):
    """Construct an experiment model; legacy harmonic configs remain valid.

    A restored VP checkpoint supplies its normalization buffer through the
    state dict. Fresh training passes a standard deviation fit on training
    coordinates only.
    """
    kind = model_config.get('kind', 'harmonic_ggf')
    architecture = model_config['architecture']
    if kind == 'vp':
        settings = dict(model_config.get('vp', {}))
        saved_std = settings.pop('coordinate_std', 1.0)
        head = settings.pop('head', 'energy')
        if head not in ('energy', 'score'):
            raise ValueError(f'Unknown VP head: {head}')
        model_class = VPDiffusionModel if head == 'energy' else VPDirectScoreModel
        return model_class(architecture, n_atoms=n_atoms,
                           coordinate_std=saved_std if coordinate_std is None else coordinate_std,
                           **settings)
    if kind == 'harmonic_ggf':
        settings = dict(model_config.get('harmonic', {}))
        h = settings.pop('h', 5.0)
        precision = settings.pop('precision', None)
        proposal_time_max = settings.pop('proposal_time_max', None)
        all_atom_metadata_file = settings.pop('all_atom_metadata_file', None)
        return HarmonicGGFModel({**architecture, **settings}, n_atoms=n_atoms, h=h,
                                precision=precision, proposal_time_max=proposal_time_max,
                                all_atom_metadata_file=all_atom_metadata_file)
    raise ValueError(f'Unknown model kind: {kind}')
