"""Caller-boundary regression checks; no cuEquivariance execution is simulated."""

import pytest
import torch
from torch import nn

from boltz.model.layers.triangular_attention.attention import TriangleAttention


class AttentionBoundary(nn.Module):
    def forward(self, q_x, kv_x, tri_bias, mask_bias, mask, use_kernels=False):
        self.mask = mask
        self.mask_bias = mask_bias
        self.use_kernels = use_kernels
        return q_x


@pytest.mark.parametrize("starting", [False, True])
@pytest.mark.parametrize("use_kernels", [False, True])
@pytest.mark.parametrize("kind", ["full", "padded", "holes", "zero"])
def test_mask_bias_is_only_materialized_for_reference_path(starting, use_kernels, kind):
    torch.manual_seed(2026)
    layer = TriangleAttention(32, 8, 2, starting=starting).eval()
    boundary = AttentionBoundary()
    layer.mha = boundary
    x = torch.randn(1, 8, 8, 32)
    mask = torch.ones(1, 8, 8)
    if kind == "padded":
        mask[:, -2:, :] = 0
        mask[:, :, -2:] = 0
    elif kind == "holes":
        mask[:, ::3, 1::3] = 0
    elif kind == "zero":
        mask.zero_()
    oriented_x = x if starting else x.transpose(-2, -3)
    oriented_mask = mask if starting else mask.transpose(-1, -2)
    with torch.no_grad():
        result = layer(x, mask, use_kernels=use_kernels)
        expected = layer.layer_norm(oriented_x)
        if not starting:
            expected = expected.transpose(-2, -3)
    torch.testing.assert_close(result, expected, atol=0, rtol=0)
    torch.testing.assert_close(
        boundary.mask, oriented_mask[:, :, None, None, :], atol=0, rtol=0
    )
    assert boundary.use_kernels is use_kernels
    if use_kernels:
        assert boundary.mask_bias is None
    else:
        torch.testing.assert_close(
            boundary.mask_bias, 1e9 * (boundary.mask - 1), atol=0, rtol=0
        )
