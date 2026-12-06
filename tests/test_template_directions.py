import types
import unittest

import torch

from boltz.model.modules.trunkv2 import TemplateModule, TemplateV2Module


class TestTemplateDirections(unittest.TestCase):
    def test_unit_vectors_use_xyz_norm(self):
        ca = torch.tensor([[[[0., 0, 0], [3., 4, 0]]]], requires_grad=True)
        feats = {
            "asym_id": torch.tensor([[0, 0]]),
            "visibility_ids": torch.zeros((1, 1, 2), dtype=torch.long),
            "template_restype": torch.zeros((1, 1, 2, 1)),
            "template_frame_rot": torch.eye(3).view(1, 1, 1, 3, 3).expand(1, 1, 2, 3, 3),
            "template_frame_t": ca.detach().clone(),
            "template_ca": ca,
            "template_cb": ca.detach().clone(),
            "template_mask_frame": torch.ones((1, 1, 2)),
            "template_mask_cb": torch.ones((1, 1, 2)),
            "template_mask": torch.ones((1, 1, 2), dtype=torch.bool),
        }
        identity = lambda x: x
        model = types.SimpleNamespace(
            min_dist=1., max_dist=10., num_bins=2,
            a_proj=identity, z_norm=identity, z_proj=identity,
            pairformer=lambda x, mask, use_kernels: torch.zeros_like(x),
            v_norm=identity, u_proj=identity, relu=identity,
        )
        for cls in (TemplateModule, TemplateV2Module):
            with self.subTest(module=cls.__name__):
                out = cls.forward(model, torch.zeros((1, 2, 2, 9)), feats, torch.ones((1, 2, 2)))
                direction = out[0, 1, 0, 3:6]
                torch.testing.assert_close(direction, torch.tensor([.6, .8, 0.]))
                (grad,) = torch.autograd.grad(direction.sum(), ca, retain_graph=True)
                self.assertTrue(torch.isfinite(grad).all())
                torch.testing.assert_close(grad[0, 0, 1], torch.tensor([.032, -.024, .2]), atol=1e-6, rtol=1e-6)
