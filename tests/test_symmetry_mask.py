import numpy as np
import torch

from boltz.data.feature.symmetry import (
    get_chain_symmetries as get_chain_symmetries_v1,
    minimum_lddt_symmetry_coords as minimum_lddt_symmetry_coords_v1,
)
from boltz.data.mol import (
    get_chain_symmetries as get_chain_symmetries_v2,
    minimum_lddt_symmetry_coords as minimum_lddt_symmetry_coords_v2,
)
from boltz.data.types import (
    Atom,
    AtomV2,
    Bond,
    BondV2,
    Chain,
    Connection,
    Coords,
    Ensemble,
    Interface,
    Residue,
    Structure,
    StructureV2,
    TokenBond,
    TokenBondV2,
    Tokenized,
    TokenV2,
)


def _make_two_chain_fixture(mask_second_chain: bool, v2: bool):
    # Two 2-atom chains of the same entity_id (0), plus a 1-atom partner chain (entity_id 1)
    # placed near chain 0 (distance 2 A) and far from chain 1 (distance 50 A).
    chain0_coords = np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]], dtype=np.float32)
    chain1_coords = np.array([[50.0, 0.0, 0.0], [51.5, 0.0, 0.0]], dtype=np.float32)
    partner_coords = np.array([[0.0, 2.0, 0.0]], dtype=np.float32)
    coords_all = np.concatenate([chain0_coords, chain1_coords, partner_coords], axis=0)

    chains = np.zeros(3, dtype=Chain)
    chains[0] = ("A", 0, 0, 0, 0, 0, 2, 0, 1, 0)
    chains[1] = ("B", 0, 0, 1, 1, 2, 2, 1, 1, 0)
    chains[2] = ("C", 0, 1, 0, 2, 4, 1, 2, 1, 0)

    residues = np.zeros(3, dtype=Residue)
    residues[0] = ("ALA", 0, 0, 0, 2, 0, 0, True, True)
    residues[1] = ("ALA", 0, 0, 2, 2, 2, 2, True, True)
    residues[2] = ("GLY", 1, 0, 4, 1, 4, 4, True, True)

    mask = np.array([True, not mask_second_chain, True], dtype=bool)

    # Cropped tokens contain only chain 0 (asym_id=0) and partner chain 2 (asym_id=2).
    tokens = np.zeros(2, dtype=TokenV2)
    tokens[0]["token_idx"] = 0
    tokens[0]["atom_idx"] = 0
    tokens[0]["atom_num"] = 2
    tokens[0]["asym_id"] = 0
    tokens[0]["entity_id"] = 0
    tokens[0]["resolved_mask"] = True

    tokens[1]["token_idx"] = 1
    tokens[1]["atom_idx"] = 4
    tokens[1]["atom_num"] = 1
    tokens[1]["asym_id"] = 2
    tokens[1]["entity_id"] = 1
    tokens[1]["resolved_mask"] = True

    if v2:
        atoms = np.zeros(5, dtype=AtomV2)
        atoms["coords"] = coords_all
        atoms["is_present"] = True
        coords_table = np.zeros(5, dtype=Coords)
        coords_table["coords"] = coords_all
        ensemble = np.zeros(1, dtype=Ensemble)
        ensemble[0] = (0, 5)
        structure = StructureV2(
            atoms=atoms,
            bonds=np.zeros(0, dtype=BondV2),
            residues=residues,
            chains=chains,
            interfaces=np.zeros(0, dtype=Interface),
            mask=mask,
            coords=coords_table,
            ensemble=ensemble,
        )
        token_bonds = np.zeros(0, dtype=TokenBondV2)
    else:
        atoms = np.zeros(5, dtype=Atom)
        atoms["coords"] = coords_all
        atoms["is_present"] = True
        structure = Structure(
            atoms=atoms,
            bonds=np.zeros(0, dtype=Bond),
            residues=residues,
            chains=chains,
            connections=np.zeros(0, dtype=Connection),
            interfaces=np.zeros(0, dtype=Interface),
            mask=mask,
        )
        token_bonds = np.zeros(0, dtype=TokenBond)

    return Tokenized(tokens=tokens, bonds=token_bonds, structure=structure, msa={})


def test_masked_chain_excluded_from_v1_symmetry_swaps():
    cropped = _make_two_chain_fixture(mask_second_chain=True, v2=False)
    feats = get_chain_symmetries_v1(cropped)
    target_chains = {swap[-1] for combo in feats["chain_symmetries"] for swap in combo}
    assert 1 not in target_chains
    assert target_chains == {0, 2}

    # Even if a bogus prediction sits near the masked copy at x=50, lDDT symmetry
    # matching must not swap chain 0's ground truth to the masked chain 1 copy.
    pred_near_masked = torch.tensor(
        [[[50.0, 0.0, 0.0], [51.5, 0.0, 0.0], [0.0, 2.0, 0.0]]], dtype=torch.float32
    )
    batched = {
        "all_coords": feats["all_coords"].unsqueeze(0),
        "all_resolved_mask": feats["all_resolved_mask"].unsqueeze(0),
        "crop_to_all_atom_map": feats["crop_to_all_atom_map"].unsqueeze(0),
        "chain_symmetries": [feats["chain_symmetries"]],
        "amino_acids_symmetries": [[]],
        "ligand_symmetries": [[]],
        "atom_to_token": torch.tensor(
            [[[1.0, 0.0], [1.0, 0.0], [0.0, 1.0]]], dtype=torch.float32
        ),
        "mol_type": torch.tensor([[0, 0]], dtype=torch.long),
    }
    true_coords, rmsd, _ = minimum_lddt_symmetry_coords_v1(
        pred_near_masked, batched, 0
    )
    inter_chain_dist = torch.linalg.norm(true_coords[0, 0] - true_coords[0, 2])
    assert torch.isclose(inter_chain_dist, torch.tensor(2.0), atol=1e-4)
    assert rmsd > 15.0


def test_masked_chain_excluded_from_v2_symmetry_swaps_and_groups():
    cropped = _make_two_chain_fixture(mask_second_chain=True, v2=True)
    feats = get_chain_symmetries_v2(cropped)
    target_chains = {swap[-1] for combo in feats["chain_swaps"] for swap in combo}
    assert 1 not in target_chains
    assert target_chains == {0, 2}

    grouped_chains = {entry[0] for group in feats["chain_symmetries"] for entry in group}
    assert 1 not in grouped_chains
    assert grouped_chains == {0, 2}

    pred_near_masked = torch.tensor(
        [[[50.0, 0.0, 0.0], [51.5, 0.0, 0.0], [0.0, 2.0, 0.0]]], dtype=torch.float32
    )
    batched = {
        "all_coords": feats["all_coords"].unsqueeze(0),
        "all_resolved_mask": feats["all_resolved_mask"].unsqueeze(0),
        "crop_to_all_atom_map": feats["crop_to_all_atom_map"].unsqueeze(0),
        "chain_swaps": [feats["chain_swaps"]],
        "amino_acids_symmetries": [[]],
        "ligand_symmetries": [[]],
    }
    true_coords, _ = minimum_lddt_symmetry_coords_v2(pred_near_masked, batched, 0)
    assert torch.allclose(
        true_coords[0, :2], torch.tensor([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]])
    )


def test_unmasked_uncropped_symmetry_mate_remains_swappable():
    for v2, get_fn, key in (
        (False, get_chain_symmetries_v1, "chain_symmetries"),
        (True, get_chain_symmetries_v2, "chain_swaps"),
    ):
        cropped = _make_two_chain_fixture(mask_second_chain=False, v2=v2)
        feats = get_fn(cropped)
        target_chains = {swap[-1] for combo in feats[key] for swap in combo}
        assert target_chains == {0, 1, 2}
