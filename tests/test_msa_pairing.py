import numpy as np

from boltz.data import const
from boltz.data.feature.featurizer import construct_paired_msa
from boltz.data.types import MSA, MSADeletion, MSAResidue, MSASequence


def _make_msa(res_types, taxonomies):
    """Build an MSA with one residue per sequence."""
    sequences = [
        (i, tax, i, i + 1, 0, 0) for i, tax in enumerate(taxonomies)
    ]
    return MSA(
        sequences=np.array(sequences, dtype=MSASequence),
        deletions=np.array([], dtype=MSADeletion),
        residues=np.array(res_types, dtype=MSAResidue),
    )


class _Data:
    def __init__(self, tokens, msa):
        self.tokens = tokens
        self.msa = msa
        self.structure = None


def test_paired_sequences_are_not_repeated_as_unpaired_rows():
    """A sequence used in a taxonomy-paired row must not be emitted again."""
    # Chain 0 sequences have residue ids 2, 3, 4, 5. Chain 1 has 6, 7, 8.
    # Sequence 1 of both chains share taxonomy 7 and are paired together.
    msa = {
        0: _make_msa([2, 3, 4, 5], [-1, 7, -1, -1]),
        1: _make_msa([6, 7, 8], [-1, 7, -1]),
    }
    tokens = np.array(
        [(0, 0), (1, 0)], dtype=[("asym_id", "i4"), ("res_idx", "i4")]
    )

    msa_data, _, paired = construct_paired_msa(
        _Data(tokens, msa), max_seqs=16, max_pairs=16, max_total=16
    )
    # msa_data is (tokens, sequences); look at it one sequence row at a time.
    rows = [tuple(int(v) for v in col) for col in zip(*msa_data.tolist())]
    gap = const.token_ids["-"]

    assert rows[0] == (2, 6)
    assert rows[1] == (3, 7)
    assert [int(p) for p in paired[:, 1].tolist()] == [1, 1]
    # The paired sequences (3 and 7) must not show up again in unpaired rows.
    assert not any(row[0] == 3 for row in rows[2:])
    assert not any(row[1] == 7 for row in rows[2:])
    assert rows[2:] == [(4, 8), (5, gap)]
