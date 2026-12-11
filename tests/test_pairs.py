import numpy as np
import pandas as pd

from procap.pairs import (
    add_pair_coverage,
    candidate_pairs,
    coverage_pass,
    reciprocal_best_pairs,
)


def peaks(chrom, pos, height):
    return pd.DataFrame(
        {"chrom": chrom, "pos": pos, "height": height, "prominence": height}
    )


def test_candidates_require_rev_upstream_within_max_distance():
    rev = peaks("chr1", [1000, 5000], [1.0, 1.0])
    fwd = peaks("chr1", [1150, 990, 1301, 5300], [1.0, 1.0, 1.0, 1.0])
    c = candidate_pairs(fwd, rev, max_distance=300)
    got = set(zip(c["rev_pos"], c["fwd_pos"]))
    # 990 is upstream of the rev peak, 1301 is 301 bp away; 5000->5300 is exactly 300
    assert got == {(1000, 1150), (5000, 5300)}


def test_candidates_do_not_cross_chromosomes():
    c = candidate_pairs(peaks("chr2", [100], [1.0]), peaks("chr1", [50], [1.0]), 300)
    assert c.empty


def test_reciprocal_best_pairs():
    # rev A (strong) and rev B (weak) both reach fwd X; B also reaches fwd Y
    rev = peaks("chr1", [1000, 1100], [5.0, 1.0])
    fwd = peaks("chr1", [1200, 1350], [4.0, 2.0])
    best = reciprocal_best_pairs(candidate_pairs(fwd, rev, 300))
    # X's best rev is A, A's best fwd is X -> (A, X) kept
    # Y's best rev is A (A reaches 1350, height 5), but A's best fwd is X -> Y unpaired;
    # B's best fwd is X but X's best rev is A -> B unpaired
    assert list(zip(best["rev_pos"], best["fwd_pos"])) == [(1000, 1200)]
    assert best.loc[0, "start"] == 1000 and best.loc[0, "end"] == 1201
    assert best.loc[0, "length"] == 200


def test_reciprocal_best_pairs_empty():
    best = reciprocal_best_pairs(
        candidate_pairs(peaks("chr1", [], []), peaks("chr1", [], []), 300)
    )
    assert best.empty


class FakeBW:
    def __init__(self, arr):
        self.arr = arr
        self.chromsizes = {"chr1": len(arr)}

    def stackup(self, chroms, starts, ends, bins, summary):
        return np.array([[self.arr[s:e].sum()] for s, e in zip(starts, ends)])


def test_coverage_is_summed_per_strand_and_clipped():
    fwd = np.zeros(1000)
    fwd[210] = 0.3
    fwd[220] = 0.3
    rev = np.zeros(1000)
    rev[10] = -0.2
    pairs = pd.DataFrame({"chrom": ["chr1"], "rev_pos": [10], "fwd_pos": [200]})
    out = add_pair_coverage(pairs, FakeBW(fwd), FakeBW(rev), half_width=50)
    assert np.isclose(out.loc[0, "fwd_cov"], 0.6)
    assert np.isclose(out.loc[0, "rev_cov"], 0.2)  # abs() and window clipped at 0
    assert not coverage_pass(out, 0.5).iloc[0]
    assert coverage_pass(out, 0.2).iloc[0]
