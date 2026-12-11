"""Pairing of reverse- and forward-strand peaks into divergent TSS pairs.

A divergent (bidirectional) initiation event has a reverse-strand peak
upstream (left) of a forward-strand peak. Pairs are reported in BED
convention: ``start`` = reverse peak position, ``end`` = forward peak
position + 1.
"""

import numpy as np
import pandas as pd
import bioframe as bf

PAIR_COLUMNS = [
    "chrom",
    "start",
    "end",
    "rev_pos",
    "fwd_pos",
    "rev_height",
    "fwd_height",
    "rev_prominence",
    "fwd_prominence",
    "length",
]


def candidate_pairs(fwd, rev, max_distance=300):
    """All (rev, fwd) peak combinations with ``0 <= fwd_pos - rev_pos <= max_distance``.

    Parameters
    ----------
    fwd, rev : pandas.DataFrame
        Peaks with columns ``chrom, pos, height, prominence``.
    """
    cand_cols = [
        "chrom",
        "rev_pos",
        "fwd_pos",
        "rev_height",
        "fwd_height",
        "rev_prominence",
        "fwd_prominence",
    ]
    if fwd.empty or rev.empty:
        return pd.DataFrame(columns=cand_cols)
    rev_iv = rev.assign(start=rev["pos"], end=rev["pos"] + max_distance + 1)
    fwd_iv = fwd.assign(start=fwd["pos"], end=fwd["pos"] + 1)
    olap = bf.overlap(rev_iv, fwd_iv, how="inner", suffixes=("_rev", "_fwd"))
    out = pd.DataFrame(
        {
            "chrom": olap["chrom_rev"],
            "rev_pos": olap["pos_rev"],
            "fwd_pos": olap["pos_fwd"],
            "rev_height": olap["height_rev"],
            "fwd_height": olap["height_fwd"],
            "rev_prominence": olap["prominence_rev"],
            "fwd_prominence": olap["prominence_fwd"],
        }
    )
    return out.astype({"rev_pos": int, "fwd_pos": int}).reset_index(drop=True)


def reciprocal_best_pairs(candidates):
    """Keep pairs where each peak is the other's highest-scoring partner.

    For every forward peak the highest reverse partner is chosen, and for
    every reverse peak the highest forward partner; a pair is kept only if it
    is chosen from both sides.
    """
    if candidates.empty:
        return pd.DataFrame(columns=PAIR_COLUMNS)
    best_rev_for_fwd = candidates.groupby(["chrom", "fwd_pos"])["rev_height"].idxmax()
    best_fwd_for_rev = candidates.groupby(["chrom", "rev_pos"])["fwd_height"].idxmax()
    keep = np.intersect1d(best_rev_for_fwd.values, best_fwd_for_rev.values)
    best = candidates.loc[keep].copy()
    best["start"] = best["rev_pos"]
    best["end"] = best["fwd_pos"] + 1
    best["length"] = best["fwd_pos"] - best["rev_pos"]
    return best[PAIR_COLUMNS].sort_values(["chrom", "start"]).reset_index(drop=True)


def _window_sum(bw, chroms, centers, half_width):
    """Sum of |signal| in ``[center - half_width, center + half_width)``, clipped to the chromosome."""
    if len(centers) == 0:
        return np.array([])
    sizes = pd.Series(chroms).map(bw.chromsizes).to_numpy()
    starts = np.clip(np.asarray(centers) - half_width, 0, sizes)
    ends = np.clip(np.asarray(centers) + half_width, 0, sizes)
    sums = bw.stackup(list(chroms), starts, ends, bins=1, summary="sum").ravel()
    return np.abs(np.nan_to_num(sums))


def add_pair_coverage(pairs, bw_fwd, bw_rev, half_width=50):
    """Add ``rev_cov`` and ``fwd_cov``: summed signal around each peak of a pair."""
    pairs = pairs.copy()
    pairs["rev_cov"] = _window_sum(bw_rev, pairs["chrom"], pairs["rev_pos"], half_width)
    pairs["fwd_cov"] = _window_sum(bw_fwd, pairs["chrom"], pairs["fwd_pos"], half_width)
    return pairs


def coverage_pass(pairs, min_coverage):
    """Boolean mask: both strands have at least ``min_coverage`` signal."""
    return (pairs["rev_cov"] >= min_coverage) & (pairs["fwd_cov"] >= min_coverage)
