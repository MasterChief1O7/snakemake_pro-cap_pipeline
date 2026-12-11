"""Combining TSS pairs from several samples into reproducible group-level pairs."""

import numpy as np
import pandas as pd
import bioframe as bf

BED_COLUMNS = ["chrom", "start", "end"]


def reproducible_pairs(pairs_by_sample, min_samples=2, max_gap=0):
    """Pairs supported by at least ``min_samples`` samples.

    Pairs from all samples are clustered (overlapping, or within ``max_gap``
    bp). A cluster is kept if pairs from at least ``min_samples`` different
    samples fall into it; it is reported with the median start and end of its
    pairs. ``min_samples`` is capped at the number of samples, and
    ``min_samples=1`` gives the union of all samples.

    Parameters
    ----------
    pairs_by_sample : dict[str, pandas.DataFrame]
        Sample name -> pairs with columns ``chrom, start, end``.
    min_samples : int
    max_gap : int

    Returns
    -------
    pandas.DataFrame with columns ``chrom, start, end, n_samples``.
    """
    frames = [
        df[BED_COLUMNS].assign(sample=name) for name, df in pairs_by_sample.items()
    ]
    frames = [f for f in frames if not f.empty]
    if not frames:
        return pd.DataFrame(columns=BED_COLUMNS + ["n_samples"])

    allpairs = pd.concat(frames, ignore_index=True)
    clustered = bf.cluster(allpairs, min_dist=max_gap)
    merged = clustered.groupby("cluster").agg(
        chrom=("chrom", "first"),
        start=("start", "median"),
        end=("end", "median"),
        n_samples=("sample", "nunique"),
    )
    needed = min(min_samples, len(pairs_by_sample))
    merged = merged[merged["n_samples"] >= needed].copy()
    merged["start"] = np.floor(merged["start"]).astype(int)
    merged["end"] = np.ceil(merged["end"]).astype(int)
    return merged.sort_values(["chrom", "start"]).reset_index(drop=True)
