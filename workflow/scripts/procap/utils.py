"""Small I/O helpers shared by the workflow scripts."""

import logging
import sys

import numpy as np
import pandas as pd

BED_COLUMNS = ["chrom", "start", "end"]


def log_to_file(path):
    """Send stderr and the ``logging`` output of a script to its Snakemake log file."""
    handle = open(path, "w")
    sys.stderr = handle
    logging.basicConfig(
        stream=handle,
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
        force=True,
    )
    return logging.getLogger("procap")


def read_bed(path):
    """Read a headerless 3-column BED file."""
    return pd.read_csv(
        path,
        sep="\t",
        header=None,
        names=BED_COLUMNS,
        usecols=[0, 1, 2],
        dtype={"chrom": str, "start": np.int64, "end": np.int64},
    )


def write_bed(df, path):
    """Write the first three BED columns without a header."""
    df[BED_COLUMNS].to_csv(path, sep="\t", header=False, index=False)


def read_tsv(path):
    return pd.read_csv(path, sep="\t", dtype={"chrom": str})


def write_tsv(df, path):
    df.to_csv(path, sep="\t", index=False)


def window_matrix(bw, pairs, flank, bin_size):
    """Mean |signal| in bins across ``centre ± flank`` for every pair.

    Pairs whose window runs off the chromosome are dropped. Pairs are sorted
    by length. Returns ``(matrix, kept_pairs)``.
    """
    pairs = pairs.assign(length=pairs["end"] - pairs["start"])
    centre = (pairs["start"] + pairs["end"]) // 2
    pairs = pairs.assign(w_start=centre - flank, w_end=centre + flank)
    sizes = pairs["chrom"].map(bw.chromsizes)
    pairs = pairs[(pairs["w_start"] >= 0) & (pairs["w_end"] <= sizes)]
    pairs = pairs.sort_values("length", kind="stable")
    nbins = (2 * flank) // bin_size
    if pairs.empty:
        return np.empty((0, nbins)), pairs
    mat = bw.stackup(
        list(pairs["chrom"]),
        pairs["w_start"].to_numpy(),
        pairs["w_end"].to_numpy(),
        bins=nbins,
        summary="mean",
    )
    return np.abs(np.nan_to_num(mat)), pairs
