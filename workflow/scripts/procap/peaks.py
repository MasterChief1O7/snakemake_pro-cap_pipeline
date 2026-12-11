"""Single-strand peak calling on Pro-cap 5' coverage tracks."""

import re

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks

PEAK_COLUMNS = ["chrom", "pos", "height", "prominence"]


def call_peaks_1d(signal, gaussian_sd=10, min_height=0.0, min_prominence=0.0):
    """Find local maxima in a 1D coverage array.

    The signal is made non-negative (reverse-strand tracks are usually stored
    as negative values), smoothed with a Gaussian kernel and passed to
    ``scipy.signal.find_peaks``.

    Parameters
    ----------
    signal : array-like
        Per-base coverage. NaNs are treated as 0.
    gaussian_sd : float
        Standard deviation (in bp) of the Gaussian smoothing kernel.
    min_height, min_prominence : float
        Minimum height and prominence of the smoothed peaks.

    Returns
    -------
    positions, heights, prominences : np.ndarray
        Peak indices into ``signal`` and their smoothed height and prominence.
    """
    smoothed = gaussian_filter1d(
        np.abs(np.nan_to_num(np.asarray(signal, dtype=float))), gaussian_sd
    )
    pos, props = find_peaks(smoothed, height=min_height, prominence=min_prominence)
    return pos, props["peak_heights"], props["prominences"]


def peaks_for_chrom(
    bw,
    chrom,
    chrom_size,
    chunk_size=100_000,
    gaussian_sd=10,
    min_height=0.0,
    min_prominence=0.0,
):
    """Call peaks on one chromosome of an open bigWig, in chunks.

    Each chunk is read with a padding of 4 SD on both sides so that smoothing
    and peak detection are not distorted at chunk borders; only peaks whose
    position falls inside the unpadded chunk are kept.

    Parameters
    ----------
    bw : bbi.BBIFile
        Open bigWig file (``bbi.open(path)``).
    chrom : str
    chrom_size : int
    chunk_size : int
        Number of bases read at a time. Does not change peak positions or
        heights; prominences are measured within the (padded) chunk.

    Returns
    -------
    pandas.DataFrame with columns ``chrom, pos, height, prominence``.
    """
    pad = int(4 * gaussian_sd)
    starts = np.arange(0, chrom_size, chunk_size)
    parts = []
    for start in starts:
        end = min(start + chunk_size, chrom_size)
        lo, hi = max(0, start - pad), min(chrom_size, end + pad)
        signal = bw.fetch(chrom, int(lo), int(hi))
        pos, heights, proms = call_peaks_1d(
            signal, gaussian_sd, min_height, min_prominence
        )
        pos = pos + lo
        inside = (pos >= start) & (pos < end)
        parts.append(
            pd.DataFrame(
                {
                    "chrom": chrom,
                    "pos": pos[inside],
                    "height": heights[inside],
                    "prominence": proms[inside],
                }
            )
        )
    if not parts:
        return pd.DataFrame(columns=PEAK_COLUMNS)
    return pd.concat(parts, ignore_index=True)


def peaks_for_all_chroms(bw, exclude_chroms=r"_|^chrM$", **kwargs):
    """Call peaks on every chromosome of a bigWig.

    Parameters
    ----------
    bw : bbi.BBIFile
    exclude_chroms : str
        Regular expression; chromosomes matching it are skipped
        (default: unplaced/random contigs and chrM).
    **kwargs
        Passed to :func:`peaks_for_chrom`.
    """
    pattern = re.compile(exclude_chroms) if exclude_chroms else None
    parts = [
        peaks_for_chrom(bw, chrom, size, **kwargs)
        for chrom, size in bw.chromsizes.items()
        if not (pattern and pattern.search(chrom))
    ]
    if not parts:
        return pd.DataFrame(columns=PEAK_COLUMNS)
    return pd.concat(parts, ignore_index=True)


def low_height_threshold(heights, bins=100):
    """Height cut-off separating background peaks from real ones.

    In Pro-cap data most raw peaks come from isolated single reads and all
    have nearly the same (low) height, so they form the mode of the log10
    height histogram. The cut-off is the upper edge of that modal bin.

    Returns
    -------
    float
        Threshold on the linear height scale (0 if there are no peaks).
    """
    heights = np.asarray(heights, dtype=float)
    heights = heights[heights > 0]
    if heights.size == 0:
        return 0.0
    counts, edges = np.histogram(np.log10(heights), bins=bins)
    # take the last bin if several bins share the maximum count
    mode_bin = np.flatnonzero(counts == counts.max())[-1]
    return float(10 ** edges[mode_bin + 1])


def remove_low_height_peaks(peaks, bins=100):
    """Drop peaks at or below :func:`low_height_threshold`."""
    threshold = low_height_threshold(peaks["height"], bins=bins)
    return peaks[peaks["height"] > threshold].reset_index(drop=True)
