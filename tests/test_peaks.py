import numpy as np
import pandas as pd

from procap.peaks import (
    call_peaks_1d,
    low_height_threshold,
    peaks_for_chrom,
    remove_low_height_peaks,
)


class FakeBigWig:
    """Minimal stand-in for bbi.BBIFile backed by numpy arrays."""

    def __init__(self, tracks):
        self.tracks = tracks
        self.chromsizes = {c: len(a) for c, a in tracks.items()}

    def fetch(self, chrom, start, end):
        return self.tracks[chrom][start:end]


def bump(n, centre, reads=50, sd=3):
    x = np.arange(n)
    return reads * np.exp(-0.5 * ((x - centre) / sd) ** 2)


def test_call_peaks_finds_planted_peak():
    pos, heights, proms = call_peaks_1d(bump(1000, 400), gaussian_sd=10)
    assert len(pos) == 1
    assert abs(pos[0] - 400) <= 1
    assert heights[0] > 0 and proms[0] > 0


def test_negative_reverse_strand_is_handled():
    pos, _, _ = call_peaks_1d(-bump(1000, 600), gaussian_sd=10)
    assert len(pos) == 1 and abs(pos[0] - 600) <= 1


def test_chunking_does_not_change_positions_or_heights():
    signal = sum(bump(50_000, c) for c in (1_000, 9_995, 10_005, 30_000, 49_990))
    bw = FakeBigWig({"chrA": signal})
    one = peaks_for_chrom(bw, "chrA", 50_000, chunk_size=50_000)
    many = peaks_for_chrom(bw, "chrA", 50_000, chunk_size=1_000)
    cols = ["chrom", "pos", "height"]
    pd.testing.assert_frame_equal(one[cols], many[cols])


def test_chromosome_shorter_than_chunk():
    bw = FakeBigWig({"chrS": bump(5_000, 2_500)})
    peaks = peaks_for_chrom(bw, "chrS", 5_000, chunk_size=100_000)
    assert list(peaks["pos"]) == [2500]


def test_low_height_threshold_removes_modal_background():
    rng = np.random.default_rng(0)
    background = np.full(1000, 0.002) * rng.uniform(0.99, 1.01, 1000)
    real = rng.uniform(0.05, 0.5, 50)
    peaks = pd.DataFrame({"height": np.concatenate([background, real])})
    kept = remove_low_height_peaks(peaks, bins=100)
    assert len(kept) == 50
    assert low_height_threshold(peaks["height"]) < real.min()


def test_low_height_threshold_empty():
    assert low_height_threshold(np.array([])) == 0.0
