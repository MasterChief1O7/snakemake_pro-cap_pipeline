import pandas as pd

from procap.merge import reproducible_pairs


def bed(*rows):
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


SAMPLES = {
    "r1": bed(("chr1", 100, 300), ("chr1", 1000, 1200), ("chr2", 50, 150)),
    "r2": bed(("chr1", 104, 302), ("chr2", 5000, 5100)),
    "r3": bed(("chr1", 98, 296), ("chr1", 1002, 1203)),
}


def test_keeps_pairs_seen_in_enough_samples():
    out = reproducible_pairs(SAMPLES, min_samples=2)
    assert list(zip(out["chrom"], out["n_samples"])) == [("chr1", 3), ("chr1", 2)]
    first = out.iloc[0]
    assert (first["start"], first["end"]) == (100, 300)  # median of the three


def test_min_samples_one_is_union():
    assert len(reproducible_pairs(SAMPLES, min_samples=1)) == 4


def test_min_samples_capped_at_group_size():
    out = reproducible_pairs({"only": SAMPLES["r1"]}, min_samples=2)
    assert len(out) == 3


def test_empty_input():
    assert reproducible_pairs({"a": bed(), "b": bed()}, 2).empty
