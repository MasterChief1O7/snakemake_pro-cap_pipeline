"""Compare the workflow's output on .test/ with the planted truth.

Run the workflow first:
    snakemake -s workflow/Snakefile --directory .test --cores 4
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

TEST = Path(__file__).resolve().parents[1] / ".test"
RESULTS = TEST / "results"
TOLERANCE = 10  # bp between called and planted peak positions

pytestmark = pytest.mark.skipif(
    not (RESULTS / "groups" / "all.bed").exists(),
    reason="run the workflow on .test/ first",
)

truth = pd.read_csv(TEST / "data" / "truth.tsv", sep="\t", dtype={"rev_pos": "Int64"})
SAMPLE_GROUPS = {"WT-R1": "WT", "WT-R2": "WT", "KO-R1": "KO", "KO-R2": "KO"}
CALLABLE = ["tss", "genebody", "intergenic", "ko_specific", "rep_specific"]


def read_bed(path):
    return pd.read_csv(path, sep="\t", header=None, names=["chrom", "start", "end"])


def match(called, expected):
    """Number of expected pairs with a called pair whose ends are within TOLERANCE."""
    hits = 0
    for t in expected.itertuples():
        c = called[called["chrom"] == t.chrom]
        ok = (np.abs(c["start"] - t.rev_pos) <= TOLERANCE) & (
            np.abs(c["end"] - 1 - t.fwd_pos) <= TOLERANCE
        )
        hits += bool(ok.any())
    return hits


def expected_in(samples, min_samples):
    in_n = truth["samples"].str.split(",").apply(lambda s: len(set(s) & set(samples)))
    return truth[
        truth["role"].isin(CALLABLE) & (in_n >= min(min_samples, len(samples)))
    ]


@pytest.mark.parametrize("sample", list(SAMPLE_GROUPS))
def test_sample_pairs_match_truth(sample):
    called = read_bed(RESULTS / "pairs" / f"{sample}.bed")
    expected = expected_in([sample], 1)
    found = match(called, expected)
    assert found / len(expected) >= 0.97, f"recall {found}/{len(expected)}"
    assert found / len(called) >= 0.97, f"precision {found}/{len(called)}"


@pytest.mark.parametrize(
    "group, members",
    [
        ("WT", ["WT-R1", "WT-R2"]),
        ("KO", ["KO-R1", "KO-R2"]),
        ("all", list(SAMPLE_GROUPS)),
    ],
)
def test_groups_keep_only_reproducible_pairs(group, members):
    called = read_bed(RESULTS / "groups" / f"{group}.bed")
    expected = expected_in(members, 2)
    assert match(called, expected) == len(expected) == len(called)
    # no replicate-specific pair survives merging
    assert match(called, truth[truth["role"] == "rep_specific"]) == 0


def test_weak_and_single_strand_sites_are_not_called():
    for sample in SAMPLE_GROUPS:
        called = read_bed(RESULTS / "pairs" / f"{sample}.bed")
        weak = truth[truth["role"] == "weak"]
        assert match(called, weak) == 0
        single = truth[truth["role"] == "single"]
        for t in single.itertuples():
            c = called[called["chrom"] == t.chrom]
            assert not (np.abs(c["end"] - 1 - t.fwd_pos) <= TOLERANCE).any()


@pytest.mark.parametrize(
    "category, roles", [("tss", ["tss"]), ("genebody", ["genebody"])]
)
def test_annotation_categories(category, roles):
    called = read_bed(RESULTS / "annotation" / f"WT.{category}.bed")
    expected = truth[truth["role"].isin(roles)]
    assert match(called, expected) == len(expected) == len(called)


def test_intergenic_category():
    called = read_bed(RESULTS / "annotation" / "WT.intergenic.bed")
    expected = truth[truth["role"] == "intergenic"]
    assert match(called, expected) == len(expected) == len(called)
