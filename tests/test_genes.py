import pandas as pd

from procap.genes import classify_pairs, gene_bodies, tss_regions

GENES = pd.DataFrame(
    [
        ("chr1", 10_000, 20_000, "+", "G1", "plus"),
        ("chr1", 50_000, 60_000, "-", "G2", "minus"),
        ("chr1", 70_000, 70_500, "+", "G3", "short"),
    ],
    columns=["chrom", "start", "end", "strand", "gene_id", "gene_name"],
)


def test_tss_is_strand_aware():
    tss = tss_regions(GENES, width=1000).set_index("gene_id")
    assert (tss.loc["G1", "start"], tss.loc["G1", "end"]) == (9_500, 10_500)
    assert (tss.loc["G2", "start"], tss.loc["G2", "end"]) == (59_500, 60_500)


def test_gene_body_trims_from_tss_side_and_drops_short_genes():
    body = gene_bodies(GENES, offset=1000).set_index("gene_id")
    assert (body.loc["G1", "start"], body.loc["G1", "end"]) == (11_000, 20_000)
    assert (body.loc["G2", "start"], body.loc["G2", "end"]) == (50_000, 59_000)
    assert "G3" not in body.index


def test_classify_pairs():
    pairs = pd.DataFrame(
        [
            ("chr1", 9_900, 10_100),  # at G1 TSS
            ("chr1", 15_000, 15_200),  # G1 body
            ("chr1", 59_800, 60_000),  # at G2 TSS (minus strand: TSS = end)
            ("chr1", 35_000, 35_200),  # intergenic
            ("chr2", 100, 300),  # no genes on chromosome -> intergenic
        ],
        columns=["chrom", "start", "end"],
    )
    c = classify_pairs(
        pairs, GENES, tss_width=1000, genebody_offset=1000, intergenic_min_distance=1000
    )
    assert list(c["tss"]["start"]) == [9_900, 59_800]
    assert list(c["tss"]["gene_names"]) == ["plus", "minus"]
    assert list(c["genebody"]["start"]) == [15_000]
    assert sorted(c["intergenic"]["start"]) == [100, 35_000]
