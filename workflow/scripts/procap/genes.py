"""Gene annotation: TSS regions, gene bodies and classification of TSS pairs."""

import numpy as np
import pandas as pd
import bioframe as bf

GENE_COLUMNS = ["chrom", "start", "end", "strand", "gene_id", "gene_name", "biotype"]


def genes_from_ensembl(release, species):
    """Gene coordinates from an Ensembl release via pyensembl.

    The annotation must be available locally; download it once with
    ``pyensembl install --release <release> --species <species>``.
    Chromosome names are prefixed with ``chr`` (UCSC style).
    """
    import pyensembl

    genome = pyensembl.EnsemblRelease(release, species=species)
    genes = pd.DataFrame(
        [
            (
                f"chr{g.contig}",
                g.start,
                g.end,
                g.strand,
                g.gene_id,
                g.gene_name,
                g.biotype,
            )
            for g in genome.genes()
        ],
        columns=GENE_COLUMNS,
    )
    genes["chrom"] = genes["chrom"].replace("chrMT", "chrM")
    return (
        genes.drop_duplicates()
        .sort_values(["chrom", "start", "end"])
        .reset_index(drop=True)
    )


def tss_regions(genes, width=1500):
    """Windows of ``width`` bp centred on each gene's TSS (strand-aware)."""
    genes = genes[genes["strand"].isin(["+", "-"])]
    tss = np.where(genes["strand"] == "+", genes["start"], genes["end"])
    out = genes.copy()
    out["start"] = np.maximum(tss - width // 2, 0)
    out["end"] = tss + width // 2
    return out.drop_duplicates(["chrom", "start", "end"]).reset_index(drop=True)


def gene_bodies(genes, offset=1000):
    """Gene bodies with the first ``offset`` bp after the TSS removed.

    Genes shorter than ``offset`` are dropped.
    """
    genes = genes[genes["strand"].isin(["+", "-"])]
    genes = genes[(genes["end"] - genes["start"]) > offset].copy()
    plus = genes["strand"] == "+"
    genes.loc[plus, "start"] += offset
    genes.loc[~plus, "end"] -= offset
    return genes.drop_duplicates(["chrom", "start", "end"]).reset_index(drop=True)


def _overlapping(pairs, regions):
    """Pairs overlapping at least one region, with the overlapping gene names."""
    olap = bf.overlap(
        pairs[["chrom", "start", "end"]],
        regions[["chrom", "start", "end", "gene_id", "gene_name"]],
        how="inner",
        suffixes=("", "_g"),
    )
    if olap.empty:
        return pd.DataFrame(columns=["chrom", "start", "end", "gene_ids", "gene_names"])
    join = lambda s: ",".join(sorted(set(s.astype(str))))
    return (
        olap.groupby(["chrom", "start", "end"], as_index=False)
        .agg(gene_ids=("gene_id_g", join), gene_names=("gene_name_g", join))
        .sort_values(["chrom", "start"])
        .reset_index(drop=True)
    )


def classify_pairs(
    pairs, genes, tss_width=1500, genebody_offset=1000, intergenic_min_distance=1000
):
    """Split pairs into TSS-overlapping, gene-body and intergenic sets.

    - ``tss``: overlaps a TSS window of width ``tss_width``.
    - ``genebody``: overlaps a gene body (gene minus the first
      ``genebody_offset`` bp).
    - ``intergenic``: more than ``intergenic_min_distance`` bp from any gene.

    ``tss`` and ``genebody`` can share pairs (e.g. a TSS inside another gene).

    Returns
    -------
    dict[str, pandas.DataFrame]
    """
    pairs = pairs[["chrom", "start", "end"]]
    nearest = bf.closest(
        pairs,
        genes[["chrom", "start", "end", "gene_id", "gene_name"]],
        suffixes=("", "_g"),
    )
    dist = nearest["distance"].astype(float)
    intergenic = nearest[dist.isna() | (dist > intergenic_min_distance)]
    intergenic = intergenic.rename(
        columns={"gene_id_g": "nearest_gene_id", "gene_name_g": "nearest_gene_name"}
    )[["chrom", "start", "end", "nearest_gene_id", "nearest_gene_name", "distance"]]

    return {
        "tss": _overlapping(pairs, tss_regions(genes, tss_width)),
        "genebody": _overlapping(pairs, gene_bodies(genes, genebody_offset)),
        "intergenic": intergenic.sort_values(["chrom", "start"]).reset_index(drop=True),
    }
