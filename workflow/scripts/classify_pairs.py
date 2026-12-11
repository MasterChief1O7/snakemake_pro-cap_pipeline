"""Split pairs into TSS, gene-body and intergenic sets."""

from procap.genes import classify_pairs
from procap.utils import log_to_file, read_bed, read_tsv, write_bed, write_tsv

log = log_to_file(snakemake.log[0])
p = snakemake.params
classes = classify_pairs(
    read_bed(snakemake.input.bed),
    read_tsv(snakemake.input.genes),
    tss_width=p.tss_width,
    genebody_offset=p.genebody_offset,
    intergenic_min_distance=p.intergenic_min_distance,
)
for name, df in classes.items():
    log.info("%s: %d pairs", name, len(df))
    write_tsv(df, snakemake.output[f"{name}_tsv"])
    write_bed(df, snakemake.output[f"{name}_bed"])
