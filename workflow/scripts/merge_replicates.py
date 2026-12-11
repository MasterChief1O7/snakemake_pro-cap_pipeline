"""Merge the pairs of a group's samples into reproducible pairs."""

from pathlib import Path

from procap.merge import reproducible_pairs
from procap.utils import log_to_file, read_bed, write_bed, write_tsv

log = log_to_file(snakemake.log[0])
by_sample = {
    Path(f).name.removesuffix(".bed"): read_bed(f) for f in snakemake.input.beds
}
merged = reproducible_pairs(
    by_sample,
    min_samples=snakemake.params.min_samples,
    max_gap=snakemake.params.max_gap,
)
log.info(
    "%s: %d reproducible pairs from %s",
    snakemake.wildcards.group,
    len(merged),
    {k: len(v) for k, v in by_sample.items()},
)
write_bed(merged, snakemake.output.bed)
write_tsv(merged, snakemake.output.tsv)
