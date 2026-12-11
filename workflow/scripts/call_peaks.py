"""Call raw peaks on one strand of one sample."""

import bbi

from procap.peaks import peaks_for_all_chroms
from procap.utils import log_to_file, write_tsv

log = log_to_file(snakemake.log[0])
p = snakemake.params
with bbi.open(snakemake.input.bigwig) as bw:
    peaks = peaks_for_all_chroms(
        bw,
        exclude_chroms=p.exclude_chroms,
        chunk_size=p.chunk_size,
        gaussian_sd=p.gaussian_sd,
        min_height=p.min_height,
        min_prominence=p.min_prominence,
    )
log.info("%s: %d raw peaks", snakemake.input.bigwig, len(peaks))
write_tsv(peaks, snakemake.output.peaks)
