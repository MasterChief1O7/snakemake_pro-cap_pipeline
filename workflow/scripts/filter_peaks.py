"""Remove background (low-height) peaks."""

from procap.peaks import low_height_threshold, remove_low_height_peaks
from procap.utils import log_to_file, read_tsv, write_tsv

log = log_to_file(snakemake.log[0])
peaks = read_tsv(snakemake.input.peaks)
kept = remove_low_height_peaks(peaks, bins=snakemake.params.bins)
log.info(
    "height threshold %.4g: kept %d of %d peaks",
    low_height_threshold(peaks["height"], snakemake.params.bins),
    len(kept),
    len(peaks),
)
write_tsv(kept, snakemake.output.peaks)
