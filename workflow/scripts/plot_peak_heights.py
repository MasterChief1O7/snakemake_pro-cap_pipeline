from procap import plotting
from procap.utils import log_to_file, read_tsv

log_to_file(snakemake.log[0])
plotting.set_style()
w = snakemake.wildcards
fig = plotting.peak_height_hist(
    read_tsv(snakemake.input.peaks),
    bins=snakemake.params.bins,
    title=f"{w.sample} {w.strand}: raw peak heights",
)
plotting.save(fig, snakemake.output.png)
