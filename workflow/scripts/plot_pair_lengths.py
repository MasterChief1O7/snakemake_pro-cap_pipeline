from procap import plotting
from procap.utils import log_to_file, read_bed

log_to_file(snakemake.log[0])
plotting.set_style()
fig = plotting.pair_length_hist(
    read_bed(snakemake.input.bed), title=f"{snakemake.wildcards.name}: pair lengths"
)
plotting.save(fig, snakemake.output.png)
