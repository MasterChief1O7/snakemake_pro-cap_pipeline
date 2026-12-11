from procap import plotting
from procap.utils import log_to_file, read_bed

log_to_file(snakemake.log[0])
plotting.set_style()
fig = plotting.adjacent_distance_plot(
    read_bed(snakemake.input.bed),
    title=f"{snakemake.wildcards.name}: spacing of neighbouring pairs",
)
plotting.save(fig, snakemake.output.png)
