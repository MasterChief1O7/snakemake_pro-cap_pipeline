from procap import plotting
from procap.utils import log_to_file, read_tsv

log_to_file(snakemake.log[0])
plotting.set_style()
fig = plotting.pair_coverage_qc(
    read_tsv(snakemake.input.best),
    snakemake.params.min_coverage,
    title=f"{snakemake.wildcards.sample}: coverage around best pairs",
)
plotting.save(fig, snakemake.output.png)
