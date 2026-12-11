"""Coverage heatmaps around pair centres, averaged over the samples' bigWigs."""

import bbi
import numpy as np

from procap import plotting
from procap.utils import log_to_file, read_bed, window_matrix

log = log_to_file(snakemake.log[0])
plotting.set_style()
p = snakemake.params
pairs = read_bed(snakemake.input.bed)


def mean_matrix(paths):
    mats = []
    for path in paths:
        with bbi.open(path) as bw:
            mat, _ = window_matrix(bw, pairs, p.flank, p.bin_size)
        mats.append(mat)
    return np.mean(mats, axis=0)


cov_rev, cov_fwd = mean_matrix(snakemake.input.rev), mean_matrix(snakemake.input.fwd)
log.info("%d pairs plotted", cov_rev.shape[0])
w = snakemake.wildcards
fig = plotting.coverage_pileup(
    cov_rev,
    cov_fwd,
    p.flank,
    p.bin_size,
    vmax=p.vmax,
    title=f"{w.name}: {w.category} pairs",
)
plotting.save(fig, snakemake.output.png)
