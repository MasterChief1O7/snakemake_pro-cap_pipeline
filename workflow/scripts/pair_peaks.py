"""Pair rev and fwd peaks, keep reciprocal best pairs, add coverage and filter."""

import bbi

from procap.pairs import (
    add_pair_coverage,
    candidate_pairs,
    coverage_pass,
    reciprocal_best_pairs,
)
from procap.utils import log_to_file, read_tsv, write_bed, write_tsv

log = log_to_file(snakemake.log[0])
p = snakemake.params
cands = candidate_pairs(
    read_tsv(snakemake.input.fwd), read_tsv(snakemake.input.rev), p.max_distance
)
best = reciprocal_best_pairs(cands)
with bbi.open(snakemake.input.fwd_bw) as bw_fwd, bbi.open(
    snakemake.input.rev_bw
) as bw_rev:
    best = add_pair_coverage(best, bw_fwd, bw_rev, half_width=p.coverage_window)
best["pass"] = coverage_pass(best, p.min_coverage)
log.info(
    "%d candidate pairs -> %d reciprocal best -> %d pass coverage >= %s",
    len(cands),
    len(best),
    int(best["pass"].sum()),
    p.min_coverage,
)
write_tsv(best, snakemake.output.best)
write_bed(best[best["pass"]], snakemake.output.bed)
