"""Write gene coordinates of an Ensembl release to a TSV."""

from procap.genes import genes_from_ensembl
from procap.utils import log_to_file, write_tsv

log = log_to_file(snakemake.log[0])
genes = genes_from_ensembl(
    int(snakemake.wildcards.release), snakemake.wildcards.species
)
log.info("%d genes", len(genes))
write_tsv(genes, snakemake.output.genes)
