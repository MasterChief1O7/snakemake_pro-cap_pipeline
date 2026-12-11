rule fetch_genes:
    """Gene coordinates from Ensembl (only used when annotation.genes is empty).

    Needs the annotation cached by pyensembl:
    pyensembl install --release <release> --species <species>
    """
    output:
        genes=f"{OUT}/resources/genes.{{species}}.{{release}}.tsv",
    log:
        f"{OUT}/logs/fetch_genes/{{species}}.{{release}}.log",
    conda:
        "../envs/procap.yaml"
    script:
        "../scripts/fetch_genes.py"


rule classify_pairs:
    """Split a set of pairs into TSS, gene-body and intergenic pairs."""
    input:
        bed=lambda wc: pairs_bed(wc.name),
        genes=genes_file(),
    output:
        **{
            f"{c}_{ext}": f"{OUT}/annotation/{{name}}.{c}.{ext}"
            for c in CATEGORIES
            for ext in ("tsv", "bed")
        },
    params:
        tss_width=config["annotation"]["tssWidth"],
        genebody_offset=config["annotation"]["genebodyOffset"],
        intergenic_min_distance=config["annotation"]["intergenicMinDistance"],
    log:
        f"{OUT}/logs/classify_pairs/{{name}}.log",
    conda:
        "../envs/procap.yaml"
    script:
        "../scripts/classify_pairs.py"
