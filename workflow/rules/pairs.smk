rule pair_peaks:
    """Reciprocal-best rev/fwd pairs, filtered on coverage at both peaks."""
    input:
        fwd=f"{OUT}/peaks/{{sample}}.fwd.filtered.tsv",
        rev=f"{OUT}/peaks/{{sample}}.rev.filtered.tsv",
        fwd_bw=lambda wc: bigwig(wc.sample, "fwd"),
        rev_bw=lambda wc: bigwig(wc.sample, "rev"),
    output:
        best=f"{OUT}/pairs/{{sample}}.best_pairs.tsv",
        bed=f"{OUT}/pairs/{{sample}}.bed",
    log:
        f"{OUT}/logs/pair_peaks/{{sample}}.log",
    conda:
        "../envs/procap.yaml"
    params:
        max_distance=config["pairs"]["maxDistance"],
        coverage_window=config["pairs"]["coverageWindow"],
        min_coverage=config["pairs"]["minCoverage"],
    script:
        "../scripts/pair_peaks.py"


rule merge_replicates:
    """Pairs reproducible across the samples of a group."""
    input:
        beds=lambda wc: expand(f"{OUT}/pairs/{{s}}.bed", s=GROUP_MEMBERS[wc.group]),
    output:
        bed=f"{OUT}/groups/{{group}}.bed",
        tsv=f"{OUT}/groups/{{group}}.tsv",
    log:
        f"{OUT}/logs/merge_replicates/{{group}}.log",
    conda:
        "../envs/procap.yaml"
    params:
        min_samples=config["merging"]["minSamples"],
        max_gap=config["merging"]["maxGap"],
    script:
        "../scripts/merge_replicates.py"
