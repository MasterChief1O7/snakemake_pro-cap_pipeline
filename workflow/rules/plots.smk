FIG = f"{OUT}/figures"
PLOT_LOG = f"{OUT}/logs/plots"


rule plot_peak_heights:
    input:
        peaks=rules.call_peaks.output.peaks,
    output:
        png=f"{FIG}/{{sample}}/peak_heights.{{strand}}.png",
    params:
        bins=config["peaks"]["heightHistBins"],
    log:
        f"{PLOT_LOG}/{{sample}}.peak_heights.{{strand}}.log",
    conda:
        "../envs/procap.yaml"
    script:
        "../scripts/plot_peak_heights.py"


rule plot_pair_coverage:
    input:
        best=rules.pair_peaks.output.best,
    output:
        png=f"{FIG}/{{sample}}/pair_coverage.png",
    params:
        min_coverage=config["pairs"]["minCoverage"],
    log:
        f"{PLOT_LOG}/{{sample}}.pair_coverage.log",
    conda:
        "../envs/procap.yaml"
    script:
        "../scripts/plot_pair_coverage.py"


rule plot_pair_lengths:
    input:
        bed=lambda wc: pairs_bed(wc.name),
    output:
        png=f"{FIG}/{{name}}/pair_lengths.png",
    log:
        f"{PLOT_LOG}/{{name}}.pair_lengths.log",
    conda:
        "../envs/procap.yaml"
    script:
        "../scripts/plot_pair_lengths.py"


rule plot_adjacent_distances:
    input:
        bed=lambda wc: pairs_bed(wc.name),
    output:
        png=f"{FIG}/{{name}}/adjacent_distances.png",
    log:
        f"{PLOT_LOG}/{{name}}.adjacent_distances.log",
    conda:
        "../envs/procap.yaml"
    script:
        "../scripts/plot_adjacent_distances.py"


def pileup_bed(wc):
    if wc.category == "all":
        return pairs_bed(wc.name)
    return f"{OUT}/annotation/{wc.name}.{wc.category}.bed"


rule plot_pileup:
    """Strand-specific coverage around pair centres (averaged over a group's samples)."""
    input:
        bed=pileup_bed,
        fwd=lambda wc: [bigwig(s, "fwd") for s in members(wc.name)],
        rev=lambda wc: [bigwig(s, "rev") for s in members(wc.name)],
    output:
        png=f"{FIG}/{{name}}/pileup.{{category}}.png",
    params:
        flank=config["plots"]["pileupFlank"],
        bin_size=config["plots"]["pileupBinSize"],
        vmax=config["plots"]["pileupVmax"],
    log:
        f"{PLOT_LOG}/{{name}}.pileup.{{category}}.log",
    conda:
        "../envs/procap.yaml"
    script:
        "../scripts/plot_pileup.py"
