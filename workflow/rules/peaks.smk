rule call_peaks:
    """Smooth one strand's coverage and call local maxima."""
    input:
        bigwig=lambda wc: bigwig(wc.sample, wc.strand),
    output:
        peaks=f"{OUT}/peaks/{{sample}}.{{strand}}.raw.tsv",
    params:
        gaussian_sd=config["peaks"]["gaussianSD"],
        min_height=config["peaks"]["minHeight"],
        min_prominence=config["peaks"]["minProminence"],
        chunk_size=config["peaks"]["chunkSize"],
        exclude_chroms=config["peaks"]["excludeChroms"],
    log:
        f"{OUT}/logs/call_peaks/{{sample}}.{{strand}}.log",
    conda:
        "../envs/procap.yaml"
    script:
        "../scripts/call_peaks.py"


rule filter_peaks:
    """Drop background peaks below the modal height of the height histogram."""
    input:
        peaks=rules.call_peaks.output.peaks,
    output:
        peaks=f"{OUT}/peaks/{{sample}}.{{strand}}.filtered.tsv",
    params:
        bins=config["peaks"]["heightHistBins"],
    log:
        f"{OUT}/logs/filter_peaks/{{sample}}.{{strand}}.log",
    conda:
        "../envs/procap.yaml"
    script:
        "../scripts/filter_peaks.py"
