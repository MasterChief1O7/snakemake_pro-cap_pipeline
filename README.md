# Pro-cap divergent TSS pair calling

[![CI](https://github.com/MasterChief1O7/snakemake_pro-cap_pipeline/actions/workflows/ci.yaml/badge.svg)](https://github.com/MasterChief1O7/snakemake_pro-cap_pipeline/actions/workflows/ci.yaml)
[![Snakemake](https://img.shields.io/badge/snakemake-≥8.0-brightgreen.svg)](https://snakemake.github.io)

A Snakemake workflow that finds **bidirectional transcription initiation
sites** in [Pro-cap](https://doi.org/10.1126/science.1229386) data.

Most active promoters and enhancers in mammals initiate transcription in both
directions: a reverse-strand TSS lies a few hundred base pairs upstream of a
forward-strand TSS ([Core et al. 2014](https://doi.org/10.1038/ng.3142)). In Pro-cap 5'-end coverage this shows up as a pair of
peaks on opposite strands, facing away from each other. The workflow calls
these divergent pairs per sample, keeps the ones that replicate, classifies
them as promoter, gene-body or intergenic, and produces QC plots for every
step.

<p align="center">
  <img src="docs/pileup_example.png" width="520" alt="Pro-cap coverage around called pairs">
  <br><em>Reverse- (red) and forward-strand (green) coverage around called pairs,
  sorted by pair length (synthetic test data).</em>
</p>

## Method

```mermaid
flowchart LR
    A[fwd / rev<br>bigWigs] --> B[Smooth and call<br>peaks per strand]
    B --> C[Remove background<br>peaks]
    C --> D[Pair rev peak with<br>downstream fwd peak]
    D --> E[Keep reciprocal<br>best pairs]
    E --> F[Filter on coverage<br>at both peaks]
    F --> G[Merge replicates:<br>pairs in ≥ N samples]
    F --> H[Classify: TSS /<br>gene body / intergenic]
    G --> H
    F & G & H --> I[QC plots]
```

1. **Peak calling.** Each strand's coverage is smoothed with a Gaussian
   (`peaks.gaussianSD`, default 10 bp) and local maxima are found with
   `scipy.signal.find_peaks`. The genome is processed in padded chunks, so
   memory use stays low without edge effects.
2. **Background removal.** Most raw peaks come from isolated single reads and
   all have nearly the same height, so they form the mode of the log10 height
   histogram. Peaks at or below the upper edge of that modal bin are dropped.
   This needs no user-chosen threshold.
3. **Pairing.** Every reverse-strand peak is paired with each forward-strand
   peak 0–`pairs.maxDistance` bp (default 300) downstream of it. A pair is kept
   only if it is *reciprocally best*: the forward peak is the reverse peak's
   highest partner and vice versa.
4. **Coverage filter.** The signal within ±`pairs.coverageWindow` bp of both
   peaks must be at least `pairs.minCoverage` (with RPM tracks, 0.5 ≈ one read
   per strand for a typical library).
5. **Replicate merging.** Pairs from the samples of a group are clustered, and
   a cluster is kept if it has pairs from at least `merging.minSamples`
   samples. Set it to 1 to get the union.
6. **Annotation.** Pairs are classified as overlapping a TSS window, lying in
   a gene body (past the first `genebodyOffset` bp), or intergenic (more than
   `intergenicMinDistance` bp from any gene).

## Quick start

```bash
git clone https://github.com/MasterChief1O7/snakemake_pro-cap_pipeline.git
cd snakemake_pro-cap_pipeline
mamba env create -f environment.yaml
conda activate procap

# run on the bundled synthetic data (~1 min)
snakemake -s workflow/Snakefile --directory .test --cores 4
pytest tests          # checks the calls against the planted truth
```

To run on your own data, edit `config/samples.tsv` and `config/config.yaml`,
then:

```bash
snakemake --cores 8 --sdm conda      # each rule runs in workflow/envs/procap.yaml
```

On a cluster, add a Snakemake
[executor plugin](https://snakemake.github.io/snakemake-plugin-catalog/), e.g.
`--executor slurm --jobs 50`.

## Input

**`config/samples.tsv`**, tab-separated, one row per replicate:

| column | description |
|---|---|
| `sample` | unique name, used in output file names |
| `groups` | comma-separated groups the sample belongs to, e.g. `WT,all`. Each group gets a merged set of pairs. |
| `fwd` | bigWig of 5'-end coverage, forward strand |
| `rev` | bigWig of 5'-end coverage, reverse strand (negative values are fine) |

The bigWigs should hold single-nucleotide 5'-end counts (e.g. from
`bedtools genomecov -5 -bg -strand + / -`), ideally RPM-normalised so that
`minCoverage` means the same thing across samples.

**Gene annotation.** Either give a TSV (`annotation.genes`) with columns
`chrom, start, end, strand, gene_id, gene_name, biotype`, or leave it empty
and set `annotation.ensembl.release` / `species`. The workflow then builds the
table with [pyensembl](https://github.com/openvax/pyensembl). Download the
annotation once with `pyensembl install --release 102 --species mouse`.

All parameters are documented in [`config/config.yaml`](config/config.yaml)
and checked against [a schema](workflow/schemas/config.schema.yaml).

## Output

```
results/
├── peaks/{sample}.{fwd,rev}.{raw,filtered}.tsv   per-strand peaks
├── pairs/{sample}.best_pairs.tsv                 reciprocal best pairs + coverage + pass flag
├── pairs/{sample}.bed                            final pairs per sample
├── groups/{group}.bed                            reproducible pairs per group
├── annotation/{name}.{tss,genebody,intergenic}.{tsv,bed}
├── figures/{name}/                               QC plots (below)
└── logs/
```

Pairs are BED intervals from the reverse-strand peak (`start`) to the
forward-strand peak (`end - 1`).

## QC plots

| | |
|---|---|
| ![](docs/peak_heights_example.png) **Peak heights.** The background cut-off sits at the single-read mode. | ![](docs/pair_coverage_example.png) **Pair coverage.** Signal at the rev and fwd peak of every best pair, with the threshold. |

Also produced: pair length histograms, spacing of neighbouring pairs, and
coverage pileups for all, TSS, gene-body and intergenic pairs.

## Testing

`.test/make_synthetic_data.py` builds a small genome with planted pairs at
gene TSSs, in gene bodies and in intergenic regions. It also plants pairs
present in only one replicate or only in KO samples, weak pairs, single-strand
peaks and single-read background. `tests/test_end_to_end.py` checks the
workflow's calls against that truth: every planted pair is recovered within
10 bp, and the filters remove what they should. Unit tests cover each step.
CI runs formatting checks, `snakemake --lint`, the unit tests, the full
workflow and the truth comparison on every push.

## Repository layout

```
config/            example configuration and sample sheet
workflow/
  Snakefile
  rules/           *.smk rule definitions
  scripts/         one script per rule
  scripts/procap/  peak calling, pairing, merging, annotation, plotting
  envs/            conda environment for the rules
  schemas/         config and sample sheet validation
.test/             synthetic data and test config
tests/             pytest unit and end-to-end tests
```

## Author

Ankit Gupta. Developed at the Goloborodko lab (IMBA, Vienna) to study the
effect of Spt5 loss on transcription initiation.

## License

[MIT](LICENSE)
