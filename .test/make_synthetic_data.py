#!/usr/bin/env python
"""Generate a small synthetic Pro-cap dataset with known divergent TSS pairs.

Writes, into .test/data/:
    {sample}.{fwd,rev}.bw   5' coverage in RPM (rev strand stored as negative values)
    genes.tsv               gene annotation matching the planted pairs
    truth.tsv               every planted site, its role and the samples it is in

The genome is cut into 10 kb slots; each slot gets one role:

    tss          pair at the TSS of a 3 kb gene                     all samples
    genebody     pair in the middle of an 8 kb gene                 all samples
    intergenic   pair with no gene within 5 kb                      all samples
    ko_specific  intergenic pair                                    KO samples only
    rep_specific intergenic pair                                    one sample only
    weak         pair with ~3 reads per peak (fails coverage)       all samples
    single       forward-strand peak with no reverse partner        all samples
    empty        nothing

On top of that, isolated single reads are scattered uniformly on both strands
as background.

Usage: python .test/make_synthetic_data.py  (deterministic, seed 42)
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

SEED = 42
OUTDIR = Path(__file__).parent / "data"
CHROMS = {"chr1": 1_500_000, "chr2": 800_000, "chrM": 16_299}
SAMPLES = {"WT-R1": "WT", "WT-R2": "WT", "KO-R1": "KO", "KO-R2": "KO"}
SLOT = 10_000
READ_RPM = 0.05  # signal of one read (RPM for a 20M-read library)
TSS_SD = 3  # spread (bp) of initiation positions around a TSS
BACKGROUND_PER_BP = 1 / 500  # single background reads per bp per strand
ROLE_COUNTS = {  # remaining slots are "empty"
    "tss": 60,
    "genebody": 40,
    "intergenic": 40,
    "ko_specific": 15,
    "rep_specific": 24,
    "weak": 15,
    "single": 20,
}


def main():
    rng = np.random.default_rng(SEED)
    OUTDIR.mkdir(parents=True, exist_ok=True)

    slots = [
        (chrom, c)
        for chrom in ("chr1", "chr2")
        for c in range(SLOT // 2, CHROMS[chrom] - SLOT // 2, SLOT)
    ]
    roles = [r for r, n in ROLE_COUNTS.items() for _ in range(n)]
    roles += ["empty"] * (len(slots) - len(roles))
    rng.shuffle(roles)

    sample_names = list(SAMPLES)
    rep_owner = iter(
        np.repeat(sample_names, ROLE_COUNTS["rep_specific"] // len(sample_names))
    )

    sites, genes = [], []
    for (chrom, centre), role in zip(slots, roles):
        if role == "empty":
            continue
        length = int(rng.integers(80, 251))  # distance rev -> fwd peak
        rev_pos = centre + int(rng.integers(-500, 501)) - length // 2
        fwd_pos = rev_pos + length
        mid = (rev_pos + fwd_pos) // 2
        strength = 3.0 if role == "weak" else max(30.0, rng.lognormal(np.log(50), 0.5))

        if role == "ko_specific":
            in_samples = [s for s, g in SAMPLES.items() if g == "KO"]
        elif role == "rep_specific":
            in_samples = [next(rep_owner)]
        else:
            in_samples = sample_names

        if role == "tss":
            strand = rng.choice(["+", "-"])
            tss = mid + int(rng.integers(-50, 51))
            start, end = (tss, tss + 3000) if strand == "+" else (tss - 3000, tss)
            genes.append((chrom, start, end, strand))
        elif role == "genebody":
            strand = rng.choice(["+", "-"])
            genes.append((chrom, mid - 4000, mid + 4000, strand))

        sites.append(
            dict(
                chrom=chrom,
                rev_pos=None if role == "single" else rev_pos,
                fwd_pos=fwd_pos,
                role=role,
                strength=round(strength, 1),
                samples=",".join(in_samples),
            )
        )

    truth = pd.DataFrame(sites).astype({"rev_pos": "Int64"})
    truth.to_csv(OUTDIR / "truth.tsv", sep="\t", index=False)

    genes = pd.DataFrame(genes, columns=["chrom", "start", "end", "strand"])
    genes = genes.sort_values(["chrom", "start"]).reset_index(drop=True)
    genes["gene_id"] = [f"GENE{i:04d}" for i in range(len(genes))]
    genes["gene_name"] = [f"Gene{i}" for i in range(len(genes))]
    genes["biotype"] = "protein_coding"
    genes.to_csv(OUTDIR / "genes.tsv", sep="\t", index=False)

    for sample in sample_names:
        counts = {
            (chrom, strand): np.zeros(size, dtype=np.int32)
            for chrom, size in CHROMS.items()
            for strand in ("fwd", "rev")
        }
        for site in truth.itertuples():
            if sample not in site.samples.split(","):
                continue
            peaks = [("fwd", site.fwd_pos)]
            if site.rev_pos is not pd.NA:
                peaks.append(("rev", site.rev_pos))
            for strand, pos in peaks:
                n = rng.poisson(site.strength)
                reads = np.rint(rng.normal(pos, TSS_SD, n)).astype(int)
                np.add.at(counts[(site.chrom, strand)], reads, 1)
        for (chrom, strand), arr in counts.items():
            n_bg = rng.poisson(BACKGROUND_PER_BP * len(arr))
            np.add.at(arr, rng.integers(0, len(arr), n_bg), 1)

        for strand, sign in (("fwd", 1), ("rev", -1)):
            path = OUTDIR / f"{sample}.{strand}.bw"
            with pyBigWig.open(str(path), "w") as bw:
                bw.addHeader(list(CHROMS.items()))
                for chrom in CHROMS:
                    arr = counts[(chrom, strand)]
                    pos = np.flatnonzero(arr)
                    bw.addEntries(
                        [chrom] * len(pos),
                        pos.tolist(),
                        ends=(pos + 1).tolist(),
                        values=(sign * READ_RPM * arr[pos]).astype(float).tolist(),
                    )

    print(truth["role"].value_counts().to_string())
    print(f"{len(genes)} genes; files written to {OUTDIR}")


if __name__ == "__main__":
    main()
