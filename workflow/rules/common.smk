import re
import pandas as pd
from snakemake.utils import validate

validate(config, schema="../schemas/config.schema.yaml")

samples = pd.read_csv(config["samples"], sep="\t", dtype=str, comment="#").set_index(
    "sample", drop=False
)
validate(samples, schema="../schemas/samples.schema.yaml")

OUT = config.get("outdir", "results")
SAMPLES = list(samples.index)

# sample -> groups is many-to-many: the "groups" column is a comma-separated list
GROUP_MEMBERS = {}
for s, gs in samples["groups"].fillna("").items():
    for g in filter(None, (x.strip() for x in gs.split(","))):
        GROUP_MEMBERS.setdefault(g, []).append(s)
GROUPS = list(GROUP_MEMBERS)

clash = set(SAMPLES) & set(GROUPS)
if clash:
    raise ValueError(f"Sample and group names must differ: {sorted(clash)}")

NAMES = SAMPLES + GROUPS  # every set of pairs that gets annotated and plotted
CATEGORIES = ["tss", "genebody", "intergenic"]


wildcard_constraints:
    sample="|".join(map(re.escape, SAMPLES)),
    group="|".join(map(re.escape, GROUPS)) or "__none__",
    name="|".join(map(re.escape, NAMES)),
    strand="fwd|rev",
    category="all|" + "|".join(CATEGORIES),


def bigwig(sample, strand):
    return samples.loc[sample, strand]


def members(name):
    """Samples whose bigWigs belong to a sample or group name."""
    return GROUP_MEMBERS.get(name, [name])


def pairs_bed(name):
    if name in GROUP_MEMBERS:
        return f"{OUT}/groups/{name}.bed"
    return f"{OUT}/pairs/{name}.bed"


def genes_file():
    ann = config["annotation"]
    if ann.get("genes"):
        return ann["genes"]
    ens = ann["ensembl"]
    return f"{OUT}/resources/genes.{ens['species']}.{ens['release']}.tsv"


def pileup_bed(wc):
    if wc.category == "all":
        return pairs_bed(wc.name)
    return f"{OUT}/annotation/{wc.name}.{wc.category}.bed"


def all_plots():
    if not config.get("plots", {}).get("enabled", True):
        return []
    fig = f"{OUT}/figures"
    return (
        expand(
            f"{fig}/{{sample}}/peak_heights.{{strand}}.png",
            sample=SAMPLES,
            strand=["fwd", "rev"],
        )
        + expand(f"{fig}/{{sample}}/pair_coverage.png", sample=SAMPLES)
        + expand(f"{fig}/{{name}}/pair_lengths.png", name=NAMES)
        + expand(f"{fig}/{{name}}/adjacent_distances.png", name=NAMES)
        + expand(
            f"{fig}/{{name}}/pileup.{{category}}.png",
            name=NAMES,
            category=["all"] + CATEGORIES,
        )
    )
