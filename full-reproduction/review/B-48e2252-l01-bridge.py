"""Hold B's spot universe fixed while comparing fractions with absolute abundance."""
import argparse
from pathlib import Path

import pandas as pd

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("transfer_dir", type=Path)
parser.add_argument("output", type=Path)
args = parser.parse_args()
p = args.transfer_dir
states = ["Angiogenic TAMs", "Stress-response TAMs"]
read = lambda name, **kwargs: pd.read_csv(p / name, sep="\t", **kwargs)
spots = read("S08-L01-spots.tsv.gz", usecols=lambda name: name.startswith("overlap_")
             or name in ["patient", "section", "myeloid_sum", *states])
coverage = read("S08-coverage.tsv")
valid_sections = coverage.loc[coverage.myeloid_present.str.split(" | ", regex=False).str.len().eq(12), "section"]
assert len(valid_sections) == 87
spots = spots.loc[spots.section.isin(valid_sections) & spots.myeloid_sum.gt(0)].copy()
mask = spots.filter(like="overlap_").ge(.90)
fraction_columns = [f"{state}_fraction" for state in states]
spots[fraction_columns] = spots[states].div(spots.myeloid_sum, axis=0).to_numpy()
columns = ["myeloid_sum", *states, *fraction_columns]


def summarize(region):
    sub = spots.loc[mask.sum(axis=1).eq(1) & mask[f"overlap_{region}"]]
    group = sub.groupby("patient")
    mean = group[columns].mean()
    mean["spots"] = group.size()
    return mean.loc[mean.spots.ge(20)]


baseline = summarize("cellular")
parts = []
for region in ("pseudopalisade", "necrosis", "perinecrotic"):
    paired = summarize(region).join(baseline, how="inner", rsuffix="_cellular")
    result = paired[["spots", "spots_cellular"]].copy()
    for field in columns:
        result[f"delta_{field}"] = paired[field] - paired[f"{field}_cellular"]
    parts.append(result.assign(region=region))
pd.concat(parts).reset_index().to_csv(args.output, sep="\t", index=False)
