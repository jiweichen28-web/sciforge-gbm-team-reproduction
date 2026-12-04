"""TCGA-only exploratory OS analysis using a fixed four-marker Hypoxic score."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import CensoredData, logrank

MARKERS = ["AKAP12", "BNIP3L", "HILPDA", "VEGFA"]


def km(rows):
    out, survival = [(0, len(rows), 0, 0, 1.0)], 1.0
    at_risk = len(rows)
    for time, events in rows.groupby("OS.time")["OS"]:
        n = len(events)
        deaths = int(events.sum())
        survival *= 1 - deaths / at_risk
        out.append((time, at_risk, deaths, n-deaths, survival))
        at_risk -= n
    return pd.DataFrame(out, columns=["days", "at_risk", "deaths", "censored", "survival"])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    src = args.source / "tcga"
    args.out.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(src / "verified-counts.tsv", sep="\t").set_index("file", verify_integrity=True)
    hits = json.loads((src / "files.json").read_text())["data"]["hits"]
    eligible = []
    for f in hits:
        file = f["file_id"] + ".tsv"
        for case in f["cases"]:
            for sample in case["samples"]:
                if sample["sample_type"] == "Primary Tumor":
                    eligible.append((case["submitter_id"], sample["submitter_id"], file, file in manifest.index))
    audit = pd.DataFrame(eligible, columns=["patient", "sample", "file", "available"]).drop_duplicates()
    selected = audit[audit.available].sort_values(["patient", "sample", "file"]).drop_duplicates("patient")
    clinical = pd.read_excel(args.source / "tcga-cdr.xlsx", sheet_name="TCGA-CDR")
    clinical = clinical.loc[clinical.type == "GBM", ["bcr_patient_barcode", "OS", "OS.time"]]
    eligible_os = clinical.OS.isin([0, 1]) & clinical["OS.time"].ge(0)
    cohort = selected.merge(clinical[eligible_os], left_on="patient", right_on="bcr_patient_barcode",
                            validate="one_to_one").drop(columns="bcr_patient_barcode")
    for idx, entry in cohort.iterrows():
        path = src / "counts" / entry.file
        with path.open("rb") as f:
            assert hashlib.file_digest(f, "sha256").hexdigest() == manifest.loc[entry.file, "sha256"]
        frame = pd.read_csv(path, sep="\t", skiprows=1, usecols=["gene_id", "gene_name", "unstranded"])
        genes = frame.loc[frame.gene_id.str.startswith("ENSG")]
        assert genes.unstranded.ge(0).all()
        extracted = genes.loc[genes.gene_name.isin(MARKERS)].groupby("gene_name").unstranded.sum()
        assert set(extracted.index) == set(MARKERS)
        cohort.loc[idx, MARKERS] = np.log1p(extracted[MARKERS].to_numpy() * 1e4 / genes.unstranded.sum())
    cohort["score"] = cohort[MARKERS].mean(axis=1)
    audit.to_csv(args.out / "files.tsv", sep="\t", index=False)
    cohort.to_csv(args.out / "cohort.tsv", sep="\t", index=False)
    results, curves = [], []
    for predictors in [MARKERS, *[[g for g in MARKERS if g != leave] for leave in MARKERS]]:
        score = cohort[predictors].mean(axis=1)
        for quantile in (.5, .75):
            cut = score.quantile(quantile)
            low, high = cohort[score <= cut], cohort[score > cut]
            if min(len(low), len(high)) == 0:
                continue
            censored = [CensoredData.right_censored(g["OS.time"], g.OS.eq(0)) for g in (low, high)]
            test = logrank(*censored)
            label = ",".join(predictors)
            results.append((label, quantile, cut, len(low), len(high), int(low.OS.sum()),
                            int(high.OS.sum()), test.statistic, test.pvalue))
            for arm, rows in [("low", low), ("high", high)]:
                curves.append(km(rows).assign(genes=label, quantile=quantile, arm=arm))
    pd.DataFrame(results, columns=["genes", "quantile", "cut", "n_low", "n_high", "deaths_low",
                 "deaths_high", "z", "p"]).to_csv(args.out / "logrank.tsv", sep="\t", index=False)
    pd.concat(curves, ignore_index=True).to_csv(args.out / "km.tsv", sep="\t", index=False)
    print(json.dumps({"gdc_primary_candidates": len(audit), "primary_available": len(selected),
                      "tcga_cdr_eligible": len(cohort), "events": int(cohort.OS.sum())}))


if __name__ == "__main__":
    main()
