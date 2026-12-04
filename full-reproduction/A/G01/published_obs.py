"""Recount GBO states from publisher H5AD category codes."""
import argparse
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with args.input.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    assert digest == "74e28f13e8ea395ccc27a9a375796836cba133465b769417218833f9c6ad2c99"
    cols = ["study", "batch_category", "sample_name", "predictions"]
    values = {}
    with ZipFile(args.input) as z:
        origin = json.loads(z.read("provenance.json"))
        for col in cols:
            levels = json.loads(z.read(f"{col}.categories.json"))
            codes = np.load(io.BytesIO(z.read(f"{col}.codes.npy")), allow_pickle=False)
            assert codes.ndim == 1 and codes.dtype.kind == "i"
            values[col] = pd.Categorical.from_codes(codes, levels)
    frame = pd.DataFrame(values)
    assert len(frame) == 2346252
    totals = frame.groupby("study", observed=True, dropna=False).size()
    subset = frame.loc[frame.study.isin(["parse_data", "xenium_GFP_data"])]
    group = cols[:-1]
    counts = subset.groupby(cols, observed=True, dropna=False).size().rename("n").reset_index()
    counts["denominator"] = counts.groupby(group, observed=True, dropna=False).n.transform("sum")
    counts["fraction"] = counts.n / counts.denominator
    assert counts.n.sum() == len(subset)
    counts.to_csv(args.out / "sample_states.tsv", sep="\t", index=False, na_rep="NA")
    compare = subset.groupby(["study", "sample_name", "predictions"], observed=True,
                             dropna=False).size().rename("n").reset_index()
    keys = ["study", "sample_name"]
    compare["denominator"] = compare.groupby(keys, observed=True, dropna=False).n.transform("sum")
    compare["fraction"] = compare.n / compare.denominator
    assert compare.n.sum() == len(subset)
    compare.to_csv(args.out / "condition_states.tsv", sep="\t", index=False, na_rep="NA")
    # Keep the publisher spellings, including the uncorrected E30 category.
    baseline_names = ["E25 baseline", "E30 baseine"]
    baseline = compare.loc[compare.study.eq("parse_data") & compare.sample_name.isin(baseline_names)]
    assert set(baseline.sample_name) == set(baseline_names)
    baseline.to_csv(args.out / "parse_baseline_states.tsv", sep="\t", index=False)
    audit = {"source": origin, "source_sha256": digest, "total_rows": len(frame),
             "study_counts": totals.to_dict(), "organoid_rows": len(subset),
             "missing_prediction": int(subset.predictions.isna().sum()),
             "missing_batch": int(subset.batch_category.isna().sum()),
             "missing_sample": int(subset.sample_name.isna().sum())}
    (args.out / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit))


if __name__ == "__main__":
    main()
