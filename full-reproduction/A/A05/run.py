"""Recompute within-patient RNA–ATAC marker concordance from frozen projections."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

CACHE = Path("data/cache/prepared")
DICTIONARY = Path("handoff/state-dictionary-v1.tsv")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    rna, atac = [
        pd.read_csv(CACHE / f"metacell_{modality}_markers.tsv.gz", sep="\t").set_index(
            "metacell", verify_integrity=True
        )
        for modality in ("rna", "atac")
    ]
    assert not rna.index.hasnans and not atac.index.hasnans
    assert set(rna.index) == set(atac.index) and set(rna.columns) == set(atac.columns)
    assert np.isfinite(rna.to_numpy()).all() and np.isfinite(atac.to_numpy()).all()
    keys = rna.index.to_series().str.split("|", regex=False, expand=True)
    assert keys.shape[1] == 4 and not keys.isna().any().any()
    keys.columns = ["number", "state", "library", "patient"]
    state_map = pd.read_csv(DICTIONARY, sep="\t")[["cell_status", "coarse"]].drop_duplicates()
    malignant = set(state_map.loc[state_map.cell_status == "Malignant", "coarse"])
    kept = keys[keys.state.isin(malignant)]
    gene_order = sorted(rna.columns)
    results = []
    for (patient, state), group in kept.groupby(["patient", "state"]):
        for gene in gene_order:
            x, y = rna.loc[group.index, gene], atac.loc[group.index, gene]
            estimable = len(x) >= 3 and x.nunique() > 1 and y.nunique() > 1
            rho = spearmanr(x, y).statistic if estimable else np.nan
            results.append((patient, state, gene, len(group), rho))
    frame = pd.DataFrame(results, columns=["patient", "state", "gene", "paired_n", "rho"])
    summary = frame.assign(positive=frame.rho.gt(0)).groupby(["state", "gene"]).agg(
        observed_patients=("patient", "size"),
        estimable_patients=("rho", "count"),
        positive_patients=("positive", "sum"),
        patient_median_rho=("rho", "median"),
    )
    args.out.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.out / "patient_state.tsv", sep="\t", index=False, na_rep="NA")
    summary.to_csv(args.out / "state_summary.tsv", sep="\t", na_rep="NA")
    audit = dict(paired=len(keys), malignant_pairs=len(kept),
                 patients=kept.patient.nunique(), genes=len(gene_order),
                 patient_state_gene_rows=len(frame), estimable=int(frame.rho.notna().sum()))
    (args.out / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit))


if __name__ == "__main__":
    main()
