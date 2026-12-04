"""Extract the exclusive-label sensitivity rows and verify patient counts."""
from pathlib import Path

import pandas as pd

OUT = Path(__file__).resolve().parent
B = OUT.parent
DIR = B / "spatial"
KEY = ["threshold", "rule", "region", "scope", "minimum"]


def main():
    summary = pd.read_csv(DIR / "publisher_pathology_contrasts.tsv", sep="\t")
    patients = pd.read_csv(DIR / "publisher_patient_weight_decomposition.tsv", sep="\t")
    cohort = pd.read_csv(DIR / "section_denominators.tsv", sep="\t").patient.nunique()
    counts = summary.query("region == 'pseudopalisade' and rule == 'exclusive' "
                           "and (scope == 'all_sections' or threshold == .90)").copy()
    counts = counts.sort_values(["scope", "threshold", "minimum"])
    positive = patients.loc[patients.delta.gt(0)].groupby(KEY).patient.agg(
        positive_n="size", positive_patients=lambda x: " | ".join(sorted(set(x)))).reset_index()
    counts = counts.merge(positive, on=KEY, validate="1:1")
    assert len(counts) == 9 and cohort == 12
    assert counts.positive_n.eq(counts.positive).all() and counts.positive.eq(counts.n_patients).all()
    assert counts.positive.tolist() == [3, 1, 1, 2, 1, 1, 1, 1, 1]
    counts["cohort_n"] = cohort
    counts.to_csv(OUT / "support_input.tsv", sep="\t", index=False, na_rep="NA")


if __name__ == "__main__":
    main()
