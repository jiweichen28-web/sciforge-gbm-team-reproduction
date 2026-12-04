"""从乙已经封存的逐点、逐患者和 Ivy 表生成补图输入。"""
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
B = OUT.parent


def tsv(name):
    return pd.read_csv(B / name, sep="\t")


def save(frame, name):
    frame.to_csv(OUT / name, sep="\t", index=False, na_rep="NA")


def main():
    s = tsv("spatial/publisher_pathology_contrasts.tsv")
    cohort = tsv("spatial/section_denominators.tsv").patient.nunique()
    strict = s.query("threshold == .9 and rule == 'exclusive' and minimum == 20")
    pseudo = strict.query("region == 'pseudopalisade'").sort_values("scope").assign(cohort=cohort)
    assert len(pseudo) == 2 and pseudo.n_patients.eq(1).all()
    save(pseudo, "pseudopalisade.tsv")
    q = tsv("spatial/publisher_patient_weight_decomposition.tsv")
    people = q.query("threshold == .9 and rule == 'exclusive' and minimum == 20 "
                     "and scope == 'all_sections' and region == 'necrosis'")
    pooled = strict.query("region == 'necrosis' and scope == 'all_sections'").iloc[0]
    np.testing.assert_allclose(people.delta.mean(), pooled.equal)
    np.testing.assert_allclose(people.ratio_sum_region.sum()/people.valid_region.sum()
                               - people.ratio_sum_ct.sum()/people.valid_ct.sum(), pooled.pooled)
    save(people, "core_weights.tsv")
    save(pd.DataFrame([pooled]), "core_summary.tsv")
    pairs = tsv("spatial/nearest_core_spots.tsv").query("distance_um <= 250").copy()
    assert not pairs.duplicated(["patient", "section", "core_spot_id"]).any()
    pairs["delta"] = pairs.core_ratio - pairs.cellular_ratio
    pairs["control_key"] = pairs.section + "|" + pairs.cellular_spot_id
    near = pairs.groupby("patient", as_index=False).agg(
        core_n=("core_spot_id", "size"), controls_used=("control_key", "nunique"),
        sections=("section", "nunique"), median_um=("distance_um", "median"),
        max_um=("distance_um", "max"), difference=("delta", "mean"))
    near["control_assignments"] = near.core_n
    near["assignments_beyond_first"] = near.core_n - near.controls_used
    counts = pairs.groupby(["patient", "control_key"]).size().gt(1).groupby("patient").sum()
    near["controls_reused"] = near.patient.map(counts)
    actual = tsv("spatial/nearest_core_calipers.tsv").query("max_um == 250").set_index("patient")
    np.testing.assert_allclose(near.set_index("patient").difference, actual.difference)
    save(near, "core_nearest_250um.tsv")
    genes = ["HILPDA", "BNIP3L", "VEGFA", "AKAP12"]
    ivy = tsv("verification/ivy_patient_summary.tsv").query(
        "structure_abbreviation == 'CTpan-reference-histology'").set_index("gene_symbol").loc[genes].reset_index()
    save(ivy, "ivy_markers.tsv")


if __name__ == "__main__":
    main()
