"""Check review outputs against point-level and section-level receipts."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def main(out):
    def read(name, **kwargs):
        return pd.read_csv(out / name, sep="\t", **kwargs)

    sites = read("S04-site-distance.tsv")
    composition = read("S04-site-composition.tsv")
    fractions = composition.groupby(["patient", "site"])[["rna_fraction", "visium_fraction"]].sum()
    np.testing.assert_allclose(fractions, 1)
    assert len(fractions) == len(sites)
    assert sites.js_distance_base2.between(0, 1).all()
    assert sites.total_variation.between(0, 1).all()
    sections = read("S08-coverage.tsv").set_index("section").sort_index()
    myeloid = read("L01-section-regions.tsv").state.unique().tolist()
    point = read("S08-L01-spots.tsv.gz", usecols=lambda name: name in {
        "patient", "section", "spot_id", "umi", "six_state_status", "myeloid_sum", *myeloid}
        or name.startswith("overlap_"))
    assert point.shape[0] == 343799 and len(sections) == 97
    key = ["section", "spot_id"]
    assert not point.duplicated(key).any()
    all_points = point.assign(zero_umi=point.umi.eq(0), zero_six=point.six_state_status.eq("zero"),
                              missing_six=point.six_state_status.eq("missing"))
    sums = all_points.groupby("section")[["zero_umi", "zero_six", "missing_six"]].sum()
    np.testing.assert_array_equal(sums, sections[sums.columns])
    np.testing.assert_array_equal(point.groupby("section").size(), sections.spots)
    complete_sections = sections.index[sections.myeloid_present.str.split(" | ", regex=False).str.len().eq(len(myeloid))]
    complete = point[point.section.isin(complete_sections)]
    np.testing.assert_allclose(complete[myeloid].sum(axis=1), complete.myeloid_sum, rtol=1e-6)
    rules = read("L01-patient-regions.tsv").query("cutoff == 0.90 and rule == 'exclusive'")
    labels = complete.filter(like="overlap_").ge(.9)
    assert len(complete_sections) and len(rules)
    for region, available in rules.groupby("region"):
        selected = complete.loc[labels["overlap_" + region] & labels.sum(axis=1).eq(1)
                                & complete.myeloid_sum.gt(0)]
        counts = selected.groupby("patient").size()
        fractions = selected[myeloid].div(selected.myeloid_sum, axis=0)
        patient_mean = fractions.groupby(selected.patient).mean()
        for row in available.itertuples():
            n = counts.get(row.patient, 0)
            assert row.valid == n
            expected = patient_mean.loc[row.patient, row.state] if n >= 20 else np.nan
            np.testing.assert_allclose(row.mean_fraction, expected, rtol=1e-6)
    print(f"sites={len(sites)}, patients={sites.patient.nunique()}, sections={len(sections)}, "
          f"spots={len(point)}, zero_UMI={sums.zero_umi.sum()}, zero_six={sums.zero_six.sum()}, "
          f"missing_six={sums.missing_six.sum()}, full_myeloid_sections={len(complete_sections)}, "
          f"myeloid_states={len(myeloid)}")
    print(f"Jensen–Shannon median={sites.js_distance_base2.median():.5f}, "
          f"range={sites.js_distance_base2.min():.5f}–{sites.js_distance_base2.max():.5f}")
    for name, columns in (("S08-patient-marker.tsv", ["delta"]),
                          ("L01-paired-regions.tsv", ["pseudopalisade", "necrosis", "perinecrotic"])):
        frame = read(name)
        for column in columns:
            series = frame[column].dropna()
            print(name, column, f"finite={len(series)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
