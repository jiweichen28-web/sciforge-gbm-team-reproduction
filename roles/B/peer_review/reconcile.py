"""按原始点键复核乙、丙及容差修订，对照各自封存结果。"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import yaml

OUT = Path(__file__).resolve().parent
B = OUT.parent
sys.path.insert(0, str(B))
import analyze as b

ROOT = b.ROOT
C = ROOT / "handoff/incoming/C-sealed/tables"
TOL = 2e-15
TARGETS = ["pseudopalisade", "cellular", "necrosis", "perinecrotic"]
KEY = ["patient", "section", "threshold", "rule", "region"]


def main():
    config = yaml.safe_load((ROOT / "config/analysis.yaml").read_text())["spatial"]
    labels = config["regions"]
    dictionary = b.read(B / "inputs/A-state-dictionary-v1.tsv")
    dictionary = dictionary.set_index("visium_column")
    assert dictionary.index.is_unique
    mapping = b.read(B / "results/dictionary_used.tsv").set_index("metric").visium_column
    coverage = {c: [0, 0, 0, []] for c in dictionary.index}
    counts, changes, bounds = [], [], []
    for path in sorted((b.CACHE / "prepared/visium").glob("*.tsv.gz")):
        frame = pd.read_csv(path, sep="\t", usecols=lambda c: c.startswith((b.HIST, b.STATE)) or
                            c in b.KEY + b.POS + ["patient", "in_tissue"])
        frame = frame.loc[frame.in_tissue.eq(1)]
        patient, section = frame[["patient", "section"]].iloc[0]
        for col, tally in coverage.items():
            if col in frame:
                tally[0] += 1
                tally[1] += len(frame)
                tally[2] += int(frame[col].isna().sum())
            else:
                tally[3].append(section)
        hist = frame.loc[:, frame.columns.str.startswith(b.HIST)]
        for col in hist:
            s = hist[col]
            bounds.append(dict(section=section, feature=col, minimum=s.min(), maximum=s.max(),
                               above=int(s.gt(1).sum()), below=int(s.lt(0).sum()),
                               maximum_excess=max(0, s.max()-1), below_tolerance=int(s.lt(-TOL).sum()),
                               above_tolerance=int(s.gt(1+TOL).sum())))
        preset = hist.reindex(columns=[b.HIST + label for label in labels.values()])
        preset.columns = list(labels)
        states = frame.reindex(columns=mapping.to_list())
        total_c = states.sum(axis=1, min_count=len(mapping))
        valid_c = np.isfinite(states).all(axis=1) & states.ge(0).all(axis=1) & np.isfinite(total_c) & total_c.gt(0)
        total_b = b.accepted(states).sum(axis=1, min_count=len(mapping))
        valid_b = total_b.gt(0)
        assert valid_c.equals(valid_b)
        np.testing.assert_array_equal(total_b, total_c)
        ratio = frame[mapping["hypoxic1"]].div(total_c.where(valid_c))
        for threshold in config["overlap_sensitivity"]:
            hits = {"original": b.pathology_scores(preset, 0).ge(threshold),
                    "C": np.isfinite(preset) & preset.ge(threshold),
                    "revised": b.pathology_scores(preset, TOL).ge(threshold)}
            for rule in ["exclusive", "author_overlap"]:
                eligible = {k: v if rule == "author_overlap" else v & v.sum(axis=1).eq(1).to_numpy()[:, None]
                            for k, v in hits.items()}
                for region in TARGETS:
                    row = dict(patient=patient, section=section, threshold=threshold, rule=rule, region=region)
                    changed = eligible["original"][region].ne(eligible["revised"][region])
                    for name, mask in eligible.items():
                        selected = mask[region]
                        row.update({f"{name}_hit": int(hits[name][region].sum()),
                                    f"{name}_selected": int(selected.sum()),
                                    f"{name}_zero": int((selected & total_c.eq(0)).sum()),
                                    f"{name}_valid": int((selected & valid_c).sum()),
                                    f"{name}_ratio_sum": ratio.loc[selected & valid_c].sum()})
                    row["gained_valid"] = int((changed & eligible["revised"][region] & valid_c).sum())
                    row["lost_valid"] = int((changed & eligible["original"][region] & valid_c).sum())
                    counts.append(row)
                    if threshold == .9 and rule == "exclusive" and (patient == "AT15" or section == "AT4-BRA5-FO-2_1") and changed.any():
                        sample = frame.loc[changed, b.KEY + b.POS].join(preset).head(4).copy()
                        sample["region"] = region
                        sample["original_selected"] = eligible["original"][region]
                        sample["revised_selected"] = eligible["revised"][region]
                        sample["original_hits"] = hits["original"].sum(axis=1)
                        sample["revised_hits"] = hits["revised"].sum(axis=1)
                        sample["six_sum"] = total_c
                        sample["hypoxic1_ratio"] = ratio
                        changes.append(sample)
    audit = pd.DataFrame(counts)
    bound_table = pd.DataFrame(bounds)
    assert bound_table[["below_tolerance", "above_tolerance"]].to_numpy().sum() == 0
    verify(audit)
    audit.to_csv(OUT / "section_reconciliation.tsv", sep="\t", index=False, float_format="%.17g")
    bound_table.to_csv(OUT / "pathology_bounds.tsv", sep="\t", index=False, float_format="%.17g")
    pd.concat(changes).to_csv(OUT / "spot_examples.tsv", sep="\t", index=False, float_format="%.17g")
    actual = pd.DataFrame.from_dict(coverage, orient="index", columns=[
        "actual_sections", "actual_spots", "actual_missing", "actual_absent_ids"])
    actual["actual_absent_ids"] = actual.actual_absent_ids.map(" | ".join)
    table = dictionary.join(actual)
    assert table.sections_present.eq(table.actual_sections).all()
    assert table.spots_in_present_sections.eq(table.actual_spots).all()
    assert table.missing_values_in_present_sections.eq(table.actual_missing).all()
    assert table.absent_section_ids.fillna("").eq(table.actual_absent_ids).all()
    table["actual_absent_ids"] = table.actual_absent_ids.replace("", "NA")
    table.rename_axis("visium_column").to_csv(OUT / "dictionary_portal.tsv", sep="\t")
    summary_diffs()


def verify(audit):
    for name, path in [("original", B / "results"), ("revised", OUT / "revised")]:
        persisted = b.read(path / "section_region_metrics.tsv.gz").query(
            "evidence == 'relative' and metric == 'hypoxic1' and region in @TARGETS")
        compared = audit.merge(persisted[KEY + ["size", "count", "sum"]], on=KEY, validate="1:1")
        assert len(compared) == len(audit)
        for suffix, field in [("selected", "size"), ("valid", "count"), ("ratio_sum", "sum")]:
            np.testing.assert_allclose(compared[name + "_" + suffix], compared[field], rtol=1e-10, atol=1e-12)
    c = b.read(C / "spatial_denominator_audit.tsv").rename(columns={"overlap": "threshold"})
    compared = audit.merge(c, on=KEY, validate="1:1")
    assert len(compared) == len(c)
    for suffix, field in [("selected", "selected_n"), ("valid", "valid_n"), ("zero", "zero_sum_n")]:
        np.testing.assert_array_equal(compared["C_" + suffix], compared[field])
        np.testing.assert_array_equal(compared["revised_" + suffix], compared[field])
    effects = b.read(C / "spatial_section_effects.tsv").rename(columns={"overlap": "threshold"})
    for region, field in [("pseudopalisade", "pseudo"), ("cellular", "cellular")]:
        paired = audit.loc[audit.region.eq(region)].merge(effects, on=KEY[:-1], validate="1:1")
        np.testing.assert_allclose(paired.C_ratio_sum, paired["ratio_sum_" + field], rtol=1e-9, atol=1e-10)
        np.testing.assert_allclose(paired.revised_ratio_sum, paired.C_ratio_sum, atol=1e-12)


def summary_diffs():
    keys = ["threshold", "rule", "evidence", "metric", "first", "second", "scope", "minimum"]
    old, new = [b.read(path / "contrast_summary.tsv").query("metric == 'hypoxic1' and second == 'cellular'")
                for path in [B / "results", OUT / "revised"]]
    old.merge(new, on=keys, suffixes=("_original", "_revised"), validate="1:1").to_csv(
        OUT / "hypoxic1_sensitivity.tsv", sep="\t", index=False, na_rep="NA")


if __name__ == "__main__":
    main()
