"""Replay the frozen spatial inclusion rules and attribute differences to spot keys."""
import sys
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from analyze import CACHE, CONFIG, DICTIONARY, OUT, read

B = Path("handoff/incoming/B-sealed/results")
EPS = 1e-12
CFG = CONFIG["spatial"]
REGIONS = list(CFG["regions"])
ARMS = ["pseudopalisade", "cellular"]
PREFIX = "Histopath annotation overlap::"
PRESETS = [PREFIX + label for label in CFG["regions"].values()]
SPOT = ["patient", "site", "section", "spot_id", "array_row", "array_col"]


def save(frame, name, compressed=False):
    suffix = ".tsv.gz" if compressed else ".tsv"
    compression = {"method": "gzip", "mtime": 0} if compressed else None
    frame.to_csv(HERE / (name + suffix), sep="\t", index=False, na_rep="NA",
                 float_format="%.17g", compression=compression)


def normalize_overlap(labels):
    in_range = np.isfinite(labels) & labels.ge(-EPS) & labels.le(1 + EPS)
    return labels.where(in_range).clip(0, 1)


def replay():
    mapping = read(DICTIONARY).query("cell_status == 'Malignant'").set_index("fine").visium_column
    state_cols = [mapping[label.removesuffix(" (cell state)")] for label in CFG["states"].values()]
    files = read("data/frozen_inputs.tsv").cache_path
    section_rows, changes, violations, bounds, denominator_rows = [], [], [], [], []
    for path in files[files.str.startswith("prepared/visium/") & files.str.endswith(".tsv.gz")]:
        frame = read(CACHE / path, usecols=lambda col: col in SPOT + state_cols + ["in_tissue"]
                     or col.startswith(PREFIX))
        frame = frame.loc[frame.in_tissue.eq(1)]
        assert frame[["section", "spot_id"]].notna().all().all() and not frame.spot_id.duplicated().any()
        patient, section = frame[["patient", "section"]].iloc[0]
        observed = frame.loc[:, frame.columns.str.startswith(PREFIX)]
        labels = frame.reindex(columns=PRESETS).set_axis(REGIONS, axis=1)
        for col in observed:
            x = observed[col]
            outside = x.lt(0) | x.gt(1) | (x.notna() & ~np.isfinite(x))
            true_outside = x.lt(-EPS) | x.gt(1+EPS) | (x.notna() & ~np.isfinite(x))
            bounds.append((patient, section, col.removeprefix(PREFIX), col in PRESETS, len(x),
                           x.isna().sum(), x.min(), x.max(), x.lt(0).sum(), x.gt(1).sum(),
                           true_outside.sum()))
            if outside.any():
                rows = frame.loc[outside, SPOT].assign(region=col.removeprefix(PREFIX),
                            preset=col in PRESETS, overlap=x.loc[outside],
                            true_outside=true_outside.loc[outside])
                violations.append(rows)
        states = frame.reindex(columns=state_cols)
        valid_values = np.isfinite(states) & states.ge(0)
        c_den = states.sum(axis=1, min_count=len(state_cols))
        b_den = states.where(valid_values).sum(axis=1, min_count=len(state_cols))
        c_valid = valid_values.all(axis=1) & np.isfinite(c_den) & c_den.gt(0)
        b_valid = b_den.gt(0)
        c_ratio = states[state_cols[0]].div(c_den.where(c_valid))
        b_ratio = states[state_cols[0]].where(valid_values[state_cols[0]]).div(b_den.where(b_valid))
        assert c_valid.equals(b_valid) and c_den.loc[c_valid].equals(b_den.loc[b_valid])
        assert c_ratio.equals(b_ratio)
        denominator_rows.append((patient, section, len(frame), c_valid.sum(), c_den.eq(0).sum(),
                                 (c_valid != b_valid).sum(), (c_ratio.fillna(-1) != b_ratio.fillna(-1)).sum()))
        c_hit_labels = labels.where(np.isfinite(labels))
        b_hit_labels = labels.where(labels.ge(0) & labels.le(1))
        tolerant_labels = normalize_overlap(labels)
        for threshold, rule in product(CFG["overlap_sensitivity"], ["exclusive", "author_overlap"]):
            hits = {model: x.ge(threshold) for model, x in
                    [("C", c_hit_labels), ("B", b_hit_labels), ("tolerant", tolerant_labels)]}
            for arm in ARMS:
                keep = {model: h[arm] & (h.sum(axis=1).eq(1) if rule == "exclusive" else True)
                        for model, h in hits.items()}
                accepted = {model: mask & c_valid for model, mask in keep.items()}
                for model in hits:
                    mask = accepted[model]
                    section_rows.append((patient, section, threshold, rule, arm, model,
                                         keep[model].sum(), mask.sum(), c_ratio.loc[mask].sum(),
                                         states.loc[mask, state_cols[0]].sum()))
                assert keep["C"].equals(keep["tolerant"]), (section, threshold, rule, arm)
                diff = keep["C"].ne(keep["B"])
                if diff.any():
                    changed = frame.loc[diff, SPOT].join(labels.loc[diff].add_prefix("overlap_"))
                    changed = changed.join(states.loc[diff].rename(columns=dict(zip(state_cols, CFG["states"]))))
                    changed = changed.assign(threshold=threshold, rule=rule, arm=arm,
                        six_sum=c_den.loc[diff], six_valid=c_valid.loc[diff], ratio=c_ratio.loc[diff])
                    for model in hits:
                        changed[f"{model}_hits"] = hits[model].loc[diff].apply(
                            lambda row: "|".join(row.index[row]), axis=1)
                        changed[f"{model}_selected"] = keep[model].loc[diff]
                        changed[f"{model}_valid"] = accepted[model].loc[diff]
                    changes.append(changed)
    save(pd.concat(changes, ignore_index=True), "changed_spot_keys", compressed=True)
    save(pd.concat(violations, ignore_index=True), "out_of_range_spot_keys", compressed=True)
    save(pd.DataFrame(bounds, columns=["patient", "section", "region", "preset", "tissue_n", "na_n",
         "min_overlap", "max_overlap", "below_0", "above_1", "outside_tolerance"]), "overlap_bounds")
    save(pd.DataFrame(denominator_rows, columns=["patient", "section", "tissue_n", "valid_n",
         "zero_sum_n", "validity_mismatches", "ratio_mismatches"]), "denominator_check")
    return pd.DataFrame(section_rows, columns=["patient", "section", "threshold", "rule", "arm", "model",
                                              "selected_n", "n", "ratio_sum", "abundance_sum"])


def pair_sections(rows):
    index = ["patient", "section", "threshold", "rule", "model"]
    paired = rows.pivot(index=index, columns="arm", values=["selected_n", "n", "ratio_sum", "abundance_sum"])
    paired.columns = [f"{metric}_{arm}" for metric, arm in paired.columns]
    paired = paired.reset_index()
    paired["eligible"] = paired[[f"n_{arm}" for arm in ARMS]].ge(CFG["minimum_spots_per_section_region"]).all(axis=1)
    return effects(paired)


def effects(paired):
    for metric in ["ratio", "abundance"]:
        for arm in ARMS:
            paired[f"{metric}_{arm}"] = paired[f"{metric}_sum_{arm}"].div(paired[f"n_{arm}"].replace(0, np.nan))
        paired[f"{metric}_delta"] = paired[f"{metric}_pseudopalisade"] - paired[f"{metric}_cellular"]
    return paired


def patient_table(sections):
    index = ["patient", "threshold", "rule", "model"]
    measures = [f"{metric}_{arm}" for metric, arm in product(
        ["selected_n", "n", "ratio_sum", "abundance_sum"], ARMS)]
    base = sections[index].drop_duplicates().set_index(index).index
    rows = []
    scopes = [("all_sections", sections), ("same_section", sections.loc[sections.eligible])]
    for (scope, selected), minimum in product(scopes, CONFIG["pseudopalisade_sensitivity"]["minimum_spots_per_patient_region"]):
        grouped = selected.groupby(index)[measures].sum().reindex(base, fill_value=0).reset_index()
        grouped["eligible"] = grouped[[f"n_{arm}" for arm in ARMS]].ge(minimum).all(axis=1)
        rows.append(effects(grouped).assign(scope=scope, minimum=minimum))
    return pd.concat(rows, ignore_index=True)


def check_sealed(sections, patients):
    contrast = "evidence == 'relative' and metric == 'hypoxic1' and first == 'pseudopalisade' and second == 'cellular'"
    for level, frame in [("section", sections), ("patient", patients)]:
        keys = ["patient", "threshold", "rule"] + (["section"] if level == "section" else ["scope", "minimum"])
        b = read(B / f"{level}_contrasts.tsv.gz").query(contrast).set_index(keys)
        c = read(OUT / f"spatial_{level}_effects.tsv").rename(columns={"overlap": "threshold"})
        if level == "patient":
            c["scope"] = c.scope.replace("paired_sections", "same_section")
        c = c.set_index(keys)
        for model, sealed in [("B", b), ("C", c)]:
            actual = frame.query("model == @model").set_index(keys)
            assert actual.index.is_unique and sealed.index.is_unique and len(sealed) == len(actual)
            sealed = sealed.loc[actual.index]
            assert actual.eligible.equals(sealed.eligible)
            for i, (arm, c_arm) in enumerate(zip(ARMS, ["pseudo", "cellular"]), start=1):
                assert np.array_equal(actual[f"n_{arm}"], sealed[f"count{i}" if model == "B" else f"n_{c_arm}"])
                np.testing.assert_allclose(actual[f"ratio_sum_{arm}"],
                    sealed[f"sum{i}" if model == "B" else f"ratio_sum_{c_arm}"], rtol=1e-9, atol=1e-12)
            delta = actual.ratio_delta.where(actual.eligible) if model == "B" else actual.ratio_delta
            np.testing.assert_allclose(delta, sealed["delta" if model == "B" else "ratio_delta"],
                                       rtol=1e-8, atol=1e-10, equal_nan=True)
            print(f"{model} {level}: {len(actual)} frozen rows matched")


def wide(frame, keys):
    table = frame.pivot(index=keys, columns="model")
    table.columns = [f"{model}_{metric}" for metric, model in table.columns]
    return table.reset_index()


def main():
    edge = pd.Series([-2 * EPS, -EPS / 2, .9 - EPS / 2, .9, 1 + EPS / 2, 1 + 2 * EPS, np.inf])
    normalized = normalize_overlap(edge)
    assert normalized.isna().tolist() == [True, False, False, False, False, True, True]
    assert normalized.ge(.9).tolist() == [False, False, False, True, True, False, False]
    sections = pair_sections(replay())
    patients = patient_table(sections)
    check_sealed(sections, patients)
    for level, frame, keys in [("section", sections, ["section"]),
                                ("patient", patients, ["scope", "minimum"])]:
        pivot = wide(frame, ["patient", *keys, "threshold", "rule"])
        compared = [col[2:] for col in pivot if col.startswith("C_")]
        for col in compared:
            assert pivot[f"C_{col}"].equals(pivot[f"tolerant_{col}"]), (level, col)
        for arm in ARMS:
            pivot[f"C_minus_B_n_{arm}"] = pivot[f"C_n_{arm}"] - pivot[f"B_n_{arm}"]
        save(pivot, f"{level}_reconciliation")
    rows = []
    for key, group in patients.groupby(["threshold", "rule", "scope", "minimum", "model"]):
        used = group.loc[group.eligible]
        rows.append((*key, len(used), "|".join(used.patient), used.n_pseudopalisade.sum(),
                     used.n_cellular.sum(), used.ratio_delta.mean(), used.abundance_delta.mean()))
    summary = pd.DataFrame(rows, columns=["threshold", "rule", "scope", "minimum", "model",
        "patient_n", "patients", "n_pseudopalisade", "n_cellular", "patient_equal_ratio_delta",
        "patient_equal_abundance_delta"])
    keys = ["threshold", "rule", "scope", "minimum"]
    sealed = read(B / "contrast_summary.tsv").query(
        "evidence == 'relative' and metric == 'hypoxic1' and first == 'pseudopalisade' and second == 'cellular'"
    ).set_index(keys)
    actual = summary.query("model == 'B'").set_index(keys)
    sealed = sealed.loc[actual.index]
    for ours, original in [("patient_n", "n"), ("n_pseudopalisade", "n1"), ("n_cellular", "n2")]:
        assert np.array_equal(actual[ours], sealed[original])
    np.testing.assert_allclose(actual.patient_equal_ratio_delta, sealed.equal, rtol=1e-10, atol=1e-12)
    print(f"B patient-equal: {len(actual)} frozen summary rows matched")
    save(summary, "patient_equal_reconciliation")
    print("Tolerance and C agree for every section and patient across both cutoffs and both label rules.")


if __name__ == "__main__":
    main()
