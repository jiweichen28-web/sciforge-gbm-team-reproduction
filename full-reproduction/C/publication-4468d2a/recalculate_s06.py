"""Independently aggregate the frozen spot-level source for S06."""
import argparse
from hashlib import file_digest
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
KEYS = ["patient", "site", "section", "spot_id", "array_row", "array_col"]
ARMS = ["pseudopalisade", "cellular"]
MODELS = ["B_strict", "C_finite", "tolerant"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "S06-independent")
    out = parser.parse_args().out
    out.mkdir(parents=True, exist_ok=True)
    cfg = yaml.safe_load((ROOT / "config/analysis.yaml").read_text())["spatial"]
    mapping = (pd.read_csv(ROOT / "roles/C/inputs/A-state-dictionary-v1.tsv", sep="\t")
               .query("cell_status == 'Malignant'").set_index("fine").visium_column)
    states = [mapping[x.removesuffix(" (cell state)")] for x in cfg["states"].values()]
    labels = {k: f"Histopath annotation overlap::{v}" for k, v in cfg["regions"].items()}
    needed = set(KEYS + ["in_tissue"] + states + list(labels.values()))
    frozen = pd.read_csv(ROOT / "data/frozen_inputs.tsv", sep="\t")
    sources = frozen[frozen.cache_path.str.startswith("prepared/visium/") &
                     frozen.cache_path.str.endswith(".tsv.gz")]
    source_rows, sections, changed = [], [], []
    for item in sources.itertuples():
        file = ROOT / "data/cache" / item.cache_path
        with file.open("rb") as handle:
            sha = file_digest(handle, "sha256").hexdigest()
        assert sha == item.sha256 and file.stat().st_size == item.bytes, file
        source_rows.append((item.cache_path, sha))
        d = pd.read_csv(file, sep="\t", usecols=lambda x: x in needed)
        d = d.loc[d.in_tissue.eq(1)]
        assert len(d) and not d.duplicated(KEYS).any()
        assert d[KEYS[:3]].drop_duplicates().shape[0] == 1
        patient, site, section = d[KEYS[:3]].iloc[0]
        state = d[states]
        hypoxic = state[states[0]]
        total = state.sum(axis=1, min_count=6)
        valid = (np.isfinite(state) & state.ge(0)).all(axis=1) & np.isfinite(total) & total.gt(0)
        ratio = hypoxic.div(total.where(valid))
        label = d.reindex(columns=labels.values()).set_axis(labels.keys(), axis=1)
        finite = np.isfinite(label)
        hit = {
            "B_strict": finite & label.ge(.90) & label.le(1),
            "C_finite": finite & label.ge(.90),
            "tolerant": label.where(finite & label.ge(-1e-12) & label.le(1+1e-12)).clip(0, 1).ge(.90),
        }
        for arm in ARMS:
            selected = {m: hm[arm] & hm.sum(axis=1).eq(1) for m, hm in hit.items()}
            assert selected["C_finite"].equals(selected["tolerant"])
            for model, mask in selected.items():
                keep = valid & mask
                sections.append((patient, site, section, model, arm, int(mask.sum()),
                    int(keep.sum()), ratio[keep].sum(), hypoxic[keep].sum(), total[keep].sum()))
            diff = selected["B_strict"].ne(selected["C_finite"])
            if diff.any():
                changed.append(d.loc[diff, KEYS].join(label.loc[diff]).assign(
                    arm=arm, B_strict=selected["B_strict"], C_finite=selected["C_finite"],
                    valid_state=valid, hypoxic1=hypoxic, six_state_sum=total, spot_ratio=ratio))
    metrics = ["selected_n", "spot_n", "ratio_sum", "hypoxic1_sum", "six_state_sum"]
    arms = pd.DataFrame(sections, columns=["patient", "site", "section", "model", "arm", *metrics])
    wide = arms.pivot(index=["patient", "site", "section", "model"], columns="arm", values=metrics)
    wide.columns = [f"{field}_{arm}" for field, arm in wide.columns]
    wide = wide.reset_index()

    def effects(d, minimum):
        for arm in ARMS:
            n = d[f"spot_n_{arm}"]
            d[f"ratio_mean_{arm}"] = d[f"ratio_sum_{arm}"].div(n.where(n.gt(0)))
        d["eligible"] = d[[f"spot_n_{arm}" for arm in ARMS]].ge(minimum).all(axis=1)
        d["delta_pp"] = (100 * (d.ratio_mean_pseudopalisade - d.ratio_mean_cellular)).where(d.eligible)
        return d

    section = effects(wide, 5)
    fields = [f"{metric}_{arm}" for metric in metrics for arm in ARMS]
    index = ["patient", "model"]
    all_patients = wide.groupby(index)[fields].sum()
    patient = pd.concat([
        effects(g.groupby(index)[fields].sum().reindex(all_patients.index, fill_value=0)
                .reset_index(), 20).assign(scope=scope)
        for scope, g in [("all_sections", wide), ("same_section", section[section.eligible])]
    ], ignore_index=True)
    summary = []
    for (scope, model), d in patient.groupby(["scope", "model"]):
        for exclude in (False, True):
            g = d.loc[d.eligible & (d.patient.ne("AT15") if exclude else True)]
            summary.append((scope, model, exclude, len(g),
                            g.spot_n_pseudopalisade.sum(), g.spot_n_cellular.sum(), g.delta_pp.mean()))
    summary = pd.DataFrame(summary, columns=["scope", "model", "exclude_AT15", "patient_n",
        "spot_n_pseudopalisade", "spot_n_cellular", "patient_equal_delta_pp"])
    targets = {("all_sections", "B_strict"): (26, 14435, 17.9414398663),
               ("all_sections", "C_finite"): (26, 21522, 17.4100036343),
               ("same_section", "C_finite"): (26, 33, 14.9202722365)}
    eligible = summary.query("not exclude_AT15 and patient_n > 0").set_index(["scope", "model"])
    assert len(eligible) == 5 and set(patient.loc[patient.eligible, "patient"]) == {"AT15"}
    for key, expected in targets.items():
        np.testing.assert_allclose(eligible.loc[key].iloc[-3:].astype(float), expected, rtol=0, atol=1e-9)
    assert not summary.loc[summary.exclude_AT15, "patient_n"].any()
    assert section.query("section == 'AT15-BRA-4-FO-C3-S33' and model == 'B_strict'").spot_n_cellular.item() == 4
    tables = {"section-arms": arms, "section-contrasts": section,
              "patient-contrasts": patient, "patient-equal": summary,
              "changed-spot-keys": pd.concat(changed, ignore_index=True),
              "frozen-sources": pd.DataFrame(source_rows, columns=["cache_path", "sha256"])}
    for name, d in tables.items():
        d.to_csv(out / f"{name}.tsv", sep="\t", index=False, na_rep="NA", float_format="%.17g")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
