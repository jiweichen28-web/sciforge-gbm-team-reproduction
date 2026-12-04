"""Independent Hypoxic 1 check under the versioned pathology handoff."""
import hashlib
from itertools import product
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from analyze import CACHE, CONFIG, DICTIONARY, FIG, OUT, read, save

SPEC = Path("roles/C/inputs/B-pathology-spec-v1.md")
SPEC_SHA = "3d29a6e472f5e10ffa1ff2bb37c002bafcb15230d95b1f68b99fa193c1c63175"
DICT_SHA = "a0b4d2a7609f3dfb38619bd35ac27c31894b9ea2891e75a65eff7cdbd62ce3af"
REGIONS = CONFIG["spatial"]["regions"]
PREFIX = "Histopath annotation overlap::"
STATE_PREFIX = "Cell state abundances::"
TARGETS = ["pseudopalisade", "cellular"]


def state_columns():
    handoff = read(DICTIONARY)
    frozen = read("data/paper_state_dictionary.tsv")
    frozen["visium_column"] = STATE_PREFIX + frozen.visium_label
    keys = ["cell_status", "coarse", "fine", "visium_column"]
    differences = handoff[keys].merge(frozen[keys], how="outer", indicator=True)
    save(differences.loc[differences._merge.ne("both")], "dictionary_mapping_differences")
    mapping = handoff.loc[handoff.cell_status.eq("Malignant")].set_index("fine").visium_column
    labels = [label.removesuffix(" (cell state)") for label in CONFIG["spatial"]["states"].values()]
    return [mapping[label] for label in labels]


def section_tables(columns):
    audit, coverage, cells, validity = [], [], [], []
    sample_map = read("data/sample_map.tsv")
    sections = CACHE / "prepared/visium"
    index = read("data/frozen_inputs.tsv").cache_path
    paths = [CACHE / path for path in index if path.startswith("prepared/visium/") and path.endswith(".tsv.gz")]
    for path in paths:
        section = path.name.removesuffix(".tsv.gz")
        meta = read(sections / f"{section}.metadata.tsv").iloc[0]
        requested = ["patient", "site", "section", "sample", "sample_name", "spot_id", "in_tissue",
                     "array_row", "array_col", *columns]
        raw = read(path, usecols=lambda col: col in requested or col.startswith(PREFIX))
        assert meta.section == section and len(raw) == meta.spots
        for col, value in {"patient": meta.patient, "site": meta.site, "section": section,
                           "sample": meta.visium_library, "sample_name": section}.items():
            assert raw[col].eq(value).all(), (section, col)
        assert raw.spot_id.notna().all() and raw.spot_id.is_unique
        frame = raw.loc[raw.in_tissue.eq(1)]
        coords = frame[["array_row", "array_col"]]
        mapped = sample_map.loc[sample_map.section.eq(section) & sample_map.library.eq(meta.visium_library)]
        audit.append(dict(patient=meta.patient, site=meta.site, section=section, library=meta.visium_library,
                          spots=len(raw), in_tissue=len(frame), missing_coord_n=coords.isna().any(axis=1).sum(),
                          duplicate_coord_rows=coords.duplicated(keep=False).sum(),
                          physical_section=" | ".join(mapped.physical_section.dropna().astype(str)),
                          match_status=" | ".join(mapped.match_status.dropna().astype(str)),
                          physical_candidates=" | ".join(mapped.physical_candidates.dropna().astype(str)),
                          mappings=len(mapped)))
        state = frame.reindex(columns=columns)
        finite = np.isfinite(state).all(axis=1)
        nonnegative = state.ge(0).all(axis=1)
        total = state.sum(axis=1, min_count=len(columns))
        valid = finite & nonnegative & np.isfinite(total) & total.gt(0)
        ratio = state[columns[0]].div(total.where(valid))
        pathology = [c for c in frame if c.startswith(PREFIX)]
        for threshold in CONFIG["spatial"]["overlap_sensitivity"]:
            preset = frame.reindex(columns=[PREFIX + label for label in REGIONS.values()])
            hits = np.isfinite(preset) & preset.ge(threshold)
            multitarget = hits.sum(axis=1).gt(1)
            all_regions = sorted(set(pathology) | set(preset.columns))
            for col in all_regions:
                scores = frame[col] if col in frame else pd.Series(np.nan, index=frame.index)
                hit = np.isfinite(scores) & scores.ge(threshold)
                coverage.append((meta.patient, section, threshold, col.removeprefix(PREFIX), col in frame,
                                 len(frame), scores.isna().sum(), scores.eq(0).sum(), hit.sum(),
                                 (hit & multitarget).sum()))
            for rule, region in product(CONFIG["pseudopalisade_sensitivity"]["label_rules"], TARGETS):
                selected = hits[PREFIX + REGIONS[region]]
                if rule == "exclusive":
                    selected = selected & ~multitarget
                use = selected & valid
                cells.append((threshold, rule, meta.patient, section, region, use.sum(),
                              ratio.loc[use].sum(), state.loc[use, columns[0]].sum()))
                validity.append((threshold, rule, meta.patient, section, region, selected.sum(),
                                 (selected & ~finite).sum(),
                                 (selected & finite & ~nonnegative).sum(),
                                 (selected & finite & nonnegative & total.eq(0)).sum(), use.sum(),
                                 " | ".join(col for col in columns if col not in raw)))
    save(pd.DataFrame(audit), "spatial_section_key_audit")
    save(pd.DataFrame(coverage, columns=["patient", "section", "overlap", "region", "column_present",
                                         "in_tissue_n", "na_n", "zero_n", "hit_n", "multi_preset_hit_n"]),
         "spatial_coverage")
    save(pd.DataFrame(validity, columns=["overlap", "rule", "patient", "section", "region", "selected_n",
                                         "nonfinite_or_missing_n", "negative_n", "zero_sum_n", "valid_n",
                                         "absent_state_columns"]), "spatial_denominator_audit")
    return pd.DataFrame(cells, columns=["overlap", "rule", "patient", "section", "region",
                                        "n", "ratio_sum", "abundance_sum"])


def effects(frame, keys, minimum):
    measures = ["n", "ratio_sum", "abundance_sum"]
    a, b = (frame.loc[frame.region.eq(region)].groupby(keys, as_index=False)[measures].sum() for region in TARGETS)
    paired = a.merge(b, on=keys, how="outer", suffixes=("_pseudo", "_cellular"), validate="one_to_one")
    for arm in ["pseudo", "cellular"]:
        measures_arm = [f"{col}_{arm}" for col in measures]
        paired[measures_arm] = paired[measures_arm].fillna(0)
        for metric in ["ratio", "abundance"]:
            paired[f"{metric}_{arm}"] = paired[f"{metric}_sum_{arm}"].div(paired[f"n_{arm}"].replace(0, np.nan))
    paired["eligible"] = paired.n_pseudo.ge(minimum) & paired.n_cellular.ge(minimum)
    for metric in ["ratio", "abundance"]:
        paired[f"{metric}_delta"] = paired[f"{metric}_pseudo"] - paired[f"{metric}_cellular"]
    return paired


def summarize(cells):
    primary = CONFIG["spatial"]["primary_overlap"]
    patient_minimum = CONFIG["spatial"]["minimum_spots_per_patient_region"]
    section_minimum = CONFIG["spatial"]["minimum_spots_per_section_region"]
    keys = ["overlap", "rule", "patient"]
    sections = effects(cells, [*keys, "section"], section_minimum)
    save(sections, "spatial_section_effects")
    matched_sections = cells.merge(sections.loc[sections.eligible, [*keys, "section"]],
                                   on=[*keys, "section"], validate="many_to_one")
    patients, summaries, leave_out = [], [], []
    for minimum, scope in product(CONFIG["pseudopalisade_sensitivity"]["minimum_spots_per_patient_region"],
                                  ["all_sections", "paired_sections"]):
        frame = cells
        if scope == "paired_sections":
            frame = cells.copy()
            allowed = frame.merge(sections[[*keys, "section", "eligible"]],
                                  on=[*keys, "section"], validate="many_to_one").eligible.to_numpy()
            frame.loc[~allowed, ["n", "ratio_sum", "abundance_sum"]] = 0
            assert frame.n.sum() == matched_sections.n.sum()
        paired = effects(frame, keys, minimum).assign(minimum=minimum, scope=scope)
        patients.append(paired)
        for (overlap, rule), roster in paired.groupby(["overlap", "rule"]):
            good = roster.loc[roster.eligible]
            params = dict(overlap=overlap, rule=rule, minimum=minimum, scope=scope)
            row = dict(**params, patient_n=len(good), excluded_n=len(roster)-len(good),
                       positive_n=good.ratio_delta.gt(0).sum(), equal_n=good.ratio_delta.eq(0).sum(),
                       negative_n=good.ratio_delta.lt(0).sum(), n_pseudo=good.n_pseudo.sum(),
                       n_cellular=good.n_cellular.sum())
            for metric in ["ratio", "abundance"]:
                row[f"{metric}_patient_equal"] = good[f"{metric}_delta"].mean()
                row[f"{metric}_spot_pooled"] = (
                    good[f"{metric}_sum_pseudo"].sum()/row["n_pseudo"] -
                    good[f"{metric}_sum_cellular"].sum()/row["n_cellular"]) if len(good) else np.nan
            summaries.append(row)
            for patient in good.patient:
                other = good.loc[good.patient.ne(patient)]
                leave_out.append(dict(**params, excluded_patient=patient, remaining_n=len(other),
                                      ratio_delta=other.ratio_delta.mean(), abundance_delta=other.abundance_delta.mean()))
    patient_table = pd.concat(patients, ignore_index=True)
    save(patient_table, "spatial_patient_effects")
    save(pd.DataFrame(summaries), "spatial_summary")
    save(pd.DataFrame(leave_out), "spatial_leave_one_out")
    view = patient_table.query("overlap == @primary and rule == 'exclusive' and minimum == @patient_minimum "
                               "and scope == 'all_sections' and eligible").sort_values("ratio_delta")
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.barh(view.patient, view.ratio_delta * 100)
    ax.axvline(view.ratio_delta.mean() * 100, color="#b65e44", linestyle="--", label="Patient-equal mean")
    ax.axvline(0, color="black", linewidth=.7)
    ax.set(xlabel="Hypoxic 1 difference (percentage points)", ylabel="Patient")
    ax.legend()
    fig.tight_layout()
    fig.savefig(FIG / "spatial_hypoxic1.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    for path, digest in [(SPEC, SPEC_SHA), (DICTIONARY, DICT_SHA)]:
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, path
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    summarize(section_tables(state_columns()))
