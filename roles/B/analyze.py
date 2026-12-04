"""复算 Visium 病理分层，并输出可审计的分母和配对结果。"""
from pathlib import Path
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

BASE = Path(__file__).resolve().parent
ROOT = BASE.parents[1]
CACHE = ROOT / "data/cache"
STATE = "Cell state abundances::"
HIST = "Histopath annotation overlap::"
NICHE = "Spatial niche abundances::"
GENE = "Gene Expression::"
KEY = ["section", "spot_id"]
POS = ["array_row", "array_col"]
SUMMARY = ["size", "count", "sum"]


def read(path):
    return pd.read_csv(path, sep="\t", low_memory=False)


def save(table, out, name):
    compressed = name in {"cross_version_keys", "patient_contrasts", "section_contrasts", "section_region_metrics"}
    suffix = ".tsv.gz" if compressed else ".tsv"
    compression = {"method": "gzip", "mtime": 0} if compressed else None
    table.to_csv(out / (name + suffix), sep="\t", index=False, na_rep="NA",
                 float_format="%.12g", compression=compression)


def accepted(values):
    return values.where(np.isfinite(values) & values.ge(0))


def state_columns(config, dictionary, out):
    a = read(dictionary)
    if set(a.version) != {"v1"} or a.duplicated(["cell_status", "fine"]).any():
        raise ValueError("甲字典的版本或状态键不符合规格")
    b = read(ROOT / "data/paper_state_dictionary.tsv")
    comparison = b.merge(a, on=["cell_status", "fine"], how="outer", validate="1:1",
                         indicator=True, suffixes=("_frozen", "_A"))
    comparison["same_column"] = (STATE + comparison.visium_label).eq(comparison.visium_column)
    comparison["same_coverage"] = comparison.visium_sections_with_model_feature.eq(comparison.sections_present)
    comparison["same_coarse"] = comparison.coarse_frozen.eq(comparison.coarse_A)
    save(comparison, out, "dictionary_comparison")
    malignant = a.query("cell_status == 'Malignant'").set_index("fine")
    mapping = {}
    for metric, label in config["states"].items():
        fine = label.removesuffix(" (cell state)")
        column = malignant.loc[fine, "visium_column"]
        if not column.startswith(STATE):
            raise ValueError(f"无有效状态丰度映射 {fine}")
        mapping[metric] = column
    save(pd.DataFrame(mapping.items(), columns=["metric", "visium_column"]), out, "dictionary_used")
    return mapping


def analysis_metrics(frame, mapping, genes):
    states = accepted(frame.reindex(columns=mapping.values()).rename(
        columns={column: name for name, column in mapping.items()}))
    den = states.sum(axis=1, min_count=len(mapping))
    states["ac_prog"] = states.ac_prog1 + states.ac_prog2
    metric_sets = {"relative": states.div(den.where(den.gt(0)), axis=0), "abundance": states}
    niches = {"tm_hypoxia": "Hypoxic 1 (niche)", "tm_gliosis": "Gliosis",
              "tm_dev_ac": "Dev-like (AC)", "tm_dev_opc": "Dev-like (OPC)"}
    metric_sets["niche_abundance"] = accepted(frame.reindex(columns=[NICHE + x for x in niches.values()]))
    metric_sets["niche_abundance"].columns = list(niches)
    markers = accepted(frame.reindex(columns=[GENE + g for g in genes]))
    depth = accepted(frame.gene_umis)
    markers = markers.div(depth.where(depth.gt(0)), axis=0) * 10000
    markers.columns = genes
    for name, members in {"marker_hypoxia": ["HILPDA", "BNIP3L", "VEGFA", "AKAP12", "ANXA2"],
                          "marker_gliosis": ["AQP4", "SLC1A3", "ALDH1L1"],
                          "marker_ac": ["AQP4", "SLC1A3", "ALDH1L1"]}.items():
        markers[name] = markers[members].mean(axis=1, skipna=False)
    metric_sets["expression_per_10k"] = markers
    return pd.concat(metric_sets, axis=1), den


def pathology_scores(labels, tolerance):
    # 边界容差仅用于范围校验，阈值比较仍使用发布原值。
    return labels.where(labels.ge(-tolerance) & labels.le(1 + tolerance))


def prepare(config, mapping, out, sample_map, tolerance=0):
    audit, coverage, aggregates, positions, correlations = [], [], [], [], []
    regions = {name: HIST + label for name, label in config["regions"].items()}
    for path in sorted((CACHE / "prepared/visium").glob("*.tsv.gz")):
        frame = read(path)
        section = path.name.removesuffix(".tsv.gz")
        meta = read(path.with_name(section + ".metadata.tsv")).iloc[0]
        identities = {"section": section, "patient": meta.patient, "site": meta.site,
                      "sample": meta.visium_library}
        for field, expected in identities.items():
            if not frame[field].eq(expected).all():
                raise ValueError(f"{section} {field} 与元数据不符")
        if len(frame) != meta.spots or frame.duplicated(KEY).any() or frame[KEY].isna().any().any():
            raise ValueError(f"{section} 点数或原键异常")
        mapped = sample_map.loc[section]
        if mapped.library != meta.visium_library or mapped.records != len(frame) or mapped.site != meta.site:
            raise ValueError(f"{section} 与样本映射不符")
        positions.append(frame[KEY + POS + ["sample"]].copy())
        frame = frame.loc[frame.in_tissue.eq(1)]
        if frame[POS].isna().any().any() or frame.duplicated(POS).any():
            raise ValueError(f"{section} 组织内坐标缺失或重复")
        metric, denominator = analysis_metrics(frame, mapping, config["marker_genes"])
        audit.append(dict(**identities, physical_section=mapped.physical_section,
                          match_status=mapped.match_status, physical_candidates=mapped.physical_candidates,
                          spots=int(meta.spots), tissue=len(frame),
                          missing_states=" | ".join(k for k, v in mapping.items() if v not in frame),
                          invalid_six=int(denominator.isna().sum()), zero_six=int(denominator.eq(0).sum())))
        labels = frame.reindex(columns=regions.values())
        labels.columns = list(regions)
        labels = pathology_scores(labels, tolerance)
        for threshold in config["overlap_sensitivity"]:
            hits = labels.ge(threshold)
            multi = hits.sum(axis=1).gt(1)
            for region in labels:
                hit = hits[region]
                coverage.append(dict(**identities, threshold=threshold, region=region,
                                     present=regions[region] in frame, tissue=len(frame),
                                     unknown=int(labels[region].isna().sum()), overlap=int(hit.sum()),
                                     multi=int((hit & multi).sum()), exclusive=int((hit & ~multi).sum())))
                for rule, keep in [("exclusive", hit & ~multi), ("author_overlap", hit)]:
                    selected = metric.loc[keep]
                    aggregates.extend(dict(**identities, threshold=threshold, rule=rule, region=region,
                                           evidence=evidence, metric=name, size=len(selected),
                                           count=int(selected[evidence, name].count()),
                                           sum=selected[evidence, name].sum())
                                      for evidence, name in metric.columns)
        subset = accepted(frame.loc[:, frame.columns.str.startswith(NICHE)])
        subset.columns = subset.columns.str.removeprefix(NICHE)
        subset = subset.sort_index(axis=1)
        corr = subset.corr(method="spearman", min_periods=20)
        for i, left in enumerate(corr):
            for right in corr.columns[i+1:]:
                correlations.append(dict(**identities, left=left, right=right,
                                         n=int(subset[[left, right]].dropna().shape[0]),
                                         rho=corr.loc[left, right]))
    result = pd.DataFrame(aggregates)
    save(pd.DataFrame(audit), out, "section_qc")
    coverage = pd.DataFrame(coverage)
    save(coverage, out, "pathology_coverage")
    save(coverage.groupby(["patient", "region", "threshold"], as_index=False).agg(
        sections=("section", "size"), covered_sections=("present", "sum"),
        tissue=("tissue", "sum"), unknown=("unknown", "sum"), overlap=("overlap", "sum"),
        multi=("multi", "sum"), exclusive=("exclusive", "sum")), out, "patient_pathology_coverage")
    correlations = pd.DataFrame(correlations).dropna(subset=["rho"])
    save(correlations, out, "fig2_section_niche_correlations")
    pairs = correlations.groupby(["patient", "left", "right"], as_index=False).rho.mean()
    network = pairs.groupby(["left", "right"], as_index=False).agg(
        n_patients=("rho", "size"), equal_rho=("rho", "mean"))
    save(network, out, "fig2_niche_edges")
    draw_network(network, out)
    return result, pd.concat(positions, ignore_index=True)


def draw_network(network, out):
    # 对称矩阵保留所有可估计边，避免按结果选边。
    matrix = pd.concat([network, network.rename(columns={"left": "right", "right": "left"})])
    matrix = matrix.pivot(index="left", columns="right", values="equal_rho")
    fig, ax = plt.subplots(figsize=(8, 7), layout="constrained")
    image = ax.imshow(matrix, vmin=-1, vmax=1, cmap="RdBu_r")
    ax.set_xticks(range(len(matrix.columns)), matrix.columns, rotation=60, ha="right")
    ax.set_yticks(range(len(matrix.index)), matrix.index)
    fig.colorbar(image, ax=ax, label="Patient-weighted Spearman correlation")
    fig.savefig(out / "fig2_niche_correlations.png", dpi=170)
    plt.close(fig)


def coordinate_checks(portal, out):
    import h5py
    details = []
    for pattern, section in [("EDFig5i_*_ST_map.h5ad", "AT10-BRA-5-FO-1_2"),
                             ("Fig4g_*_ST_map.h5ad", "AT15-BRA-4-FO-C2-S27")]:
        path, = CACHE.glob(pattern)
        left = portal.loc[portal.section.eq(section)].copy()
        left["barcode"] = left.spot_id.str.split("_", n=1).str[0]
        if not left.spot_id.eq(left.barcode + "_" + left["sample"]).all():
            raise ValueError(f"{section} 门户原键格式不符")
        with h5py.File(path) as handle:
            obs = handle["obs"]
            right = pd.DataFrame({"other_spot_id": obs["_index"].asstr()[:]})
            right["barcode"] = right.other_spot_id.str.rsplit("_", n=1).str[-1]
            right["other_library"] = right.other_spot_id.str.rsplit("_", n=1).str[0]
            for c in POS:
                data = obs[c]
                if isinstance(data, h5py.Group):
                    codes = data["codes"][:]
                    vals = pd.to_numeric(data["categories"].asstr()[:]) if data["categories"].dtype.kind in "OSU" else data["categories"][:]
                    right[c] = np.where(codes >= 0, vals[codes], np.nan)
                else:
                    right[c] = data[:]
        joined = left.merge(right, on="barcode", how="outer", validate="1:1",
                            indicator=True, suffixes=("_portal", "_other"))
        shared = joined._merge.eq("both")
        missing = joined[[c + s for c in POS for s in ["_portal", "_other"]]].isna().any(axis=1)
        equal = np.logical_and.reduce([joined[c + "_portal"].eq(joined[c + "_other"]) for c in POS])
        joined["status"] = np.select([~shared, missing, equal],
                                     [joined._merge.astype(str), "missing_coordinates", "match"],
                                     default="coordinate_conflict")
        joined["other_file"] = path.name
        joined["portal_target"] = section
        details.append(joined)
    table = pd.concat(details, ignore_index=True)
    save(table, out, "cross_version_keys")
    save(table.groupby(["portal_target", "other_file", "status"]).size().rename("n").reset_index(),
         out, "cross_version_qc")


def contrasts(aggregates, config, out):
    cuts, all_patients, summary, leave_out = [], [], [], []
    minimum_section = config["minimum_spots_per_section_region"]
    requirements = [tuple(x) for x in config["contrasts"]]
    for gene in config["marker_genes"]:
        requirements.extend((gene, region, "cellular") for region in ["pseudopalisade", "necrosis", "perinecrotic"])
    for (threshold, rule, evidence, metric), group in aggregates.groupby(["threshold", "rule", "evidence", "metric"]):
        for name, first, second in requirements:
            if name != metric:
                continue
            info = dict(threshold=threshold, rule=rule, evidence=evidence, metric=metric,
                        first=first, second=second)
            arms = group.pivot(index=["patient", "section"], columns="region", values=SUMMARY)
            pair = arms.loc[:, [(stat, region) for region in [first, second] for stat in SUMMARY]]
            pair.columns = [f"{stat}{i}" for i in [1, 2] for stat in SUMMARY]
            same = pair[["count1", "count2"]].ge(minimum_section).all(axis=1)
            section = pair.assign(eligible=same, delta=(pair.sum1 / pair.count1 - pair.sum2 / pair.count2).where(same))
            cuts.append(section.reset_index().assign(**info))
            for scope, selected in [("all_sections", pair), ("same_section", pair.loc[same])]:
                by_patient = selected.groupby(level="patient").sum().reindex(
                    pair.index.get_level_values("patient").unique(), fill_value=0)
                for minimum in [5, 10, config["minimum_spots_per_patient_region"]]:
                    fields = dict(**info, scope=scope, minimum=minimum)
                    eligible = by_patient[["count1", "count2"]].ge(minimum).all(axis=1)
                    m1 = (by_patient.sum1 / by_patient.count1).where(eligible)
                    m2 = (by_patient.sum2 / by_patient.count2).where(eligible)
                    pat = by_patient.assign(eligible=eligible, mean1=m1, mean2=m2, delta=m1-m2)
                    all_patients.append(pat.rename_axis("patient").reset_index().assign(**fields))
                    valid = pat.loc[eligible]
                    counts = valid[["count1", "count2"]].sum()
                    delta = valid.delta
                    pooled = ((valid.sum1.sum() / counts.count1 - valid.sum2.sum() / counts.count2)
                              if len(valid) else np.nan)
                    summary.append(dict(**fields, n=len(valid), n1=counts.count1, n2=counts.count2,
                                        positive=int(delta.gt(0).sum()), tie=int(delta.eq(0).sum()),
                                        negative=int(delta.lt(0).sum()),
                                        counterexamples=" | ".join(delta.index[delta.lt(0)]),
                                        pooled=pooled, equal=delta.mean(), same_section_pairs=int(same.sum())))
                    leave_out.extend(dict(**fields, excluded=p, n=len(valid)-1,
                                          equal=delta.drop(p).mean()) for p in valid.index)
    result = pd.DataFrame(summary)
    patients = pd.concat(all_patients, ignore_index=True)
    save(pd.concat(cuts, ignore_index=True), out, "section_contrasts")
    save(patients, out, "patient_contrasts")
    save(result, out, "contrast_summary")
    save(pd.DataFrame(leave_out), out, "leave_one_out")
    return patients


def plot(patients, out, threshold, minimum):
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True, layout="constrained")
    for axis, region in zip(axes, ["pseudopalisade", "perinecrotic", "necrosis"]):
        pick = patients.query("eligible and metric == 'hypoxic1' and first == @region and second == 'cellular' "
                              "and scope == 'all_sections' and rule == 'exclusive' "
                              "and threshold == @threshold and minimum == @minimum")
        for evidence, group in pick.groupby("evidence"):
            if evidence == "relative":
                axis.scatter(group.delta * 100, group.patient, color="#1d6472")
        axis.axvline(0, color="0.6", linewidth=1)
        axis.set_title(region.replace("_", " ").title())
        axis.set_xlabel("Hypoxic 1 difference (percentage points)")
    axes[0].set_ylabel("Patient")
    fig.savefig(out / "hypoxic1_patient.png", dpi=170)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dictionary", type=Path, default=BASE / "inputs/A-state-dictionary-v1.tsv")
    parser.add_argument("--out", type=Path, default=BASE / "results")
    parser.add_argument("--pathology-tolerance", type=float, default=0)
    args = parser.parse_args()
    if not np.isfinite(args.pathology_tolerance) or not 0 <= args.pathology_tolerance < 1:
        parser.error("病理范围容差须为 [0,1) 内有限值")
    if args.pathology_tolerance and args.out.resolve() == (BASE / "results").resolve():
        parser.error("容差复跑须另设输出目录，保留原封存结果")
    config = yaml.safe_load((ROOT / "config/analysis.yaml").read_text())["spatial"]
    if not args.dictionary.is_file():
        parser.error("缺甲核验字典，主分析停止")
    args.out.mkdir(parents=True, exist_ok=True)
    sample_map = read(ROOT / "data/sample_map.tsv").query("modality == 'visium'").set_index(
        "section")
    if not sample_map.index.is_unique:
        raise ValueError("样本映射切片键重复")
    mapping = state_columns(config, args.dictionary, args.out)
    agg, portal = prepare(config, mapping, args.out, sample_map, args.pathology_tolerance)
    if set(portal.section) != set(sample_map.index):
        raise ValueError("逐点输入和样本映射的切片集合不一致")
    coordinate_checks(portal, args.out)
    agg["mean"] = agg["sum"] / agg["count"].where(agg["count"].gt(0))
    save(agg, args.out, "section_region_metrics")
    patients = contrasts(agg, config, args.out)
    plot(patients, args.out, config["primary_overlap"], config["minimum_spots_per_patient_region"])


if __name__ == "__main__":
    main()
