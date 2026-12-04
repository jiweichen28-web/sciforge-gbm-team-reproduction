"""按切片或患者汇总发布丰度区域效应，附权重分解和最近邻对照。"""
from pathlib import Path
import pandas as pd

OUT = Path(__file__).resolve().parent
x = pd.read_csv(OUT / "pathology_sections.tsv", sep="\t")
keys = ["patient", "section", "threshold", "rule"]
comparisons, weights = [], []
for region in ["pseudopalisade", "necrosis", "perinecrotic"]:
    base = x.loc[x.region.eq(region), keys + ["valid", "ratio_sum"]]
    ct = x.loc[x.region.eq("cellular"), keys + ["valid", "ratio_sum"]]
    paired = base.merge(ct, on=keys, suffixes=("_region", "_ct"), validate="1:1")
    for (threshold, rule), table in paired.groupby(["threshold", "rule"]):
        for scope, frame in [("all_sections", table),
                             ("same_section", table.loc[table.valid_region.ge(5) & table.valid_ct.ge(5)])]:
            totals = frame.groupby("patient")[["valid_region", "valid_ct", "ratio_sum_region", "ratio_sum_ct"]].sum()
            for minimum in [5, 10, 20]:
                q = totals.loc[totals.valid_region.ge(minimum) & totals.valid_ct.ge(minimum)].copy()
                if q.empty:
                    continue
                q["region_mean"] = q.ratio_sum_region / q.valid_region
                q["ct_mean"] = q.ratio_sum_ct / q.valid_ct
                q["delta"] = q.region_mean - q.ct_mean
                n1, n2 = q.valid_region.sum(), q.valid_ct.sum()
                q["region_weight"] = q.valid_region / n1
                q["ct_weight"] = q.valid_ct / n2
                q["pooled_minus_equal_contribution"] = (
                    (q.region_weight - 1/len(q))*q.region_mean - (q.ct_weight - 1/len(q))*q.ct_mean)
                params = dict(region=region, threshold=threshold, rule=rule, scope=scope, minimum=minimum)
                pooled = q.ratio_sum_region.sum()/n1 - q.ratio_sum_ct.sum()/n2
                equal = q.delta.mean()
                assert abs(q.pooled_minus_equal_contribution.sum() - (pooled-equal)) < 1e-12
                comparisons.append(dict(**params, n_patients=len(q), n1=n1, n2=n2, pooled=pooled,
                                        equal=equal, positive=q.delta.gt(0).sum(),
                                        negative_patients=" | ".join(q.index[q.delta.lt(0)]) or "NA"))
                for patient in q.index:
                    q.loc[patient, "equal_after_excluding"] = q.delta.drop(patient).mean()
                weights.append(q.reset_index().assign(**params))
pd.DataFrame(comparisons).to_csv(OUT / "publisher_pathology_contrasts.tsv", sep="\t", index=False, na_rep="NA")
pd.concat(weights).to_csv(OUT / "publisher_patient_weight_decomposition.tsv", sep="\t", index=False, na_rep="NA")
near = pd.read_csv(OUT / "nearest_core_spots.tsv", sep="\t")
near["delta"] = near.core_ratio - near.cellular_ratio
near.groupby("patient").agg(
    n_core=("core_spot_id", "size"), unique_controls=("cellular_spot_id", "nunique"),
    median_distance_um=("distance_um", "median"), mean_delta=("delta", "mean"),
).to_csv(OUT / "nearest_core_patients.tsv", sep="\t")
