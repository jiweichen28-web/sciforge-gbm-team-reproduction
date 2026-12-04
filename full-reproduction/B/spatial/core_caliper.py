"""在同切片最近邻结果上收紧距离，记录患者和对照复用。"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
pairs = pd.read_csv(HERE / "nearest_core_spots.tsv", sep="\t")
pairs["difference"] = pairs.core_ratio - pairs.cellular_ratio
outputs = []
for limit in (100, 250, 500, 1000):
    eligible = pairs.loc[pairs.distance_um.le(limit)]
    grouped = eligible.groupby("patient").agg(
        core_n=("core_spot_id", "size"), controls_used=("cellular_spot_id", "nunique"),
        sections=("section", "nunique"), difference=("difference", "mean"))
    all_patients = grouped.reindex(sorted(pairs.patient.unique()))
    for column in ["core_n", "controls_used", "sections"]:
        all_patients[column] = all_patients[column].fillna(0).astype(int)
    outputs.append(all_patients.reset_index().assign(max_um=limit))
pd.concat(outputs).to_csv(HERE / "nearest_core_calipers.tsv", sep="\t", index=False, na_rep="NA")
