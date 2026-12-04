"""Reconstruct the two plotted module 7 vs 2 cohorts from frozen case scores."""
import argparse
import hashlib
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import CensoredData, logrank

V01 = Path(__file__).resolve().parents[2] / "V01"
sys.path.insert(0, str(V01))
from run import km

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--out", type=Path, required=True)
args = parser.parse_args()
args.out.mkdir(parents=True, exist_ok=True)


def read(path):
    return pd.read_csv(V01 / path, sep="\t")


tcga = read("table-s10/scores.tsv").rename(columns={
    "shared_all_7": "score_7", "shared_all_2": "score_2", "OS": "event", "OS.time": "days"})
wang = read("wang-original/endpoint_join.tsv").rename(columns={"wang_event": "event", "wang_days": "days"})
frozen = read("wang-original/logrank.tsv").query("early == 7 and late == 2").set_index("endpoint")
curves = read("wang-original/km.tsv").query("early == 7 and late == 2")
tables, results = [], []
for cohort, source in [("TCGA-CDR", tcga), ("Wang published", wang)]:
    frame = source[["patient", "score_7", "score_2", "days", "event"]].copy()
    assert frame.patient.is_unique and frame[["score_7", "score_2"]].notna().all().all()
    eligible = frame[["days", "event"]].notna().all(axis=1)
    assert frame.loc[eligible, "event"].isin([0, 1]).all() and frame.loc[eligible, "days"].ge(0).all()
    q7, q2 = frame.loc[eligible, ["score_7", "score_2"]].quantile(.75)
    h7, h2 = frame.score_7.gt(q7), frame.score_2.gt(q2)
    tie7, tie2 = frame.score_7.eq(q7), frame.score_2.eq(q2)
    group = np.select(
        [~eligible, h7 & h2, h7, h2, tie7 | tie2],
        ["missing_os", "both_high", "module_7", "module_2", "at_threshold_neither_high"],
        default="neither_high",
    )
    expected = frozen.loc[cohort]
    np.testing.assert_allclose([q7, q2], expected[["early_q75", "late_q75"]].to_numpy(float))
    assert int(eligible.sum()) == expected.cohort_n
    arms = []
    for label, frozen_arm in [("module_7", "early"), ("module_2", "late")]:
        arm = frame.loc[group == label, ["event", "days"]].set_axis(["OS", "OS.time"], axis=1)
        assert len(arm) == expected[f"{frozen_arm}_n"] and arm.OS.sum() == expected[f"{frozen_arm}_events"]
        table = curves.loc[curves.cohort.eq(cohort) & curves.arm.eq(frozen_arm),
                           ["days", "at_risk", "deaths", "censored", "survival"]]
        pd.testing.assert_frame_equal(km(arm).reset_index(drop=True), table.reset_index(drop=True), check_dtype=False)
        arms.append(arm)
    test = logrank(*(CensoredData.right_censored(arm["OS.time"], arm.OS.eq(0)) for arm in arms))
    np.testing.assert_allclose([test.statistic, test.pvalue], expected[["z", "p"]].to_numpy(float))
    frame.insert(0, "cohort", cohort)
    frame["patient"] = frame.patient.map(lambda key: hashlib.sha256(f"V01|{cohort}|{key}".encode()).hexdigest())
    frame = frame.rename(columns={"patient": "case_key_sha256"})
    tables.append(frame.assign(os_eligible=eligible, q75_7=q7, q75_2=q2, at_q75_7=tie7, at_q75_2=tie2, group=group))
    results.append(dict(cohort=cohort, os_eligible=int(eligible.sum()), module_7=len(arms[0]), module_2=len(arms[1]),
                        both_high=int((group == "both_high").sum()), missing_os=int((~eligible).sum()),
                        ties_7=int((eligible & tie7).sum()), ties_2=int((eligible & tie2).sum()), p=test.pvalue))
pd.concat(tables).to_csv(args.out / "cases.tsv", sep="\t", index=False, na_rep="NA")
pd.DataFrame(results).to_csv(args.out / "summary.tsv", sep="\t", index=False)
