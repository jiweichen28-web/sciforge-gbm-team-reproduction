"""Replay the Table S10 contrasts using Wang's public clinical endpoints."""
import argparse
import hashlib
from pathlib import Path

import pandas as pd
from scipy.stats import CensoredData, logrank

from modules import EARLY, LATE
from run import km


def clinical(root, kind):
    path = root / f"data_clinical_{kind}.txt"
    fields = dict(line.split(" ", 1) for line in path.with_suffix(".txt.pointer").read_text().splitlines())
    raw = path.read_bytes()
    assert fields["oid"] == "sha256:" + hashlib.sha256(raw).hexdigest()
    assert len(raw) == int(fields["size"])
    return pd.read_csv(path, sep="\t", comment="#")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cptac", type=Path)
    p.add_argument("scores", type=Path)
    p.add_argument("tcga", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    patients, samples = (clinical(a.cptac, kind) for kind in ("patient", "sample"))
    assert patients.PATIENT_ID.is_unique and set(patients.PATIENT_ID) == set(samples.PATIENT_ID)
    assert samples.SAMPLE_ID.is_unique
    wang = patients.assign(patient=patients.PATIENT_ID,
        wang_event=patients.VITAL_STATUS.map({"Deceased":1, "Living":0}))
    death = pd.to_numeric(wang.PATH_DIAG_TO_DEATH_DAYS, errors="coerce")
    alive = pd.to_numeric(wang.PATH_DIAG_TO_LAST_CONTACT_DAYS, errors="coerce")
    wang["wang_days"] = death.where(wang.wang_event.eq(1), alive.where(wang.wang_event.eq(0)))
    wang.loc[wang.wang_days.lt(0), "wang_days"] = float("nan")
    scores = pd.read_csv(a.scores, sep="\t").rename(columns={"OS":"gdc_event","OS.time":"gdc_days"})
    matched = wang[["patient","VITAL_STATUS","wang_event","wang_days"]].merge(
        scores, on="patient", how="left", validate="one_to_one", indicator=True)
    assert matched._merge.eq("both").all() and matched.wang_study_member.all()
    valid = matched[matched[["wang_event","wang_days"]].notna().all(axis=1)].copy()
    matched["event_conflict"] = matched.wang_event.ne(matched.gdc_event).where(matched.wang_event.notna())
    matched["days_conflict"] = matched.wang_days.ne(matched.gdc_days).where(matched.wang_days.notna())
    matched.to_csv(a.out/"endpoint_join.tsv",sep="\t",index=False,na_rep="NA")
    tcga = pd.read_csv(a.tcga,sep="\t").rename(columns={"shared_all_11":"score_11",
        "shared_all_7":"score_7","shared_all_2":"score_2"})
    cohorts = [("TCGA-CDR",tcga,"OS","OS.time"), ("Wang published",valid,"wang_event","wang_days"),
               ("GDC on Wang OS-eligible cases",valid,"gdc_event","gdc_days")]
    results, curves = [], []
    for name,g,event,days in cohorts:
        for e in EARLY:
            a_score, b_score = g[f"score_{e}"],g[f"score_{LATE}"]
            a_cut,b_cut = a_score.quantile(.75),b_score.quantile(.75)
            hi_a,hi_b = a_score.gt(a_cut),b_score.gt(b_cut)
            groups = [g.loc[mask,[event,days]].set_axis(["OS","OS.time"],axis=1)
                      for mask in (hi_a & ~hi_b,hi_b & ~hi_a)]
            test = logrank(*(CensoredData.right_censored(x["OS.time"],x.OS.eq(0)) for x in groups))
            results.append((name,e,LATE,len(g),a_cut,b_cut,*[len(x) for x in groups],
                            *[int(x.OS.sum()) for x in groups],test.statistic,test.pvalue))
            for arm,x in zip(("early","late"),groups,strict=True):
                curves.append(km(x).assign(cohort=name,early=e,late=LATE,arm=arm))
    pd.DataFrame(results,columns=["endpoint","early","late","cohort_n","early_q75","late_q75",
        "early_n","late_n","early_events","late_events","z","p"]).to_csv(
        a.out/"logrank.tsv",sep="\t",index=False)
    pd.concat(curves,ignore_index=True).to_csv(a.out/"km.tsv",sep="\t",index=False)
    print(f"Wang study {len(matched)}; valid original OS {len(valid)}; "
          f"event conflicts {matched.event_conflict.sum()}; day conflicts {matched.days_conflict.sum()}")


if __name__ == "__main__":
    main()
