"""Audit TCGA endpoint agreement between the GDC public response and TCGA-CDR."""
import argparse
import json
from pathlib import Path

import pandas as pd
from scipy.stats import CensoredData, logrank

from run import km


def numbers(records, name):
    return [r[name] for r in records if isinstance(r.get(name), (int, float)) and r[name] >= 0]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("followups", type=Path)
    p.add_argument("cohort", type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    data = json.loads(args.followups.read_text())["data"]
    assert len(data["hits"]) == data["pagination"]["total"]
    gdc = []
    for record in data["hits"]:
        dem = record.get("demographic", {})
        status = dem.get("vital_status")
        death = numbers([dem], "days_to_death")
        followup = numbers(record.get("diagnoses", []), "days_to_last_follow_up")
        followup += numbers(record.get("follow_ups", []), "days_to_follow_up")
        event, time = None, None
        if status == "Dead":
            event, time = 1, death[0] if death else None
        elif status == "Alive":
            event, time = 0, max(followup) if followup else None
        gdc.append((record["submitter_id"], status, event, time))
    endpoints = pd.DataFrame(gdc, columns=["patient","gdc_status","gdc_event","gdc_days"])
    cohort = pd.read_csv(args.cohort, sep="\t")
    joined = cohort[["patient","score","OS","OS.time"]].merge(endpoints, on="patient", how="left",
                                                              validate="one_to_one", indicator=True)
    valid = joined.gdc_event.notna() & joined.gdc_days.notna()
    joined["event_changed"] = joined.gdc_event.ne(joined.OS).where(valid)
    joined["days_changed"] = joined.gdc_days.ne(joined["OS.time"]).where(valid)
    joined.to_csv(args.out/"endpoint_join.tsv", sep="\t", index=False, na_rep="NA")
    paired = joined[valid]
    rows, curves = [], []
    for q in (.5,.75):
        cut = paired.score.quantile(q)
        masks = [paired.score.le(cut), paired.score.gt(cut)]
        for endpoint, columns in [("TCGA-CDR", ["OS","OS.time"]), ("GDC", ["gdc_event","gdc_days"])]:
            split = [paired.loc[mask, columns].set_axis(["OS","OS.time"],axis=1) for mask in masks]
            test = logrank(*(CensoredData.right_censored(x["OS.time"], x.OS.eq(0)) for x in split))
            rows.append((endpoint,q,cut,*[len(x) for x in split],*[int(x.OS.sum()) for x in split],
                         test.statistic,test.pvalue))
            for arm, x in zip(("low","high"),split,strict=True):
                curves.append(km(x).assign(endpoint=endpoint, quantile=q, arm=arm))
    pd.DataFrame(rows,columns=["endpoint","quantile","cut","n_low","n_high","deaths_low",
                 "deaths_high","z","p"]).to_csv(args.out/"logrank.tsv",sep="\t",index=False)
    pd.concat(curves).to_csv(args.out/"km.tsv",sep="\t",index=False)
    stats = {"cdr_cohort": len(joined), "paired_endpoint": int(valid.sum()),
             "gdc_unmatched": int(joined._merge.eq("left_only").sum()),
             "event_changed": int(paired.event_changed.sum()), "days_changed": int(paired.days_changed.sum())}
    (args.out/"audit.json").write_text(json.dumps(stats, indent=2)+"\n")
    print(json.dumps(stats))


if __name__ == "__main__":
    main()
