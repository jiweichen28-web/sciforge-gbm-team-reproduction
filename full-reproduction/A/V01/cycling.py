"""Separate Table S10 Cycling–Gliosis-hypoxia sensitivity in three cohorts."""
import argparse
from pathlib import Path

import pandas as pd
from scipy.stats import CensoredData, logrank

from run import km


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("tcga", type=Path)
    p.add_argument("cptac", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(exist_ok=True, parents=True)
    tcga = pd.read_csv(a.tcga, sep="\t").rename(
        columns={"shared_all_0": "score_0", "shared_all_2": "score_2"})
    cptac = pd.read_csv(a.cptac, sep="\t")
    cohorts = {"TCGA-CDR": tcga, "CPTAC GDC expanded": cptac,
               "Wang members with GDC data": cptac[cptac.wang_study_member]}
    curves, rows = [], []
    for name, frame in cohorts.items():
        cycling, late = frame.score_0, frame.score_2
        q0, q2 = cycling.quantile(.75), late.quantile(.75)
        hi0, hi2 = cycling.gt(q0), late.gt(q2)
        included = [frame[hi0&~hi2], frame[hi2&~hi0]]
        test = logrank(*(CensoredData.right_censored(x["OS.time"],x.OS.eq(0)) for x in included))
        rows.append((name,len(frame),q0,q2,*[len(x) for x in included],int((hi0&hi2).sum()),
                     int((~hi0&~hi2).sum()),*[int(x.OS.sum()) for x in included],
                     test.statistic,test.pvalue))
        for arm, group in zip(("Cycling","Gliosis-hypoxia"),included,strict=True):
            curves.append(km(group).assign(cohort=name,arm=arm))
    out = pd.DataFrame(rows,columns=["cohort","n","cycling_q75","gliosis_q75","cycling_n","gliosis_n",
                       "both_high","neither_high","cycling_events","gliosis_events","z","p"])
    assert out.n.eq(out[["cycling_n","gliosis_n","both_high","neither_high"]].sum(axis=1)).all()
    out.to_csv(a.out/"logrank.tsv",sep="\t",index=False)
    pd.concat(curves).to_csv(a.out/"km.tsv",sep="\t",index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
