"""Separate GDC-expanded GBM and Wang-study membership survival sensitivity."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import CensoredData, logrank

from endpoint_audit import numbers
from modules import EARLY, LATE, load_expression, modules
from run import km


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    root = a.source/"cptac"
    pub = pd.read_csv(root/"verified-counts.tsv",sep="\t").set_index("file")
    assert pub.index.is_unique
    cases = json.loads((root/"cases.json").read_text())["data"]
    files = json.loads((root/"files.json").read_text())["data"]
    assert len(cases["hits"])==cases["pagination"]["total"]
    assert len(files["hits"])==files["pagination"]["total"]
    options = []
    for f in files["hits"]:
        name = f["file_id"]+".tsv"
        assert pub.loc[name,"publisher_md5"] == f["md5sum"]
        for case in f["cases"]:
            for sample in case["samples"]:
                options.append((case["submitter_id"],sample["submitter_id"],sample["sample_type"],name))
    selection = pd.DataFrame(options,columns=["patient","sample","type","file"]).drop_duplicates()
    primary = selection.query("type == 'Primary Tumor'").sort_values(["patient","sample","file"])
    primary = primary.drop_duplicates("patient")
    wang = pd.read_csv(root/"data_clinical_patient.txt",sep="\t",comment="#",keep_default_na=False)
    assert wang.PATIENT_ID.is_unique
    meta = []
    for case in cases["hits"]:
        dem = case.get("demographic",{})
        death = numbers([dem],"days_to_death")
        followup = numbers(case.get("diagnoses",[]),"days_to_last_follow_up")
        followup += numbers(case.get("follow_ups",[]),"days_to_follow_up")
        event = {"Dead":1,"Alive":0}.get(dem.get("vital_status"))
        obs = death if event==1 else followup if event==0 else []
        meta.append((case["submitter_id"], event, max(obs) if obs else None))
    cohort = pd.DataFrame(meta,columns=["patient","OS","OS.time"]).merge(
        primary[["patient","sample","file"]],on="patient",how="left",validate="one_to_one")
    cohort["wang_study_member"] = cohort.patient.isin(wang.PATIENT_ID)
    cohort["eligible"] = cohort[["OS","OS.time","file"]].notna().all(axis=1)
    cohort.to_csv(a.out/"cohort_audit.tsv",sep="\t",index=False,na_rep="NA")
    keep = cohort[cohort.eligible].copy().set_index("patient")
    assert len(keep)
    m=modules(a.source/"41586_2026_11234_MOESM5_ESM.xlsx")
    e=load_expression(root,keep.reset_index(),set().union(*(set(v) for _,v in m.values())))
    cov = []
    for id,(annotation,genes) in m.items():
        present = [g for g in dict.fromkeys(genes) if g in e.columns]
        cov.append((id,annotation,len(set(genes)),len(present)))
        keep[f"score_{id}"]=e[present].mean(axis=1)
    pd.DataFrame(cov,columns=["module","annotation","listed_unique","gdc_present"]).to_csv(
        a.out/"coverage.tsv",sep="\t",index=False)
    keep.to_csv(a.out/"scores.tsv",sep="\t")
    results, curves = [], []
    for label,g in [("GDC_expanded",keep),("Wang_members_with_GDC_data",keep[keep.wang_study_member])]:
        for early in EARLY:
            x,y=g[f"score_{early}"],g[f"score_{LATE}"]
            xq,yq=x.quantile(.75),y.quantile(.75)
            xhi,yhi=x.gt(xq),y.gt(yq)
            groups=[g[xhi&~yhi],g[yhi&~xhi]]
            stat=logrank(*(CensoredData.right_censored(z["OS.time"],z.OS.eq(0)) for z in groups))
            results.append((label,early,LATE,len(g),len(groups[0]),len(groups[1]),int((xhi&yhi).sum()),
                            int((~xhi&~yhi).sum()),stat.statistic,stat.pvalue))
            for arm,z in zip(("early","late"),groups,strict=True):
                curves.append(km(z).assign(cohort=label,early=early,late=LATE,arm=arm))
    pd.DataFrame(results,columns=["cohort","early","late","available_n","early_n","late_n",
                 "both_high","neither_high","z","p"]).to_csv(a.out/"logrank.tsv",sep="\t",index=False)
    pd.concat(curves).to_csv(a.out/"km.tsv",sep="\t",index=False)
    audit={"gdc_cases":len(cases["hits"]),"verified_star_files":len(pub),
           "primary_file_cases":len(primary),"expanded_eligible":len(keep),
           "wang_public_study_members":len(wang),"wang_members_with_eligible_gdc":int(keep.wang_study_member.sum()),
           "clinical_membership_sha256":hashlib.sha256((root/"data_clinical_patient.txt").read_bytes()).hexdigest()}
    (a.out/"audit.json").write_text(json.dumps(audit,indent=2)+"\n")
    print(json.dumps(audit))


if __name__ == "__main__":
    main()
