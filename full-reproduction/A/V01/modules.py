"""TCGA-CDR survival sensitivity using Table S10 shared genes."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy.stats import CensoredData, logrank

from run import km

LATE = 2
EARLY = (11, 7)


def modules(path):
    book = load_workbook(path, read_only=True, data_only=True)
    rows = book["Table S10"].values
    assert next(rows)[:3] == ("MetaModule", "annotation", "Shared Genes")
    result = {}
    for row in rows:
        if row[0] is None:
            continue
        mid = int(row[0])
        assert mid not in result
        listed = [s.strip() for s in row[2].split(",")]
        assert all(listed)
        result[mid] = row[1], listed
    book.close()
    assert result[LATE][0] == "Gliosis-hypoxia"
    assert [result[i][0] for i in EARLY] == ["OPC-like","NPC-OPC-like 1"]
    return result


def load_expression(src, cohort, required):
    manifest = pd.read_csv(src/"verified-counts.tsv", sep="\t").set_index("file")
    assert manifest.index.is_unique
    records, coverage = [], []
    for row in cohort.itertuples():
        file = src/"counts"/row.file
        with file.open("rb") as f:
            assert hashlib.file_digest(f,"sha256").hexdigest() == manifest.loc[row.file,"sha256"]
        counts = pd.read_csv(file,sep="\t",skiprows=1,usecols=["gene_id","gene_name","unstranded"])
        counts = counts[counts.gene_id.str.startswith("ENSG")]
        assert counts.gene_id.is_unique and counts.unstranded.ge(0).all()
        total = counts.unstranded.sum()
        assert total>0
        v = counts[counts.gene_name.isin(required)].groupby("gene_name").unstranded.sum()
        records.append(np.log1p(1e4*v/total).rename(row.patient))
        coverage.append(set(v.index))
    assert all(keys==coverage[0] for keys in coverage), "STAR gene coverage differs across input files"
    return pd.DataFrame(records).rename_axis("patient")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("cohort", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    m = modules(a.source/"41586_2026_11234_MOESM5_ESM.xlsx")
    cohort = pd.read_csv(a.cohort,sep="\t",usecols=["patient","file","OS","OS.time"])
    assert cohort.patient.is_unique
    e = load_expression(a.source/"tcga",cohort,set().union(*(set(v) for _,v in m.values())))
    markers, covers, scores = [], [], {}
    for k,(label,listed) in m.items():
        unique = list(dict.fromkeys(listed))
        present = [g for g in unique if g in e.columns]
        assert present
        expressed = int(e[present].gt(0).any(axis=0).sum())
        covers.append((k,label,len(listed),len(unique),len(present),expressed,len(unique)-len(present)))
        markers.extend((k,label,idx,g,g in e.columns) for idx,g in enumerate(listed,1))
        scores["shared_all",k] = e[present].mean(axis=1)
        # Positional prefix sensitivity only. No top-200 ranking is assumed.
        prefix = [g for g in dict.fromkeys(listed[:200]) if g in e.columns]
        scores["listed_first_200",k] = e[prefix].mean(axis=1)
    pd.DataFrame(markers,columns=["module","annotation","listed_position","gene","gdc_present"]).to_csv(
        a.out/"listed_genes.tsv",sep="\t",index=False)
    pd.DataFrame(covers,columns=["module","annotation","listed_n","unique_n","gdc_present",
                                 "nonzero_any_case","missing_n"]).to_csv(a.out/"coverage.tsv",sep="\t",index=False)
    joined = cohort.set_index("patient")
    for (variant,k), score in scores.items():
        joined[f"{variant}_{k}"] = score
    joined.to_csv(a.out/"scores.tsv",sep="\t")
    results, curves, memberships = [], [], []
    for variant in ("shared_all","listed_first_200"):
        late = joined[f"{variant}_{LATE}"]
        late_cut = late.quantile(.75)
        for k in EARLY:
            early = joined[f"{variant}_{k}"]
            early_cut = early.quantile(.75)
            # Single-module enrichment only excludes double-positive cases.
            hi_e, hi_l = early.gt(early_cut), late.gt(late_cut)
            for rule, m1, m2 in [("exclusive_q75", hi_e & ~hi_l, hi_l & ~hi_e),
                                  ("q75_then_raw_score_winner", hi_e & (~hi_l | early.gt(late)),
                                   hi_l & (~hi_e | late.gt(early)))]:
                assert not (m1&m2).any()
                pair = [joined.loc[s,["OS","OS.time"]] for s in (m1,m2)]
                test = logrank(*(CensoredData.right_censored(g["OS.time"],g.OS.eq(0)) for g in pair))
                results.append((variant,rule,k,LATE,len(joined),early_cut,late_cut,int((hi_e&hi_l).sum()),
                                int((~hi_e&~hi_l).sum()),len(pair[0]),len(pair[1]),
                                int(pair[0].OS.sum()),int(pair[1].OS.sum()),test.statistic,test.pvalue))
                for arm,g in zip(("early","late"),pair,strict=True):
                    curves.append(km(g).assign(variant=variant,rule=rule,early=k,late=LATE,arm=arm))
                memberships.append(pd.DataFrame({"patient":joined.index,"variant":variant,
                                    "rule":rule,"early":k,"late":LATE,
                                    "arm":np.select([m1,m2],["early","late"],default="excluded")}))
    pd.DataFrame(results,columns=["variant","rule","early","late","matching_n","early_q75","late_q75",
                                  "both_high","neither_high","n_early","n_late","events_early",
                                  "events_late","z","p"]).to_csv(a.out/"logrank.tsv",sep="\t",index=False)
    pd.concat(curves).to_csv(a.out/"km.tsv",sep="\t",index=False)
    pd.concat(memberships).to_csv(a.out/"memberships.tsv",sep="\t",index=False)
    print(f"{len(m)} modules, {len(cohort)} TCGA patients, {len(e.columns)} represented genes, {len(results)} tests")


if __name__ == "__main__":
    main()
