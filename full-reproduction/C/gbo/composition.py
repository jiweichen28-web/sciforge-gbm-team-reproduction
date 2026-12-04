"""Summarize deposited integrated GBO/Parse per-cell annotations."""
from pathlib import Path
import pandas as pd

ROOT=Path(__file__).resolve().parent
t=pd.read_csv(ROOT/"integrated_annotation_counts.tsv",sep="\t")
assert t.n.sum()==2346252 and set(t.study)=={"GBM-space","parse_data","xenium_GFP_data"}
gbo=t.loc[t.study.eq("xenium_GFP_data")].copy()
gbo["line"]=gbo.sample_name.str.extract(r"^(E\d+)")
gbo["day"]=pd.to_numeric(gbo.sample_name.str.extract(r"Day (\d+)")[0],errors="coerce")
gbo["moi"]=gbo.sample_name.str.extract(r"\(([^)]+)\)")
gbo["denominator"]=gbo.groupby(["sample_name","batch_category"],dropna=False).n.transform("sum")
gbo["fraction"]=gbo.n/gbo.denominator
gbo.to_csv(ROOT/"G01_gfp_selected_composition.tsv",sep="\t",index=False)
baseline=t.loc[t.study.eq("parse_data")&t.sample_name.isin(["E25 baseline","E30 baseine"])].copy()
baseline["line"]=baseline.sample_name.str.slice(0,3)
baseline["day"]=0
baseline["denominator"]=baseline.groupby(["line","batch_category"],dropna=False).n.transform("sum")
baseline["fraction"]=baseline.n/baseline.denominator
baseline.to_csv(ROOT/"G02_day0_composition.tsv",sep="\t",index=False)
print("Published GFP dataset observations",gbo.n.sum(),"assigned state",gbo.loc[gbo.predictions.notna(),"n"].sum())
print("Day0 counts by line:",baseline.groupby("line").n.sum().to_dict())
