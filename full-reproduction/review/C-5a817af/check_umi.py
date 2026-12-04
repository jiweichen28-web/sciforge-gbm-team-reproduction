"""Read the frozen integer pseudobulk and independently rebuild S5 and S12 evidence."""
import argparse
import ast
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

p=argparse.ArgumentParser()
p.add_argument("a",type=Path)
p.add_argument("out",type=Path)
args=p.parse_args()
bulk=args.a/"S02/output"
frozen=args.a/"endpoint-extension"
read=lambda p:pd.read_csv(p,sep="\t")
workbook=Path("data/cache/public_sources/41586_2026_11234_MOESM5_ESM.xlsx")
s5=pd.read_excel(workbook,sheet_name="Table S5")
mapping={"OPC-like":"developmental","OPC-NPC-like":"developmental","NPC-neuronal-like":"developmental",
         "OPC-neuronal-like":"developmental","Gliosis-like":"gliosis","AC-gliosis-like":"gliosis","Hypoxic":"hypoxia"}
rows=[]
for r in s5.loc[s5.cell_status.eq("Malignant")].itertuples():
    if r.annotation_coarse in mapping:
        rows.extend((mapping[r.annotation_coarse],r.annotation_granular,g)
                    for g in ast.literal_eval(r.sig_upreglated_top10))
members=pd.DataFrame(rows,columns=["program","published_group","gene"])
saved=read(frozen/"program_members.tsv").query("family=='S5'")[members.columns]
assert sorted(members.itertuples(index=False,name=None))==sorted(saved.itertuples(index=False,name=None))
sets={k:set(g.gene) for k,g in members.groupby("program")}
overlap=[]
for (a,x),(b,y) in combinations(sets.items(),2):
    overlap.append((a,b,len(x),len(y),len(x&y),len(x&y)/len(x|y),"|".join(sorted(x&y))))
table=pd.DataFrame(overlap,columns=["program_a","program_b","a_n","b_n","shared_n","jaccard","genes"])
expected=read(frozen/"program_overlap.tsv").query("family_a=='S5' and family_b=='S5'")
pd.testing.assert_frame_equal(table,expected[table.columns].fillna({"genes":""}).reset_index(drop=True))
table.to_csv(args.out/"s5_overlap.tsv",sep="\t",index=False)
groups=read(bulk/"groups.tsv")
genes=read(bulk/"genes.tsv")
with np.load(bulk/"pseudobulk.npz",allow_pickle=False) as f:
    x=f["counts"]
assert x.dtype.kind in "iu" and x.min()>=0 and x.shape==(len(groups),len(genes))
assert groups.row.tolist()==list(range(x.shape[0])) and genes.column.tolist()==list(range(x.shape[1]))
assert np.array_equal(x.sum(axis=1,dtype=np.int64),groups.umi_sum)
m=groups.loc[groups.cell_status.eq("Malignant")]
markers=set(read(args.a/"S12/output/site_marker_effects.tsv").gene)
variants={(k,tag):symbols if tag=="full" else symbols-set().union(*(s for kk,s in sets.items() if kk!=k))
          for k,symbols in sets.items() for tag in ["full","exclusive"]}
cols={g:genes.loc[genes.symbol.eq(g),"column"].to_numpy()
      for g in set().union(*sets.values(),markers)}
assert all(len(c) for c in cols.values())
print("S02",x.shape,x.dtype,"total UMI",x.sum(dtype=np.int64),"malignant nuclei",m.n_nuclei.sum())
pseudobulk=pd.DataFrame({g:x[:,idx].sum(axis=1,dtype=np.int64) for g,idx in cols.items()})
effects,direct=[],[]
for level, dims in [("patient",["donor_id"]),("site",["donor_id","site_id"])]:
    for key,block in m.groupby(dims):
        patient=key[0]
        site=key[1] if level=="site" else ""
        for state in block.annotation_coarse.unique():
            target=block.loc[block.annotation_coarse.eq(state)]
            other=block.loc[block.annotation_coarse.ne(state)]
            if other.empty:
                continue
            n1,n0=target.n_nuclei.sum(),other.n_nuclei.sum()
            u1,u0=target.umi_sum.sum(),other.umi_sum.sum()
            b1,b0=pseudobulk.loc[target.row].sum(),pseudobulk.loc[other.row].sum()
            for (program,variant),symbols in variants.items():
                scores=[np.log1p(b[sorted(symbols)]*1e6/u).mean() for b,u in [(b1,u1),(b0,u0)]]
                effects.append((level,patient,site,state,"S5",program,variant,n1,n0,u1,u0,*scores,scores[0]-scores[1]))
            if level=="site":
                for gene in sorted(markers):
                    direct.append((patient,site,state,gene,n1,n0,b1[gene],b0[gene],u1,u0,
                                   (b1[gene]/u1-b0[gene]/u0)*1e6))
f=read(frozen/"umi_program_effects.tsv.gz").query("family=='S5'").fillna({"site":""})
rebuilt=pd.DataFrame(effects,columns=f.columns)
for actual,expected,keys in [(rebuilt,f,list(f.columns[:7])),
    (pd.DataFrame(direct,columns=read(args.a/"S12/output/site_marker_effects.tsv").columns),
     read(args.a/"S12/output/site_marker_effects.tsv"),["patient","site","state","gene"])]:
    actual=actual.sort_values(keys).reset_index(drop=True)
    expected=expected.sort_values(keys).reset_index(drop=True)
    pd.testing.assert_frame_equal(actual,expected,check_exact=False,rtol=1e-11,atol=1e-12)
    print("recomputed rows",len(actual),"max abs delta difference",abs(actual.iloc[:,-1]-expected.iloc[:,-1]).max())
    if "gene" in keys:
        actual.to_csv(args.out/"s12_direct_checked.tsv",sep="\t",index=False)
idx=["level","state","program","variant"]
summary=rebuilt.groupby(idx).delta.agg(n="size",positive=lambda x:x.gt(0).sum(),median="median").reset_index()
summary.to_csv(args.out/"s5_checked_summary.tsv",sep="\t",index=False)
examples=rebuilt.query("level=='site' and state=='AC-gliosis-like' and program=='hypoxia'").pivot(
     index=["patient","site","target_n","other_n","target_umi","other_umi"],columns="variant",values="delta").reset_index()
examples.to_csv(args.out/"s5_ac_gliosis_hypoxia_sites.tsv",sep="\t",index=False)
