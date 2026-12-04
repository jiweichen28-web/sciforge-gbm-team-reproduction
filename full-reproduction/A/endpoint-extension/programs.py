"""Score frozen published gene lists in raw-UMI pseudobulk and paired Ivy regions."""
import argparse
import ast
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("cache", type=Path)
p.add_argument("--out", type=Path, required=True)
a = p.parse_args()
a.out.mkdir(parents=True, exist_ok=True)
base = Path(__file__).resolve().parents[1]
read = lambda path: pd.read_csv(path, sep="\t")
table = a.cache/"41586_2026_11234_MOESM5_ESM.xlsx"
s5 = pd.read_excel(table,sheet_name="Table S5").query("cell_status == 'Malignant'")
axes = {
    "developmental": ["OPC-like","OPC-NPC-like","NPC-neuronal-like","OPC-neuronal-like"],
    "gliosis": ["Gliosis-like","AC-gliosis-like"],
    "hypoxia": ["Hypoxic"],
}
memberships = []
for axis,states in axes.items():
    for row in s5.loc[s5.annotation_coarse.isin(states)].itertuples():
        memberships.extend(("S5",axis,row.annotation_granular,gene)
                           for gene in ast.literal_eval(row.sig_upreglated_top10))
from_s10 = read(base/"V01/table-s10/listed_genes.tsv")
for row in from_s10.loc[from_s10.module.isin([2,7,11])].itertuples():
    memberships.append(("S10",row.annotation,str(row.module),row.gene))
members = pd.DataFrame(memberships,columns=["family","program","published_group","gene"])
members.to_csv(a.out/"program_members.tsv",sep="\t",index=False)
sets = {k:set(d.gene) for k,d in members.groupby(["family","program"])}
overlap = []
for (f,x),(g,y) in combinations(sets,2):
    left,right=sets[f,x],sets[g,y]
    shared=left & right
    overlap.append((f,x,g,y,len(left),len(right),len(shared),len(shared)/len(left|right),"|".join(sorted(shared)) or "NA"))
pd.DataFrame(overlap,columns=["family_a","program_a","family_b","program_b","a_n","b_n","shared_n","jaccard","genes"]).to_csv(
    a.out/"program_overlap.tsv",sep="\t",index=False)
variants = {(f,s,"full"):v for (f,s),v in sets.items()}
for (f,s),items in sets.items():
    other = set().union(*(v for (g,t),v in sets.items() if g==f and t!=s))
    variants[f,s,"exclusive"] = items-other

bulk = base/"S02/output"
groups, genes = read(bulk/"groups.tsv"), read(bulk/"genes.tsv")
raw = np.load(bulk/"pseudobulk.npz")["counts"]
assert np.issubdtype(raw.dtype,np.integer) and raw.min()>=0
assert np.array_equal(raw.sum(axis=1),groups.umi_sum)
assert len(groups)==raw.shape[0] and len(genes)==raw.shape[1]
mal = groups.loc[groups.cell_status.eq("Malignant")]
contrast, coverage = [], []
for (family,program,variant),symbols in variants.items():
    common = sorted(set(genes.symbol) & symbols)
    assert common
    gene_counts = np.stack([raw[:,genes.loc[genes.symbol.eq(gene),"column"]].sum(axis=1) for gene in common],axis=1)
    def score(counts,total):
        return np.log1p(counts*1e6/total).mean()
    coverage.append(("snRNA",family,program,variant,len(symbols),len(common),"|".join(sorted(symbols-set(common))) or "NA"))
    for level, group_keys in [("patient",["donor_id"]),("site",["donor_id","site_id"])]:
        for name, block in mal.groupby(group_keys):
            if not isinstance(name,tuple):
                name=(name,)
            for state, arm in block.groupby("annotation_coarse"):
                ctrl = block.loc[block.annotation_coarse.ne(state)]
                if not len(ctrl): continue
                total1,total0=arm.umi_sum.sum(),ctrl.umi_sum.sum()
                assert min(total1,total0)>0
                v1,v0=(score(gene_counts[b.index].sum(axis=0),tot) for b,tot in [(arm,total1),(ctrl,total0)])
                contrast.append((level,name[0],name[-1] if level=="site" else "",state,family,program,variant,
                                 arm.n_nuclei.sum(),ctrl.n_nuclei.sum(),total1,total0,v1,v0,v1-v0))
columns=["level","patient","site","state","family","program","variant","target_n","other_n","target_umi","other_umi",
         "target_score","other_score","delta"]
result=pd.DataFrame(contrast,columns=columns)
result.to_csv(a.out/"umi_program_effects.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
result["positive"]=result.delta.gt(0)
idx=["level","state","family","program","variant"]
result.groupby(idx).delta.agg(n="size",positive=lambda v:v.gt(0).sum(),median="median").to_csv(a.out/"umi_summary.tsv",sep="\t")
same=result.query("level == 'site'").groupby(idx[1:]+["patient"]).delta.agg(sites="size",median="median").reset_index()
same.to_csv(a.out/"site_within_patient.tsv",sep="\t",index=False)

ivy=a.cache/"GSE107559_ivygap"
meta=pd.read_excel(f"{ivy}_columns-samples.xlsx").query("study == 'anatomic structures'")
expr=pd.read_csv(f"{ivy}_fpkm_table.csv.gz",index_col=0).loc[:,meta.rna_well_id.astype(str)]
ann=pd.read_csv(f"{ivy}_rows-genes.csv.gz").set_index("gene_id")
assert expr.index.is_unique and ann.index.is_unique and expr.ge(0).all().all()
# Sum duplicate symbol FPKM before transformation, explicitly retaining only exact symbols.
by_symbol=expr.groupby(ann.gene_symbol.reindex(expr.index)).sum()
paired=[]
for (family,program,variant),symbols in variants.items():
    common=sorted(set(by_symbol.index)&symbols)
    assert common
    coverage.append(("Ivy",family,program,variant,len(symbols),len(common),"|".join(sorted(symbols-set(common))) or "NA"))
    sample_score=np.log1p(by_symbol.loc[common]).mean(axis=0)
    scored=meta.assign(score=meta.rna_well_id.astype(str).map(sample_score))
    for tumor, block in scored.groupby("tumor_name"):
        ctrl=block.loc[block.structure_abbreviation.eq("CT-reference-histology")]
        if ctrl.empty: continue
        for region,arm in block.loc[block.structure_abbreviation.ne("CT-reference-histology")].groupby("structure_abbreviation"):
            paired.append((tumor,region,family,program,variant,len(arm),len(ctrl),arm.score.mean()-ctrl.score.mean()))
effects=pd.DataFrame(paired,columns=["tumor","region","family","program","variant","region_wells","control_wells","delta"])
effects.to_csv(a.out/"ivy_program_effects.tsv",sep="\t",index=False)
effects.groupby(["region","family","program","variant"]).delta.agg(
    tumors="size",positive=lambda v:v.gt(0).sum(),mean="mean",median="median").to_csv(a.out/"ivy_summary.tsv",sep="\t")
pd.DataFrame(coverage,columns=["dataset","family","program","variant","source_n","matched_n","missing"]).to_csv(
    a.out/"program_coverage.tsv",sep="\t",index=False)
print(len(result),"UMI contrasts;", effects.tumor.nunique(),"matched Ivy tumors across regions")
