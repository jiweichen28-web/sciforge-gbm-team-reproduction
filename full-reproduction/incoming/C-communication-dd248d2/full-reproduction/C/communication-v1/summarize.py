"""Freeze L01 pathology, L02 direct UMI, and L04 author edge comparison."""
from pathlib import Path
import io
import sys
from zipfile import ZipFile

import numpy as np
import pandas as pd

D = Path(__file__).resolve().parent
C = D.parent
sys.path.insert(0, str(C))
from compare_communication import ARCHIVE, EDGE, load, member, sha

def read(path):
    return pd.read_csv(path, sep="\t")

def write(frame, name):
    frame.to_csv(D/name, sep="\t", index=False, na_rep="NA")

special = C / "special"
coverage = read(special / "L01_myeloid_coverage.tsv")
details = read(special / "L01_myeloid_pathology_sections.tsv")
patients = read(special / "L01_myeloid_pathology_patients.tsv")
assert not coverage.duplicated(["patient","section","state"]).any()
assert not details.duplicated(["patient","section","region","state"]).any()
totals = details.groupby(["patient","region","state"])[["n","abundance_sum"]].sum()
pd.testing.assert_frame_equal(totals,patients.set_index(totals.index.names)[totals.columns].sort_index())
section_denom = coverage[["patient","section","tissue_points"]].drop_duplicates()
print("L01 patients sections spots states =",section_denom.patient.nunique(),len(section_denom),
      section_denom.tissue_points.sum(),coverage.state.nunique())
ct = patients.loc[patients.region.eq("Cellular tumor")].drop(columns="region")
paired = patients.loc[patients.region.ne("Cellular tumor")].merge(
    ct,on=["patient","state"],validate="many_to_one",suffixes=("","_cellular"))
paired = paired.loc[paired.n.gt(0)&paired.n_cellular.gt(0)].copy()
paired["delta_vs_cellular"] = paired.mean_abundance-paired.mean_abundance_cellular
write(paired,"L01_pathology_paired.tsv")
summary = paired.groupby(["region","state"]).delta_vs_cellular.agg(
    patients="size",positive=lambda x:x.gt(0).sum(),negative=lambda x:x.lt(0).sum(),median_delta="median").reset_index()
write(summary,"L01_pathology_summary.tsv")

f = C / "liana-gliosis"
selected = read(C/"draft-v1/plot_input.tsv")
records = []
for donor, block in selected.groupby("donor_id"):
    stage=f/donor
    umi=read(stage/"direct_umi.tsv").set_index(["arm","state","gene"])
    assert umi.index.is_unique and umi.positive_cells.le(umi.n_cells).all()
    for edge in block.itertuples(index=False):
        for arm,state,gene,n in [("source",edge.source,edge.ligand_complex,edge.source_cells),
                                  ("target",edge.target,edge.receptor_complex,edge.target_cells)]:
            key=(arm,state,gene)
            if key in umi.index:
                row=umi.loc[key]
                assert row.n_cells==n
                count,positive=int(row.umis),int(row.positive_cells)
            else:
                count,positive=pd.NA,pd.NA
            records.append((donor,edge.edge_id,edge.source,edge.target,edge.ligand_complex,edge.receptor_complex,
                            edge.call,arm,state,gene,n,count,positive))
columns=["donor","edge_id","source","target","ligand","receptor","edge_call","arm","state","gene","n_cells","umis","positive_cells"]
direct=pd.DataFrame(records,columns=columns)
direct["positive_fraction"]=direct.positive_cells/direct.n_cells
write(direct,"L02_selected_direct_umi.tsv")

fresh, _ = load("other")
with ZipFile(ARCHIVE) as z:
    name=member(z,"other","liana_res_by_donor_id",".csv")
    published=pd.read_csv(io.BytesIO(z.read(name)))
(D/"L04_author_source.txt").write_text(f"{sha(ARCHIVE)}  {ARCHIVE}\n{name}\n")
columns=EDGE+["magnitude_rank"]
comparison=fresh[columns].merge(published[columns],on=EDGE,how="outer",validate="one_to_one",
                               indicator="membership",suffixes=("_recomputed","_published"))
comparison=comparison.sort_values(EDGE)
comparison.to_csv(D/"L04_edge_keys.tsv.gz",sep="\t",index=False,na_rep="NA",
                  compression={"method":"gzip","mtime":0})
rows=[]
for donor,g in comparison.groupby("donor_id"):
    shared=g.loc[g.membership.eq("both")]
    rho=shared.magnitude_rank_recomputed.corr(shared.magnitude_rank_published,method="spearman")
    rows.append((donor,len(shared),g.membership.eq("left_only").sum(),g.membership.eq("right_only").sum(),rho))
summary=pd.DataFrame(rows,columns=["donor","shared","only_recomputed","only_published","shared_rank_rho"])
expected=read(C/"liana-other/author_edge_comparison.tsv")
pd.testing.assert_frame_equal(summary,expected)
write(summary,"L04_donor_comparison.tsv")
stable=comparison.loc[comparison.membership.eq("both")].groupby(EDGE[1:]).magnitude_rank_recomputed.agg(["size","median"])
top=stable.loc[stable["size"].eq(7)].nsmallest(10,"median").reset_index()
write(comparison.merge(top,on=EDGE[1:],validate="many_to_one"),"L04_seven_donor_examples.tsv")
print("L04 totals",summary.iloc[:,1:4].sum().to_dict())
