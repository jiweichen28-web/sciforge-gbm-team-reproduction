"""Prepare small plotting inputs from sealed tables. Run from the repository root."""
import argparse
from pathlib import Path
from shutil import copyfile

import numpy as np
import pandas as pd

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("output",type=Path)
out=parser.parse_args().output
out.mkdir()
C=Path("full-reproduction/C")
F=C/"figures-v1"
R=Path("roles/C/review")
L=C/"L05-formal-v1"

def read(path):
    return pd.read_csv(path,sep="\t")

def save(table,name):
    table.to_csv(out/f"{name}.tsv",sep="\t",index=False,na_rep="NA")

for name in ["axis-0-loadings","axis-1-loadings","axis-2-loadings","axis-3-loadings",
             "author-matches","axis-key-coverage","factor_weights"]:
    copyfile(L/f"{name}.tsv",out/f"l05-{name}.tsv")

umi=read(C/"communication-v1/L02_selected_direct_umi.tsv").query("ligand=='SPP1' and receptor=='CD44'")
assert len(umi)==28 and umi.donor.nunique()==7 and umi.groupby(["edge_id","arm"]).size().eq(7).all()
assert umi.edge_call.eq("emitted").all() and umi.positive_cells.le(umi.n_cells).all()
save(umi,"l02-spp1-cd44")

state=read(F/"gbo_state_input.tsv").query("gfp=='All' and ratio==0.05")
assert state.specimen.nunique()==40 and not state.duplicated(["specimen","state"]).any()
save(state,"g04-main")
markers=read(F/"gbo_marker_input.tsv")
assert markers.specimen.nunique()==16
save(markers,"g05-sensitivity")

roi=read(C/"special/K05_roi_correlations.tsv")
assert len(roi)==14 and roi.n_shared_roi.eq(34).all()
save(roi,"k05-roi")

clone=read(Path("roles/C/tables/clone_composition.tsv")).query(
    "probability_gt==0.90 and site!='all' and selection=='joint_seed' and level=='coarse'")
assert not clone.duplicated(["site","clone","state"]).any()
denom=clone.groupby(["site","clone"]).agg(n=("n","sum"),den=("clone_n","first"),fraction=("fraction","sum"))
assert denom.n.eq(denom.den).all() and np.allclose(denom.fraction,denom.den.gt(0),atol=1e-8)
assert denom.den.eq(0).sum()==2
save(clone,"k01-same-site")

latent=read(F/"t01_unique_nuclear_site.tsv")
keys=["patient","Patient_Clone","site_id","high_diversity_within_public_subset"]
paired=latent.pivot(index=keys,columns="state",values=["median","n"]).dropna()
paired.columns=[f"{stat}_{state}" for stat,state in paired.columns]
paired=paired.reset_index()
counts=["n_developmental","n_gliosis_hypoxia"]
paired[counts]=paired[counts].astype(int)
paired["delta"]=paired.median_gliosis_hypoxia-paired.median_developmental
assert len(paired)==90 and paired.delta.gt(0).sum()==87
exceptions=read(C/"figures-v2/t01-exception-keys.tsv")
check=paired.loc[paired.delta.lt(0)].merge(exceptions,on=keys,validate="one_to_one")
assert len(check)==3 and np.allclose(check.delta_x,check.delta_y,atol=1e-14,rtol=0)
save(paired,"t01-paired-strata")

b=read(R/"patient_equal_reconciliation.tsv").query("threshold==0.90 and rule=='exclusive' and minimum==20").copy()
assert len(b)==6 and b.query("scope=='all_sections'").patient_n.eq(1).all()
b["delta_percentage_points"]=100*b.patient_equal_ratio_delta
save(b,"bc-palisade-patient-equal")
p=read(R/"patient_reconciliation.tsv").query("threshold==0.90 and rule=='exclusive' and minimum==20")
s=read(R/"section_reconciliation.tsv").query("threshold==0.90 and rule=='exclusive'")
save(p,"bc-palisade-patients")
save(s,"bc-palisade-sections")
