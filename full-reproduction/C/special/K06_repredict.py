"""Fresh kNN label propagation using public CNV PCs and published joint seed labels."""
from pathlib import Path
import sys

import h5py
import numpy as np
import pandas as pd
from sklearn.semi_supervised import LabelSpreading

from rebuild import PUB, OUT, column, write

with h5py.File(PUB/"Fig4a_AT10_clone_prediction.h5ad") as f:
    public = pd.DataFrame({k: column(f["obs"][k]) for k in ["cell_id","joint_clone","site_id","sample"]})
    x = f["obsm/X_cnv_pca"][:]
assert np.isfinite(x).all() and public.cell_id.is_unique and len(x)==len(public)
labels = sorted(set(public.joint_clone).difference(["unmatched"]))
encoded = public.joint_clone.map({v:i for i,v in enumerate(labels)}).fillna(-1).astype(int).to_numpy()
audit=[]
for site in ["all",*sorted(public.site_id.unique())]:
    training=encoded.copy()
    if site!="all":
        training[public.site_id.eq(site)] = -1
    model = LabelSpreading(kernel="knn", n_neighbors=25, alpha=.2, max_iter=100, tol=.001, n_jobs=1)
    model.fit(x,training)
    prediction=np.array(labels)[model.transduction_]
    probability=model.label_distributions_.max(axis=1)
    audit.append((site,len(public),int(np.sum(training>=0)),model.n_iter_,int(np.sum(probability==0))))
    tab=public.assign(held_out=site,new_label=prediction,new_probability=probability,used_in_training=training>=0)
    if site!="all":
        tab=tab.loc[tab.site_id.eq(site)]
    write(tab,f"K06_reprediction_{site}.tsv.gz")
write(pd.DataFrame(audit,columns=["held_out","fit_cells","fit_seeds","iterations","zero_probability"]),"K06_reprediction_audit.tsv")
