"""Fresh AT10 FO-1 scVI/GAT trial from public counts and joint seed labels."""
import hashlib
import subprocess
import json
import resource
import sys
import time
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import psutil
import scvi
import torch
import torch.nn.functional as F
from anndata.io import read_elem, sparse_dataset
from sklearn.decomposition import PCA
from sklearn.model_selection import train_test_split
from sklearn.neighbors import NearestNeighbors
from torch_geometric.data import Data

HERE=Path(__file__).resolve().parent
PUB=Path("data/cache/public_sources")
sys.path.insert(0,str(HERE/"public-method"))
from spaceTree.models import GAT2

SEED=0
SECTION="AT10-BRA-5-FO-1_2"


def blocks(raw, rows, cols=None):
    values=sparse_dataset(raw)
    out=values[rows].tocsr()
    if cols is not None:
        out=out[:,cols]
    assert np.isfinite(out.data).all() and np.all(out.data==np.floor(out.data)) and out.min() >= 0
    return out


def input_data():
    with h5py.File(PUB/"Fig4a_AT10_clone_prediction.h5ad") as source:
        obs=read_elem(source["obs"])
        fields=["site_id","joint_clone","predicted_probability"]
        rna=obs[fields].copy()
        rna.index=obs.index.astype(str)
        mask=rna.site_id.eq("AT10-BRA-5-FO-1") & rna.predicted_probability.gt(.9) & rna.joint_clone.ne("unmatched")
        var=read_elem(source["raw/var"])
        x=blocks(source["raw/X"],np.flatnonzero(mask))
    rna=ad.AnnData(x,obs=rna.loc[mask],var=var)
    rna.var_names_make_unique()
    p=HERE.parent/"special/public-selected/anndata_selected"/f"{SECTION}.h5ad"
    with h5py.File(p) as source:
        obs=read_elem(source["obs"])
        var=read_elem(source["var"])
        gene=var.feature_types.eq("Gene Expression").to_numpy()
        spots=ad.AnnData(blocks(source["X"],np.arange(len(obs)),gene),obs=obs,var=var.loc[gene])
    spots.var_names_make_unique()
    spots=spots[np.asarray(spots.X.sum(axis=1)).ravel()>=2000]
    spots=spots[:,np.asarray(spots.X.getnnz(axis=0)).ravel()>=10].copy()
    rna.obs=rna.obs[["joint_clone"]].rename(columns={"joint_clone":"clone"}).astype(str)
    rna.obs["label"]=np.where(rna.obs.clone.eq("diploid"),"diploid","nondiploid")
    spots.obs=spots.obs[["array_row","array_col"]].copy()
    data=ad.concat({"scRNA":rna,"visium":spots},label="source",join="inner")
    assert data.obs_names.is_unique
    print("Input:",rna.shape,spots.shape,data.shape,flush=True)
    data.write_h5ad(HERE/"public_counts.h5ad",compression="gzip")
    return data


def edges(data, latent):
    n=data.obs.source.eq("scRNA").sum()
    rows=[]
    for query, name in [(np.arange(n),"sc2sc"),(np.arange(n,data.n_obs),"sc2vis")]:
        knn=NearestNeighbors(n_neighbors=10,n_jobs=1).fit(latent[:n])
        dist, neighbors=knn.kneighbors(latent[query])
        weights=1/np.maximum(dist,1e-6)
        weights/=weights.sum(axis=1,keepdims=True)
        rows.extend((int(s),int(t),float(w),name) for t, sources, ws in zip(query,neighbors,weights)
                    for s,w in zip(sources,ws))
    path=HERE.parent/"special/public-selected/anndata_selected"/f"{SECTION}.h5ad"
    with h5py.File(path) as source:
        original=read_elem(source["obs"])
    assert original.index.is_unique
    xy=original.loc[data.obs_names[n:],["array_row","array_col"]].to_numpy(dtype=float)
    assert np.isfinite(xy).all()
    neighbors=NearestNeighbors(radius=2,metric="chebyshev").fit(xy).radius_neighbors(xy,return_distance=False)
    for i, nn in enumerate(neighbors):
        for j in nn:
            if i!=j:
                rows.append((int(n+j),int(n+i),1.0 if max(abs(xy[i]-xy[j]))<=1 else .5,"vis2grid"))
    return pd.DataFrame(rows,columns=["source","target","weight","kind"])


def fit(data):
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.manual_seed(SEED)
    np.random.seed(SEED)
    scvi.settings.seed=SEED
    if (HERE/"scvi8.sha256").is_file():
        subprocess.run(["shasum", "-a", "256", "-c", str(HERE/"scvi8.sha256")], check=True)
        table=pd.read_csv(HERE/"latent.tsv", sep="\t", index_col=0)
        assert table.index.equals(data.obs_names) and table.shape == (data.n_obs,30)
        x_scvi=table.to_numpy()
        print("Verified scVI 8 checkpoint and latent; resuming at graph construction.", flush=True)
    else:
        scvi.model.SCVI.setup_anndata(data,batch_key="source")
        model=scvi.model.SCVI(data,n_layers=2,n_latent=30)
        model.train(max_epochs=8,accelerator="cpu",devices=1,enable_progress_bar=False)
        model.save(HERE/"scvi-checkpoint",overwrite=True)
        x_scvi=model.get_latent_representation()
        pd.DataFrame(x_scvi,index=data.obs_names).to_csv(HERE/"latent.tsv",sep="\t",index_label="id")
    latent=PCA(n_components=2,random_state=SEED).fit_transform(x_scvi)
    df=edges(data,latent)
    df.to_csv(HERE/"graph.tsv.gz",sep="\t",index=False)
    n=int(data.obs.source.eq("scRNA").sum())
    assert data.obs.source.iloc[:n].eq("scRNA").all() and data.obs.source.iloc[n:].eq("visium").all()
    with h5py.File(PUB/"Fig4a_AT10_clone_prediction.h5ad") as source:
        seed_obs=read_elem(source["obs"])
    assert seed_obs.index.is_unique
    seed_labels=seed_obs.loc[data.obs_names[:n],"joint_clone"]
    assert not seed_labels.isna().any() and seed_labels.ne("unmatched").all()
    y, labels=pd.factorize(seed_labels)
    assert (y>=0).all()
    train, test=train_test_split(np.arange(n),test_size=.25,random_state=SEED,stratify=y)
    node_data=Data(x=torch.tensor(latent,dtype=torch.float32),
        edge_index=torch.tensor(df[["source","target"]].to_numpy().T,dtype=torch.long),
        edge_attr=torch.tensor(df.weight.to_numpy()[:,None],dtype=torch.float32))
    model=GAT2(num_classes_clone=len(labels)+1,num_classes_type=3,heads=2,dim_h=16,map_enteties="clone")
    opt=torch.optim.Adam(model.parameters(),lr=.01)
    weight=torch.tensor(np.bincount(y[train])**(-.5),dtype=torch.float32)
    encoded=torch.tensor(y,dtype=torch.long)
    history=[]
    for epoch in range(1,31):
        model.train()
        opt.zero_grad()
        log_prob,*_=model(node_data)
        loss=F.nll_loss(log_prob[train],encoded[train],weight=weight)
        loss.backward()
        opt.step()
        model.eval()
        with torch.no_grad():
            logits,*_=model(node_data)
            accuracy=float((logits[test].argmax(dim=1)==encoded[test]).float().mean())
            val=float(F.nll_loss(logits[test],encoded[test]))
        history.append([epoch,float(loss.detach()),val,accuracy])
        print("GAT",epoch,"train",history[-1][1],"held-out loss",val,"accuracy",accuracy,flush=True)
    pd.DataFrame(history,columns=["epoch","train_loss","holdout_loss","holdout_accuracy"]).to_csv(HERE/"epochs.tsv",sep="\t",index=False)
    torch.save(model.state_dict(),HERE/"gat-checkpoint.pt")
    heldout=pd.DataFrame(dict(cell_id=data.obs_names[test], known=labels[y[test]],
        predicted=labels[logits[test].argmax(1).numpy()]))
    heldout.to_csv(HERE/"heldout.tsv",sep="\t",index=False)
    pd.DataFrame(logits[n:].exp().numpy(),index=data.obs_names[n:],columns=labels).to_csv(
        HERE/"spot_predictions.tsv",sep="\t",index_label="spot_id")
    (HERE/"done.json").write_text(json.dumps(dict(section=SECTION,seed=SEED,scvi_epochs=8,gat_epochs=30,
        rna=n,spots=data.n_obs-n,genes=data.n_vars,edges=len(df),labels=labels.tolist(),
        max_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),indent=2)+"\n")


if __name__=="__main__":
    if (HERE/"done.json").is_file():
        sys.exit(0)
    counts=HERE/"public_counts.h5ad"
    data=ad.read_h5ad(counts) if counts.is_file() else input_data()
    assert set(data.obs.source)=={"scRNA","visium"} and data.obs_names.is_unique
    while (HERE.parent / "pause-trials").exists() or psutil.virtual_memory().available < 3 * 1024**3:
        print("Waiting for host headroom before scVI",flush=True)
        time.sleep(30)
    fit(data)
