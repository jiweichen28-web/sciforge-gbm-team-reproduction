"""Three-input scANVI smoke reconstruction from public UMI and atlas labels."""
import json
import resource
import time
from pathlib import Path

import anndata as ad
import fsspec
import h5py
import numpy as np
import pandas as pd
import psutil
import scvi
import torch
from scipy import sparse

HERE=Path(__file__).resolve().parent
OUT=HERE/"scanvi-trial"
URL="https://www.gbmspace.org/download/supplementary/EDFig9b_atlas_GBO_integrated.h5ad"
SEED=0


def simple_cat(node):
    return pd.Categorical.from_codes(node["codes"][:],node["categories"].asstr()[:])


def prepare():
    with fsspec.open(URL,"rb",block_size=2**20,cache_type="blockcache",
                     cache_options={"maxblocks":32}) as remote:
        with h5py.File(remote) as h:
            assert remote.size==40815560940
            obs=pd.DataFrame({k:simple_cat(h["obs"][k]) for k in ("study","predictions","sample_name")})
            ref=obs.loc[obs.study.eq("GBM-space") & obs.predictions.notna()]
            ref=ref.groupby("predictions",observed=True).head(12)
            query=obs.loc[obs.study.isin(["parse_data","xenium_GFP_data"]) & obs.predictions.notna()]
            query=query.groupby(["study","sample_name","predictions"],observed=True).head(3)
            chosen=pd.concat([ref,query]).sort_index()
            rows=chosen.index.to_numpy()
            chosen["source_row"]=rows
            chosen.index=obs.index[rows].astype(str)
            chosen["learn_label"]=np.where(chosen.study.eq("GBM-space"),chosen.predictions.astype(str),"unlabeled")
            var=h["var/_index"].asstr()[:]
            layer=h["layers/counts"]
            chunk=0
            ptr=layer["indptr"][:]
            blocks=[]
            print("Fetch cohort",chosen.groupby("study",observed=True).size().to_dict(),flush=True)
            for row in rows:
                a,b=ptr[row:row+2]
                values=layer["data"][a:b]
                ids=layer["indices"][a:b]
                assert np.all(np.isfinite(values)&(values>=0)&(values==np.floor(values)))
                blocks.append(sparse.csr_matrix((values,ids,[0,len(ids)]),shape=(1,len(var))))
                chunk+=1
                if chunk%100==0:
                    print("Rows",chunk,"of",len(rows),flush=True)
    data=ad.AnnData(sparse.vstack(blocks,format="csr"),obs=chosen,var=pd.DataFrame(index=var))
    data.var_names_make_unique()
    temp=OUT/"counts.tmp.h5ad"
    data.write_h5ad(temp,compression="gzip")
    temp.replace(OUT/"counts.h5ad")
    return data


if __name__=="__main__":
    OUT.mkdir(exist_ok=True)
    if (OUT/"done.json").is_file():
        raise SystemExit(0)
    data=ad.read_h5ad(OUT/"counts.h5ad") if (OUT/"counts.h5ad").exists() else prepare()
    while (HERE.parent / "pause-trials").exists() or psutil.virtual_memory().available < 3 * 1024**3:
        print("Waiting for host headroom before scANVI",flush=True)
        time.sleep(30)
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    scvi.settings.seed=SEED
    scvi.model.SCVI.setup_anndata(data,batch_key="study",labels_key="learn_label")
    base=scvi.model.SCVI(data,n_layers=2,n_latent=20)
    base.train(max_epochs=2,accelerator="cpu",devices=1,enable_progress_bar=False)
    model=scvi.model.SCANVI.from_scvi_model(base,unlabeled_category="unlabeled")
    model.train(max_epochs=2,accelerator="cpu",devices=1,enable_progress_bar=False)
    model.save(OUT/"checkpoint",overwrite=True)
    result=data.obs.assign(new_prediction=model.predict(data))
    result.to_csv(OUT/"predictions.tsv",sep="\t",index_label="public_row_key")
    (OUT/"done.json").write_text(json.dumps(dict(seed=SEED,reference_cap_per_state=12,
        query_cap_per_study_sample_state=3,epochs={"scvi":2,"scanvi":2},
        cohort=result.groupby("study",observed=True).size().to_dict(),
        rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),indent=2)+"\n")
