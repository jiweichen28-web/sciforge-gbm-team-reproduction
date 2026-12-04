"""Recover the public integrated object's stored annotations via bounded HTTP reads."""
import hashlib
from pathlib import Path

import fsspec
import h5py
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
URL="https://www.gbmspace.org/download/supplementary/EDFig9b_atlas_GBO_integrated.h5ad"


def read(node):
    if isinstance(node,h5py.Dataset):
        return node.asstr()[:] if h5py.check_string_dtype(node.dtype) else node[:]
    codes=node["codes"][:]
    values=read(node["categories"])
    cat=pd.Categorical.from_codes(codes,categories=values)
    return cat


with fsspec.open(URL, "rb", block_size=1 << 20, cache_type="blockcache") as remote:
    assert remote.size == 40815560940
    with h5py.File(remote,"r") as h:
        obs=h["obs"]
        schema={k: str(obs[k].shape) if isinstance(obs[k],h5py.Dataset) else str(list(obs[k])) for k in obs}
        pd.Series(schema,name="representation").to_csv(HERE/"integrated_obs_schema.tsv",sep="\t")
        print("Public obs fields:",schema,flush=True)
        wanted=["source","study","batch_category","sample","sample_name","batch","predictions","orig.ident","time",
                "ID","engrafted","cell_line","modality","dataset","line","cell_type","annotation_coarse"]
        have=[k for k in wanted if k in obs]
        remove = [k for k in have if isinstance(obs[k],h5py.Group) and not {"codes","categories"} <= set(obs[k])]
        have = [k for k in have if k not in remove]
        print("Retrieving",have,flush=True)
        data = pd.DataFrame({k: read(obs[k]) for k in have})
        keep = have
        assert keep
        result = data.groupby(keep,dropna=False,observed=True).size().rename("n").reset_index()
        result.to_csv(HERE/"integrated_annotation_counts.tsv",sep="\t",index=False)
        print(len(data),"observations",len(result),"strata",flush=True)
