"""Rebuild L05 search tables from the verified production receipts in a new directory."""
import argparse
from hashlib import file_digest, sha256
from importlib.metadata import version
import json
from pathlib import Path
import shutil

import numpy as np
import pandas as pd
from cell2cell.tensor.factorization import _compute_elbow, _compute_norm_error
from kneed import KneeLocator
from tensorly.cp_tensor import CPTensor
from threadpoolctl import threadpool_limits


def digest(path):
    with path.open("rb") as f:
        return file_digest(f,"sha256").hexdigest()


p=argparse.ArgumentParser()
p.add_argument("production",type=Path)
p.add_argument("out",type=Path)
a=p.parse_args()
a.out.mkdir(parents=True,exist_ok=True)
src=a.production
config=json.loads((src/"config.json").read_text())
rank=json.loads((src/"rank.json").read_text())
assert config["ranks"]==list(range(1,16)) and config["search_seeds"]==list(range(20))
assert config["tensor_sha"]==digest(src/"tensor.npz") and config["axes_sha"]==digest(src/"axes.tsv")
cfg_sha=digest(src/"config.json")
source=pd.read_csv(src/"search.tsv",sep="\t",float_precision="round_trip")
expected={(r,s) for r in range(1,16) for s in range(20)}
assert len(source)==300 and set(zip(source["rank"],source.seed))==expected
assert len(list((src/"checkpoints/search").glob("*/*.json")))==300
assert len(list((src/"checkpoints/search").glob("*/*.npz")))==300
with np.load(src/"tensor.npz",allow_pickle=False) as f:
    tensor,mask=f["tensor"],f["mask"]
assert list(tensor.shape)==config["shape"]==[7,687,4,3] and mask.shape==tensor.shape
assert np.isin(mask,[0,1]).all() and mask.sum()==22982
axes=pd.read_csv(src/"axes.tsv",sep="\t")
for i,dim in enumerate(tensor.shape):
    axis=axes.loc[axes.axis.eq(i)]
    assert axis["index"].tolist()==list(range(dim)) and axis.key.is_unique
assert axes.loc[axes.axis.eq(0),"key"].tolist()==config["context_order"]
rows=[]
with threadpool_limits(limits=1):
    for publication in source.to_dict("records"):
        r,s=publication["rank"],publication["seed"]
        ck=Path(f"checkpoints/search/rank-{r:02d}/{s:03d}.npz")
        rp=src/ck.with_suffix(".json")
        record=json.loads(rp.read_text())
        assert record==publication and record["phase"]=="search" and record["checkpoint"]==str(ck)
        assert record["config_sha"]==cfg_sha and record["sha256"]==digest(src/ck)
        with np.load(src/ck,allow_pickle=False) as f:
            errors,weights=f["errors"],f["weights"]
            factors=[f[f"factor_{i}"] for i in range(4)]
        assert weights.shape==(r,) and all(x.shape==(dim,r) for x,dim in zip(factors,tensor.shape))
        assert all(np.isfinite(x).all() for x in [errors,weights,*factors])
        assert len(errors)==record["iterations"] and 2<=len(errors)<=config["iterations"]
        change=abs(float(errors[-1]-errors[-2]))
        limit=len(errors)==config["iterations"]
        reached=change<config["tolerance"]
        assert (limit or reached) and change==record["last_error_change"]
        assert record["stop"]==("iteration_limit" if limit else "before_iteration_limit")
        score=float(_compute_norm_error(tensor,CPTensor((weights,factors)),mask))
        assert abs(score-record["loss"])<1e-12
        rows.append(dict(**record,receipt_sha256=digest(rp),previous_error=errors[-2],last_error=errors[-1],
                         reached_limit=limit,reached_threshold=reached,
                         stop_class="threshold_at_limit" if limit and reached else "iteration_limit" if limit else "threshold",
                         rechecked_loss=score))
seeds=pd.DataFrame(rows)
seeds.to_csv(a.out/"seed-keys.tsv",sep="\t",index=False)
group=seeds.groupby("rank").loss
stats=group.agg(n="size",mean="mean",median="median",min="min",max="max")
stats["q1"],stats["q3"]=group.quantile(.25),group.quantile(.75)
stats["iqr"]=stats.q3-stats.q1
stats.to_csv(a.out/"rank-summary.tsv",sep="\t")
kwargs=dict(S=1.,curve="convex",direction="decreasing",interp_method="interp1d")
elbow=KneeLocator(stats.index.tolist(),stats["mean"].tolist(),online=False,**kwargs).elbow
assert elbow==_compute_elbow(list(stats["mean"].items()))==rank["rank"]==5
(a.out/"kneedle.json").write_text(json.dumps(dict(rank=int(elbow),kneed=version("kneed"),
  cell2cell=version("cell2cell"),tensorly=version("tensorly"),online=False,**kwargs),indent=2)+"\n")
(a.out/"input-fingerprint.json").write_text(json.dumps(dict(config_sha256=cfg_sha,
   axes_sha256=config["axes_sha"], archive_sha256=config["tensor_sha"],shape=list(tensor.shape),
   tensor_dtype=str(tensor.dtype),mask_dtype=str(mask.dtype),observed=int(mask.sum()),entries=mask.size,
   tensor_array_sha256=sha256(tensor.tobytes(order="C")).hexdigest(),
   mask_array_sha256=sha256(mask.tobytes(order="C")).hexdigest()),indent=2)+"\n")
for name in ["search.tsv","rank.json","config.json","axes.tsv","input-receipt.json"]:
    shutil.copyfile(src/name,a.out/name)
print(seeds.stop_class.value_counts().to_dict(), "max loss difference",abs(seeds.rechecked_loss-seeds.loss).max())
