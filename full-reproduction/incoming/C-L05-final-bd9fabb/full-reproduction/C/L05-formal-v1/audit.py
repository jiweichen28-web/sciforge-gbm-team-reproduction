"""Read-only L05 final receipt audit and four-axis comparison."""
import argparse
from hashlib import file_digest,sha256
import io
import json
from pathlib import Path
import shutil
from zipfile import ZipFile

from cell2cell.tensor.factorization import _compute_norm_error
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from tensorly.cp_tensor import CPTensor
from threadpoolctl import threadpool_limits

p=argparse.ArgumentParser()
p.add_argument("out",type=Path)
a=p.parse_args()
o=a.out
o.mkdir(parents=True,exist_ok=True)
c=Path("full-reproduction/C")
src=c/"tensor-gliosis"
read=lambda p:pd.read_csv(p,sep="\t",float_precision="round_trip")
jread=lambda p:json.loads(p.read_text())

def sha(p):
    with p.open("rb") as f:return file_digest(f,"sha256").hexdigest()

def put(name,rows,cols=None):
    (rows if isinstance(rows,pd.DataFrame) else pd.DataFrame(rows,columns=cols)).to_csv(
        o/(name+".tsv"),sep="\t",index=False,na_rep="NA")

def canonical(x):
    norms=np.linalg.norm(x,axis=0)
    return np.divide(x,norms,out=np.zeros_like(x),where=norms>0),norms

def match(cos):
    left,right=linear_sum_assignment(np.nan_to_num(cos,nan=-2),maximize=True)
    return dict(zip(left,right))

def top(x,keys,n=5):
    return sorted(keys,key=lambda k:(-x[k],k))[:n]

config=jread(src/"config.json")
cfg=sha(src/"config.json")
done=jread(src/"done.json")
assert (done["search"],done["final"],done["rank"],done["config_sha"])==(300,100,5,cfg)
assert sha(src/"tensor.npz")==config["tensor_sha"] and sha(src/"axes.tsv")==config["axes_sha"]
for line in (src/"post.done").read_text().splitlines():
    h,path=line.split()
    assert sha(Path(path))==h
with np.load(src/"tensor.npz",allow_pickle=False) as z:
    tensor,mask=z["tensor"],z["mask"]
assert tuple(tensor.shape)==(7,687,4,3) and np.isin(mask,[0,1]).all() and mask.sum()==22982
assert sha256(mask.tobytes()).hexdigest()==jread(c/"L05-search-v1/input-fingerprint.json")["mask_array_sha256"]
axes=read(src/"axes.tsv")
sheets=["Contexts","Ligand-Receptor Pairs","Sender Cells","Receiver Cells"]
keys=[axes.loc[axes.axis.eq(i),"key"].tolist() for i in range(4)]
assert [len(k) for k in keys]==list(tensor.shape)
assert all(len(k)==len(set(k)) for k in keys)
assert sha(src/"search.tsv")==sha(c/"L05-search-v1/search.tsv")
sealed=read(c/"L05-search-v1/seed-keys.tsv")
assert len(sealed)==300 and set(zip(sealed["rank"],sealed.seed))=={(r,s) for r in range(1,16) for s in range(20)}
for r in sealed.itertuples():
    f=src/r.checkpoint
    assert sha(f)==r.sha256 and sha(f.with_suffix(".json"))==r.receipt_sha256
final=read(src/"final.tsv")
assert len(final)==100 and final.seed.tolist()==list(range(100))
assert len(list((src/"checkpoints/final").glob("*/*.json")))==len(list((src/"checkpoints/final").glob("*/*.npz")))==100
runs,models=[],{}
with threadpool_limits(limits=1):
    for rec in final.to_dict("records"):
        seed=rec["seed"]
        f=src/f"checkpoints/final/rank-05/{seed:03}.npz"
        rp=f.with_suffix(".json")
        assert jread(rp)==rec and rec["rank"]==5 and rec["phase"]=="final"
        assert rec["checkpoint"]==str(f.relative_to(src)) and rec["config_sha"]==cfg and sha(f)==rec["sha256"]
        with np.load(f,allow_pickle=False) as z:
            errors,weights=z["errors"],z["weights"]
            factors=[z[f"factor_{i}"] for i in range(4)]
        assert len(errors)==rec["iterations"] and all(np.isfinite(x).all() for x in [errors,weights,*factors])
        assert weights.shape==(5,) and all(x.shape==(len(k),5) and np.all(x>=0) for k,x in zip(keys,factors))
        change=abs(float(errors[-1]-errors[-2]))
        limit=len(errors)==config["iterations"]
        threshold=change<config["tolerance"]
        assert change==rec["last_error_change"] and (limit or threshold)
        label="threshold_at_limit" if limit and threshold else "iteration_limit" if limit else "threshold"
        score=float(_compute_norm_error(tensor,CPTensor((weights,factors)),mask))
        assert abs(score-rec["loss"])<1e-12
        runs.append(dict(**rec,receipt_sha256=sha(rp),previous_error=errors[-2],last_error=errors[-1],
                         reached_limit=limit,reached_threshold=threshold,stop_class=label,rechecked_loss=score))
        models[seed]=(weights,factors)
best=min(runs,key=lambda r:r["loss"])
assert all(best[k]==v for k,v in done["best"].items())
put("final-seeds",runs)
w,factors=models[best["seed"]]
order=np.argsort(w)[::-1]
reference=[x[:,order] for x in factors]
assert np.allclose(read(src/"factor_weights.tsv").weight,w[order],rtol=0,atol=1e-13)
for i,x in enumerate(reference):
    df=read(src/f"factors_axis_{i}.tsv")
    assert df.key.tolist()==keys[i] and np.allclose(df.iloc[:,1:],x,atol=1e-14,rtol=0)
    assert np.allclose(np.linalg.norm(x,axis=0),1,atol=1e-12,rtol=0)
print("search 300 verified; final 100 verified; best",best["seed"],best["loss"])

archive_line=(c/"liana-gliosis/author_reference.txt").read_text().splitlines()[0]
archive_sha,archive=archive_line.split(None,1)
assert sha(Path(archive))==archive_sha
member="GBM_CCI_analysis_files/Gliosis-VS-Gliosis/Loadings_by_donor_id_Gliosis-VS-Gliosis.xlsx"
with ZipFile(archive) as z: binary=z.read(member)
author=pd.read_excel(io.BytesIO(binary),sheet_name=None,index_col=0)
(o/"author-source.json").write_text(json.dumps(dict(archive=archive,sha256=archive_sha,member=member,
    member_sha256=sha256(binary).hexdigest(),axis_names=sheets,key_mapping="exact; no aliases",
    author_component_weights=None),indent=2)+"\n")
key_rows,norm_rows,matrices,lookups=[],[],[],[]
for i,sheet in enumerate(sheets):
    published=author[sheet]
    assert published.index.is_unique and list(published)==[f"Factor {j}" for j in range(1,6)]
    mine=pd.DataFrame(reference[i],index=keys[i],columns=range(1,6))
    common=mine.index.intersection(published.index)
    a1,n1=canonical(mine.loc[common].to_numpy())
    a2,n2=canonical(published.loc[common].to_numpy())
    cosine=np.where((n1[:,None]*n2[None,:])>0,a1.T@a2,np.nan)
    matrices.append(cosine)
    lookups.append((mine,published))
    key_rows.extend((sheet,k,k in mine.index,k in published.index) for k in mine.index.union(published.index))
    for j in range(5):
        norm_rows.append((sheet,j+1,len(common),len(mine),len(published),n1[j],n2[j],
                          np.linalg.norm(published.iloc[:,j])))
    indexed=mine.add_prefix("C_").join(published.add_prefix("Author_"),how="outer")
    put(f"axis-{i}-loadings",indexed.rename_axis("key").reset_index())
put("axis-key-coverage",key_rows,["axis","key","recomputed_present","author_present"])
put("axis-norms",norm_rows,["axis","factor","shared_keys","recomputed_keys","author_keys",
                           "recomputed_shared_norm","author_shared_norm","author_full_norm"])
m=np.stack(matrices)
assignment=match(np.nanmean(m,axis=0))
auto=read(src/"author_factor_comparison.tsv")
pairs,tops,ranks=[],[],[]
for i,(mine,pub) in enumerate(lookups):
    independent=match(m[i])
    common=mine.index.intersection(pub.index)
    for j,k in assignment.items():
        x,y=mine.iloc[:,j],pub.iloc[:,k]
        a5,b5=top(x,x.index),top(y,y.index)
        pairs.append((sheets[i],j+1,k+1,independent[j]+1,independent[j]!=k,m[i,j,k],
                      np.isfinite(m[:,j,k]).sum(),x.loc[common].corr(y.loc[common],method="spearman"),
                      len(set(a5)&set(b5))," | ".join(a5)," | ".join(b5)))
        xr=x.rank(method="min",ascending=False)
        yr=y.rank(method="min",ascending=False)
        ranks.extend((sheets[i],j+1,k+1,label,x[label],y[label],int(xr[label]),int(yr[label]))
                     for label in common)
        for label in sorted(set(a5)|set(b5)):
            tops.append((sheets[i],j+1,k+1,label,x.get(label),y.get(label),
                         a5.index(label)+1 if label in a5 else None,b5.index(label)+1 if label in b5 else None))
assert [(j+1,k+1) for j,k in assignment.items()]==list(zip(auto.recomputed,auto.published))
assert np.allclose([np.nanmean(m[:,j,k]) for j,k in assignment.items()],auto.mean_cosine,atol=1e-13,rtol=0)
put("author-matches",pairs,["axis","recomputed_factor","author_factor","axis_only_author_factor","axis_only_changes",
                          "cosine","valid_axes","rank_spearman","top5_overlap","recomputed_top","author_top"])
put("author-label-ranks",ranks,["axis","recomputed_factor","author_factor","key","recomputed_loading",
                               "author_loading","recomputed_rank_min_tie","author_rank_min_tie"])
put("author-top-labels",tops,["axis","recomputed_factor","author_factor","key","recomputed_loading",
                             "author_loading","recomputed_top_rank","author_top_rank"])
unmatched = [("key","recomputed" if has_c else "author",axis,key)
             for axis,key,has_c,has_a in key_rows if has_c != has_a]
unmatched += [("factor",side,"all",j+1)
              for side,matched in [("recomputed",set(assignment)),("author",set(assignment.values()))]
              for j in range(5) if j not in matched]
put("author-unmatched",unmatched,["kind","side","axis","key_or_factor"])
put("author-cosine-grid",[(sheets[i],j+1,k+1,m[i,j,k]) for i in range(4)
                          for j in range(5) for k in range(5)],
    ["axis","recomputed_factor","author_factor","cosine"])

auto_stability=read(src/"factor_stability.tsv").set_index("seed")
stability=[]
components=[]
edge_candidates=[("SPP1^CD44","Angiogenic TAMs","Gliosis-like"),
                 ("SPP1^CD44","Stress-response TAMs","Gliosis-like"),
                 ("SDC2^PTPRJ","Naïve T cells","AC-gliosis-like 1")]
for r in runs:
    seed=r["seed"]
    ww,ff=models[seed]
    sc=np.stack([canonical(x)[0].T@canonical(y)[0] for x,y in zip(reference,ff)])
    global_map=match(sc.mean(axis=0))
    assert abs(np.mean([sc[:,j,k].mean() for j,k in global_map.items()])-auto_stability.loc[seed,"matched_mean_cosine"])<1e-12
    for j,k in global_map.items():
        for ligand_pair,sender,receiver in edge_candidates:
            b,c1,d1=(axis.index(label) for axis,label in zip(keys[1:],(ligand_pair,sender,receiver)))
            observed=mask[:,b,c1,d1].astype(bool)
            spatial=ww[k]*ff[1][b,k]*ff[2][c1,k]*ff[3][d1,k]
            for i,donor in enumerate(keys[0]):
                components.append((seed,j+1,k+1,donor,ligand_pair,sender,receiver,ww[k],
                                   bool(observed[i]),spatial*ff[0][i,k]))
    for i in range(4):
        local=match(sc[i])
        for j,k in global_map.items():
            x=pd.Series(reference[i][:,j],index=keys[i])
            y=pd.Series(ff[i][:,k],index=keys[i])
            a5,b5=top(x,x.index),top(y,y.index)
            stability.append((seed,r["loss"],sheets[i],j+1,k+1,local[j]+1,local[j]!=k,
                 sc[i,j,k],sc[:,j,k].mean(),ww[k],np.linalg.norm(y)==0 or ww[k]==0,
                 a5[0],b5[0],a5[0]!=b5[0],len(set(a5)&set(b5))))
stab=pd.DataFrame(stability,columns=["seed","loss","axis","reference_factor","seed_component","axis_only_component",
    "axis_only_changes","cosine","mean_match_cosine","weight","zero_support","reference_top1","aligned_top1",
    "top1_changed","top5_overlap"])
put("restart-stability",stab)
put("candidate-components",components,["seed","reference_factor","seed_component","donor","lr_pair",
    "sender","receiver","component_weight","observed","reconstruction_component"])
summ=stab.groupby(["axis","reference_factor"]).agg(n=("cosine","size"),minimum=("cosine","min"),
    p05=("cosine",lambda a:a.quantile(.05)),q1=("cosine",lambda a:a.quantile(.25)),
    median=("cosine","median"),q3=("cosine",lambda a:a.quantile(.75)),maximum=("cosine","max"),
    weakest_seed=("cosine",lambda a:int(stab.loc[a.idxmin(),"seed"])),
    changed_top1=("top1_changed","sum"),changed_axis_only=("axis_only_changes","sum"),
    zero_support=("zero_support","sum")).reset_index()
put("stability-summary",summ)
put("restart-summary",stab.groupby(["seed","loss"]).agg(mean_cosine=("cosine","mean"),min_cosine=("cosine","min"),
                changed_labels=("top1_changed","sum"),changed_assignments=("axis_only_changes","sum"),
                zero_support=("zero_support","sum")).reset_index())
for name in ["config.json","axes.tsv","input-receipt.json","rank.json","done.json","final.tsv","factor_weights.tsv",
             "factor_stability.tsv","author_factor_comparison.tsv","post.done"]:
    shutil.copyfile(src/name,o/name)
shutil.copyfile(c/"L05-search-v1/input-fingerprint.json",o/"input-fingerprint.json")
