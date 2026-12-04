"""Independently check section counts and complete publisher keys from public ZIP obs."""
import argparse
from collections import Counter, defaultdict
from hashlib import file_digest
from pathlib import Path

from anndata.io import read_elem
import numpy as np
import pandas as pd
import zarr

p=argparse.ArgumentParser()
p.add_argument("frozen",type=Path)
p.add_argument("out",type=Path)
a=p.parse_args()
cache=Path("data/cache/public_sources")
root=cache/"xenium-gbo-tables"
author=cache/"unpacked/author/GBM_space_paper-75049439e7ee24ab4c10e5a807a3cadb5bddade0/data/Fig5/Fig5d.csv"

def check(frame,name,keys):
    expected=pd.read_csv(a.frozen/name,sep="\t")
    pd.testing.assert_frame_equal(frame[expected.columns].sort_values(keys).reset_index(drop=True),
                                  expected.sort_values(keys).reset_index(drop=True),check_dtype=False,
                                  check_exact=False,rtol=1e-12,atol=1e-14)
    frame.to_csv(a.out/name,sep="\t",index=False)

manifest=pd.read_csv(root/"manifest.tsv",sep="\t")
public=pd.read_csv(cache/"GBO_published_obs.tsv.gz",sep="\t",
                   usecols=["study","batch_category","cell_id","predictions"])
public=public.loc[public.study.eq("xenium_GFP_data")]
pub={}
for batch,rows in public.groupby("batch_category"):
    prefix, ids=zip(*(v.split("#",1) for v in rows.cell_id))
    assert set(prefix)=={batch} and len(set(ids))==len(ids)
    pub[batch]=dict(zip(ids,rows.predictions))
assert len(pub)==49 and sum(map(len,pub.values()))==1236788
stats,organs,overlap=[],[],[]
positive=defaultdict(Counter)
for row in manifest.itertuples(index=False):
    path=root/row.file
    with path.open("rb") as stream:
        assert file_digest(stream,"sha256").hexdigest()==row.sha256
    batch=row.source_table.split("__")[2]
    line=row.biosample.rsplit("-",1)[1]
    with zarr.storage.ZipStore(path,mode="r") as store:
        obs=zarr.open_group(store,mode="r")["obs"]
        key,organ,flag,state=(pd.Series(read_elem(obs[k])) for k in ["cell_id","ID","engrafted","predictions"])
    assert key.notna().all() and key.is_unique and flag.notna().all() and pd.api.types.is_bool_dtype(flag)
    for name, select in [("all_table_cells",np.ones(len(key),dtype=bool)),
                         ("organoid_id_present",organ.notna()),
                         ("organoid_id_and_state_present",organ.notna()&state.notna())]:
        n,n_pos=int(np.sum(select)),int(flag[select].sum())
        stats.append((row.specimen,batch,line,row.day,name,n,n_pos,n_pos/n))
    for organ_id,indices in organ.groupby(organ,observed=True).groups.items():
        n,n_pos=len(indices),int(flag.iloc[indices].sum())
        organs.append((organ_id,n,n_pos,batch,line,row.day,n_pos/n))
    pos=flag&organ.notna()
    assert state[pos].notna().all()
    positive[f"{line}: Day {row.day} (0.25)"].update(state[pos])
    labels=pub.pop(batch)
    shared=key.isin(labels)
    agreement=state.eq(key.map(labels))&shared
    overlap.append((batch,len(labels),len(key),int(shared.sum()),int(flag.sum()),
                    int((shared&flag).sum()),int(agreement.sum())))
assert len(pub)==9
overlap.extend((batch,len(rows),0,0,0,0,0) for batch,rows in sorted(pub.items()))
sections=pd.DataFrame(stats,columns=["specimen","batch","line","day","universe","total","positive","rate"])
check(sections,"section_rates.tsv",["specimen","universe"])
check(pd.DataFrame(organs,columns=["ID","total","positive","batch","line","day","rate"]),
      "organoid_rates.tsv",["batch","ID"])
time=sections.groupby(["line","day","universe"]).agg(sections=("batch","size"),total=("total","sum"),
             positive=("positive","sum"),section_mean=("rate","mean"),section_median=("rate","median")).reset_index()
time["pooled_rate"]=time.positive/time.total
check(time,"time_rates.tsv",["line","day","universe"])
keys=pd.DataFrame(overlap,columns=["batch","integrated","raw","shared","flagged","shared_flagged","shared_label_agree"])
check(keys,"integrated_batch_overlap.tsv",["batch"])
fig=pd.read_csv(author).set_index("sample_name")
rows=[]
for sample, counts in positive.items():
    assert set(counts)<=set(fig.columns)
    den=sum(counts.values())
    assert den>0
    for label in fig.columns:
        expected=fig.loc[sample,label]
        value=counts[label]/den
        assert np.isclose(value,expected,atol=1e-15,rtol=0)
        rows.append((sample,label,counts[label],den,value,expected,value-expected))
assert len(rows)==45
out=pd.DataFrame(rows,columns=["sample_name","state","positive_cells","positive_total","recomputed","author","delta"])
out.to_csv(a.out/"fig5d_checked.tsv",sep="\t",index=False)
published=pd.read_csv(a.frozen/"fig5d_composition_comparison.tsv",sep="\t").dropna()
pd.testing.assert_series_equal(out.set_index(["sample_name","state"]).recomputed.sort_index(),
                               published.set_index(["sample_name","state"]).raw_flagged_state_fraction.sort_index(),
                               check_names=False)
print(keys.drop(columns="batch").sum().to_dict())
print("integrated-only",len(pub),sorted(pub))
print("Fig. 5d",len(out),"max abs difference",out.delta.abs().max())
