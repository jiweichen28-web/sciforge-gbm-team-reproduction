"""Regional temporal summaries and transductive clone holdout diagnostics."""
import hashlib

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.stats import spearmanr

from rebuild import AUTHOR, OUT, PUB, column, obs, write


def t01():
    rna = obs(PUB/"unpacked/snrna/GBM_space_snRNA.h5ad",
              ["cell_id","donor_id","site_id","sample","annotation_coarse","cell_status"])
    raw = pd.concat([pd.read_csv(AUTHOR/f"data/Fig5/Fig5a{i}.csv") for i in [2,3]],ignore_index=True)
    raw["patient"] = raw.Patient_Clone.str.split("_").str[0].str.upper()
    x = raw.merge(rna,left_on=["obs_names","patient"],right_on=["cell_id","donor_id"],
                  how="left",validate="many_to_one",indicator=True)
    assert x.time.between(0,1).all()
    x["state"] = np.where(x.cell_class_no_prolif.eq("AC-gliosis-hypoxia"),"gliosis_hypoxia","developmental")
    tally=x.groupby(["Patient_Clone","cell_class_no_prolif"]).size().unstack(fill_value=0)
    freq=tally.div(tally.sum(axis=1),axis=0)
    diversity=-(freq*np.log(freq.where(freq.gt(0)))).sum(axis=1)
    selected=diversity[diversity.gt(diversity.median())].index
    x["high_diversity_within_public_subset"]=x.Patient_Clone.isin(selected)
    write(x,"T01_portal_key_audit.tsv.gz")
    q=x.loc[x._merge.eq("both")].groupby(["patient","Patient_Clone","site_id","state","high_diversity_within_public_subset"]).time
    write(q.agg(n="size",median="median",mean="mean").reset_index(),"T01_public_subset_site_order.tsv")


def t02():
    section="AT15-BRA-4-FO-C2-S27"
    pairs=pd.read_csv(OUT/f"T02_{section}_module_keys.tsv.gz",sep="\t")
    data=pairs.loc[pairs.coordinate_match & pairs.in_tissue_module.eq(1) & pairs.in_tissue_portal.eq(1)].copy()
    with h5py.File(OUT/"public-selected/anndata_selected"/f"{section}.h5ad") as f:
        feature_type=column(f["var/feature_types"])
        names=column(f["var/_index"])
        idx=np.where(np.char.find(feature_type.astype(str),"Histopath")>=0)[0]
        x=f["X"]
        scores=csr_matrix((x["data"][:],x["indices"][:],x["indptr"][:]),shape=x.attrs["shape"])[:,idx].toarray()
        path=pd.DataFrame(scores,index=column(f["obs/_index"]),columns=names[idx])
    spot=data.join(path,on="_index",validate="one_to_one")
    rows=[]
    for region in path:
        valid=spot[region].between(0,1+1e-12)
        for module in [c for c in data if c.startswith("Module ")]:
            used=spot.loc[valid,[region,module]].dropna()
            rho=spearmanr(used[region],used[module]).statistic
            hi=used.loc[used[region].ge(.90),module]
            rows.append((section,region,module,len(used),rho,len(hi),hi.mean()))
    write(pd.DataFrame(rows,columns=["section","region","module","valid_points","spearman",
                                    "points_overlap_ge_0.9","mean_high_overlap"]),"T02_pathology.tsv")


if __name__ == "__main__":
    t01()
    t02()
    for f in [OUT/"T01_portal_key_audit.tsv.gz",OUT/"T02_pathology.tsv"]:
        with f.open("rb") as reader:
            print(hashlib.file_digest(reader,"sha256").hexdigest(), f.name)
