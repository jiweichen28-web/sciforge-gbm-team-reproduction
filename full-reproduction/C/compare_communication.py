"""Post-run reference comparisons and molecular support on newly extracted UMI."""
import argparse
import io
from pathlib import Path
from zipfile import ZipFile

import anndata as ad
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import spearmanr

from run_liana import AUTH, DONORS, GROUP, ROOT, sha
from run_tensor import load

ARCHIVE=AUTH.parents[2]/"data/EDFig10/GBM_CCI_analysis_files.zip"
EDGE=["donor_id","source","target","ligand_complex","receptor_complex"]


def member(zip_file, route, prefix, suffix):
    candidates=[n for n in zip_file.namelist() if n.startswith("GBM_CCI_analysis_files/")
                and ("/Gliosis-VS-Gliosis/" in n)==(route=="gliosis")
                and Path(n).name.startswith(prefix) and n.endswith(suffix)]
    result,=candidates
    return result


def edge_audit(route):
    data, _ = load(route)
    path=ROOT/f"liana-{route}"
    with ZipFile(ARCHIVE) as z:
        name=member(z,route,"liana_res_by_donor_id",".csv")
        official=pd.read_csv(io.BytesIO(z.read(name)))
    assert set(EDGE+["magnitude_rank"]) <= set(official.columns)
    compared=data[EDGE+["magnitude_rank"]].merge(official[EDGE+["magnitude_rank"]],on=EDGE,
                      how="outer",validate="one_to_one",indicator=True,suffixes=("_recomputed","_published"))
    rows=[]
    for donor, group in compared.groupby("donor_id"):
        shared=group.loc[group._merge.eq("both")]
        rho=spearmanr(shared.magnitude_rank_recomputed,shared.magnitude_rank_published).statistic if len(shared)>2 else np.nan
        rows.append((donor,len(shared),group._merge.eq("left_only").sum(),group._merge.eq("right_only").sum(),rho))
    pd.DataFrame(rows,columns=["donor","shared","only_recomputed","only_published","shared_rank_rho"]).to_csv(
        path/"author_edge_comparison.tsv",sep="\t",index=False)
    (path/"author_reference.txt").write_text(f"{sha(ARCHIVE)}  {ARCHIVE}\n{name}\n")
    for donor in DONORS:
        stage=path/donor
        obj=ad.read_h5ad(stage/"umi.h5ad")
        donor_edges=data.loc[data.donor_id.eq(donor)]
        rows=[]
        for arm, complex_col in [("source","ligand_complex"),("target","receptor_complex")]:
            for label, group in donor_edges.groupby(arm,observed=True):
                expressed=sorted({part for c in group[complex_col].unique() for part in c.split("_")})
                genes=pd.Index(expressed).intersection(obj.var_names)
                cells=obj.obs[GROUP].eq(label)
                x=obj[cells,genes].X
                for gene,total,positive in zip(genes,np.asarray(x.sum(axis=0)).ravel(),x.getnnz(axis=0)):
                    rows.append((donor,arm,label,gene,int(cells.sum()),int(total),int(positive)))
        pd.DataFrame(rows,columns=["donor","arm","state","gene","n_cells","umis","positive_cells"]).to_csv(
            stage/"direct_umi.tsv",sep="\t",index=False)


def factor_audit(route):
    path=ROOT/f"tensor-{route}"
    assert (path/"done.json").is_file()
    with ZipFile(ARCHIVE) as z:
        name=member(z,route,"Loadings",".xlsx")
        official=pd.read_excel(io.BytesIO(z.read(name)),sheet_name=None,index_col=0)
    matrices=[]
    for axis,sheet in enumerate(["Contexts","Ligand-Receptor Pairs","Sender Cells","Receiver Cells"]):
        fresh=pd.read_csv(path/f"factors_axis_{axis}.tsv",sep="\t",index_col=0)
        other=official[sheet]
        shared=fresh.index.intersection(other.index)
        x=fresh.loc[shared].to_numpy(); y=other.loc[shared].to_numpy()
        denominator=np.linalg.norm(x,axis=0)[:,None]*np.linalg.norm(y,axis=0)
        matrices.append(np.divide(x.T@y,denominator,out=np.zeros_like(denominator),where=denominator>0))
        print(sheet,"shared",len(shared),"new",len(fresh),"author",len(other))
    similarity=np.mean(matrices,axis=0)
    a,b=linear_sum_assignment(similarity,maximize=True)
    pd.DataFrame(dict(recomputed=a+1,published=b+1,mean_cosine=similarity[a,b])).to_csv(
        path/"author_factor_comparison.tsv",sep="\t",index=False)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("route",choices=["gliosis","other"])
    parser.add_argument("--factors",action="store_true")
    args=parser.parse_args()
    (factor_audit if args.factors else edge_audit)(args.route)
