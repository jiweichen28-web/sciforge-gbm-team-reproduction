"""Build section- and organoid-keyed plot inputs from the verified GBO outputs."""
from pathlib import Path

from hashlib import file_digest

import numpy as np
import pandas as pd
import shapely

HERE = Path(__file__).resolve().parent
C = HERE.parent
source = C / "gbo"
audit = pd.read_csv(source/"G04_G05_manifest_verification.tsv",sep="\t")
assert len(audit)==40 and audit.specimen.is_unique
rows, rings = [], []
for rec in audit.itertuples():
    path=source/"verified-sections"/rec.specimen/"cells.tsv.gz"
    with path.open("rb") as stream:
        assert file_digest(stream,"sha256").hexdigest()==rec.cell_output_sha256, rec.specimen
    cells=pd.read_csv(path,sep="\t")
    assert cells.cell_id.is_unique and len(cells)==rec.cells
    cells=cells.loc[cells.predictions.notna()]
    for region, group in cells.groupby("ID",observed=True):
        xy=group[["x_centroid","y_centroid"]].to_numpy(float)
        xy=np.unique(xy[np.isfinite(xy).all(axis=1)],axis=0)
        if len(xy)<4: continue
        points=shapely.MultiPoint(xy)
        for ratio in [.05,.15]:
            boundary=shapely.concave_hull(points,ratio=ratio)
            if boundary.geom_type!="Polygon": continue
            rings.extend((rec.specimen,region,ratio,i,x,y) for i,(x,y) in enumerate(boundary.exterior.coords))
    for (status, subset) in [("All",cells),("GFP+",cells.loc[cells.engrafted.eq(True)]),
                             ("GFP-",cells.loc[cells.engrafted.eq(False)])]:
        for ratio in [.05,.15]:
            key=f"radial_rank_{ratio}"
            usable=subset.loc[subset[key].notna()]
            for state, group in usable.groupby("predictions",observed=True):
                control=usable.loc[usable.predictions.ne(state)]
                effect=group[key].mean()-control[key].mean() if len(group)>=10 and len(control)>=10 else np.nan
                rows.append((rec.specimen,rec.biosample,rec.day,status,ratio,state,len(group),len(control),effect))
pd.DataFrame(rings,columns=["specimen","organoid","ratio","vertex","x","y"]).to_csv(
    HERE/"gbo_outline_input.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
pd.DataFrame(rows,columns=["specimen","biosample","day","gfp","ratio","state","n","other_n","delta"]).to_csv(
    HERE/"gbo_state_input.tsv",sep="\t",index=False,na_rep="NA")
markers=pd.read_csv(source/"G05_marker_radial_all.tsv",sep="\t")
med=markers.groupby(["specimen","day","gene","hull_ratio","umi_upper_quantile"]).rho.agg(
    n_organoids="count",rho="median").reset_index()
assert med.specimen.nunique()==16
med.to_csv(HERE/"gbo_marker_input.tsv",sep="\t",index=False,na_rep="NA")
