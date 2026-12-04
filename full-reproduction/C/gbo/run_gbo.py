"""Read public Xenium table members via ZIP byte ranges and rebuild radial endpoints."""
import hashlib
import json
import sys
from pathlib import Path
from urllib.parse import quote

import numpy as np
import pandas as pd
import shapely
import zarr
from anndata.io import read_elem, sparse_dataset
from remotezip import RemoteZip
from requests import Session
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
CATALOG = Path("data/cache/public_sources/xenium_filelist.json")
HOST = "http://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/898/S-BIAD2898/Files/"
GENES = ["OLIG1", "AQP4", "HILPDA", "SERPINE1"]


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def files():
    records = json.loads(CATALOG.read_text())["items"]
    entries = {r["path"]:r for r in records if r["path"].startswith("5101-plex-GBO/")
               and r["path"].endswith(".zarr.zip") and r.get("Biosample") not in (None, "N/A")}
    assert len(entries)==40
    return list(entries.values())


def download(endpoint, raw, genes):
    session = Session()
    retry = Retry(total=4, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504])
    session.mount("http://", HTTPAdapter(max_retries=retry))
    with session, RemoteZip(endpoint, timeout=30, session=session, initial_buffer_size=256*1024) as archive:
        names = archive.namelist()
        prefixes = {n.split("tables/table/",1)[0]+"tables/table/" for n in names if "tables/table/" in n}
        prefix, = prefixes
        trees = ("obs/", "var/", "X/") if genes else ("obs/",)
        for name in names:
            if not name.startswith(prefix):
                continue
            key = name.removeprefix(prefix)
            if key != "zarr.json" and not key.startswith(trees):
                continue
            if not key or key.endswith("/"):
                continue
            target = raw / key
            assert target.is_relative_to(raw) and ".." not in Path(key).parts
            size = archive.getinfo(name).file_size
            if target.is_file() and target.stat().st_size == size:
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            tmp = target.with_name(target.name+".part")
            with archive.open(name) as source, tmp.open("wb") as output:
                while chunk := source.read(1024*1024):
                    output.write(chunk)
            assert tmp.stat().st_size == size
            tmp.replace(target)


def geometry(frame):
    state = frame.predictions.notna()
    for _, group in frame.loc[state].groupby("ID",observed=True):
        x = group[["x_centroid","y_centroid"]].to_numpy(float)
        finite = np.isfinite(x).all(axis=1)
        where = group.index[finite]
        x = x[finite]
        if len(np.unique(x,axis=0)) < 4:
            continue
        pts = shapely.points(x)
        source = shapely.MultiPoint(np.unique(x,axis=0))
        for ratio in [.05,.15]:
            hull = shapely.concave_hull(source, ratio=ratio)
            if hull.geom_type != "Polygon":
                continue
            dist = shapely.distance(pts, hull.exterior)
            suffix = str(ratio)
            frame.loc[where,f"distance_{suffix}"] = dist
            frame.loc[where,f"radial_rank_{suffix}"] = pd.Series(dist).rank(pct=True).to_numpy()
            if dist.max() > dist.min():
                frame.loc[where,f"scaled_{suffix}"] = (dist-dist.min())/(dist.max()-dist.min())
    return frame


def summarize(frame, stage, genes):
    counts = frame.groupby(["ID","engrafted","predictions"],observed=True,dropna=False).agg(
         cells=("cell_id","size"), n_distance=("distance_0.05","count"),
         median_distance_um=("distance_0.05","median"), median_radial_rank=("radial_rank_0.05","median")).reset_index()
    counts.to_csv(stage/"composition_and_radial.tsv",sep="\t",index=False)
    if genes:
        rows=[]
        group=frame.loc[frame.engrafted.eq(True)]
        for organoid, fit in group.groupby("ID",observed=True):
            for gene in GENES:
                for ratio in [.05,.15]:
                    for keep in [1,.95,.90]:
                        usable = fit.dropna(subset=[gene,f"radial_rank_{ratio}"])
                        if len(usable) and keep < 1:
                            usable=usable.loc[usable[gene].le(usable[gene].quantile(keep))]
                        rho = spearmanr(usable[gene], usable[f"radial_rank_{ratio}"]).statistic if len(usable)>2 else np.nan
                        rows.append((organoid,gene,ratio,keep,len(usable),int(usable[gene].gt(0).sum()),rho))
        pd.DataFrame(rows,columns=["organoid","gene","hull_ratio","umi_upper_quantile","cells","positive_cells","rho"]).to_csv(
            stage/"marker_radial.tsv",sep="\t",index=False)


def main():
    records=files()
    if len(sys.argv)>1:
        records=records[:int(sys.argv[1])]
    for record in records:
        source=record["path"]
        e25="E25" in record["Biosample"]
        stage=HERE/"sections"/Path(source).stem
        stage.mkdir(parents=True,exist_ok=True)
        result=stage/"cells.tsv.gz"
        done=stage/"done.json"
        config = dict(source=source, bytes=record["Size"], catalog_sha=digest(CATALOG), script_sha=digest(Path(__file__)))
        if done.exists() and result.exists():
            old=json.loads(done.read_text())
            if old.get("config")==config and old.get("cells_sha")==digest(result):
                print("Verified resume",source,flush=True)
                continue
        raw=stage/"zarr"
        endpoint=HOST+quote(source,safe="/")
        print("Fetch",endpoint,flush=True)
        download(endpoint,raw,e25)
        table=zarr.open_group(raw, mode="r")
        frame=read_elem(table["obs"])
        assert frame.cell_id.is_unique
        if e25:
            var=read_elem(table["var"])
            cols=np.array([var.index.get_loc(gene) for gene in GENES])
            order=np.argsort(cols)
            x=sparse_dataset(table["X"])[:,cols[order]].toarray()
            for j,i in enumerate(order):
                frame[GENES[i]]=x[:,j]
        frame=geometry(frame)
        summarize(frame,stage,e25)
        columns=["cell_id","ID","engrafted","predictions","x_centroid","y_centroid",
                 *[c for c in frame if c.startswith(("distance_","radial_rank_","scaled_"))],*(GENES if e25 else [])]
        frame[columns].to_csv(result,sep="\t",index=False)
        temp=done.with_suffix(".tmp")
        temp.write_text(json.dumps(dict(config=config,cells=len(frame),cells_sha=digest(result),e25=e25),indent=2))
        temp.replace(done)
        print("Completed",source,len(frame),flush=True)


if __name__=="__main__":
    main()
