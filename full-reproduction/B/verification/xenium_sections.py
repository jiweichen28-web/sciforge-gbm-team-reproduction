"""从经校验的公开 Xenium 细胞表重建分区几何与细胞类别分子计数。"""
import hashlib
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from zarr.storage import ZipStore

from public_regions import GENES, HERE, SOURCE

GRID_UM = 250


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def main():
    directory = SOURCE / "xenium"
    audits, cells, grid = [], [], []
    for manifest in sorted(directory.glob("*.json")):
        rec = json.loads(manifest.read_text())
        if rec["panel"] not in {"315", "460"}:
            continue
        path = directory / rec["file"]
        assert digest(path) == rec["transport_sha256"]
        with ZipStore(path, mode="r") as store:
            data = ad.read_zarr(store)
        obs = data.obs
        assert obs.cell_id.is_unique
        label = "predicted_cell_type" if rec["panel"] == "315" else "cell_type"
        ids = dict(specimen=rec["specimen"], panel=rec["panel"],
                   patient=rec["specimen"].split("-")[0])
        keep = obs[label].notna() & obs.transcript_counts.gt(0)
        coords = obs[["x_centroid", "y_centroid"]].to_numpy()
        finite = np.isfinite(coords).all(axis=1)
        audit = dict(**ids, file=path.name, sha256=rec["transport_sha256"], total_cells=data.n_obs,
                     n_features=data.n_vars, analyzable_cells=int(keep.sum()), finite_xy=int(finite.sum()),
                     x_min=float(np.nanmin(coords[:, 0])), x_max=float(np.nanmax(coords[:, 0])),
                     y_min=float(np.nanmin(coords[:, 1])), y_max=float(np.nanmax(coords[:, 1])),
                     label_column=label, genes_present=" | ".join(g for g in GENES if g in data.var_names))
        audits.append(audit)
        frame = obs.loc[:, [label, "transcript_counts"]].rename(columns={label: "cell_type"})
        frame["tile_x"] = np.floor(coords[:, 0] / GRID_UM)
        frame["tile_y"] = np.floor(coords[:, 1] / GRID_UM)
        for gene in GENES:
            use = np.asarray(data.var_names == gene, dtype=bool)
            if not use.any():
                continue
            count = np.asarray(data.X[:, use].sum(axis=1)).ravel()
            assert np.isfinite(count).all() and (count >= 0).all() and np.equal(count, np.floor(count)).all()
            frame["molecules"] = count
            frame["positive"] = count > 0
            for keys, eligible, collection in [
                (["cell_type"], keep, cells), (["tile_x", "tile_y", "cell_type"], keep & finite, grid)
            ]:
                summary = frame.loc[eligible].groupby(keys, observed=True).agg(
                    n=("positive", "size"), positive=("positive", "sum"),
                    molecules=("molecules", "sum"), denominator=("transcript_counts", "sum")).reset_index()
                summary["molecules_per_10000"] = 10000 * summary.molecules / summary.denominator
                collection.append(summary.assign(**ids, gene=gene))
        print(rec["specimen"], rec["panel"], data.shape, int(keep.sum()), flush=True)
    assert audits
    pd.DataFrame(audits).to_csv(HERE / "xenium_cells_denominators.tsv", sep="\t", index=False)
    pd.concat(cells, ignore_index=True).to_csv(HERE / "xenium_cell_type_markers.tsv", sep="\t", index=False)
    pd.concat(grid, ignore_index=True).to_csv(
        HERE / "xenium_grid_markers.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})


if __name__ == "__main__":
    main()
