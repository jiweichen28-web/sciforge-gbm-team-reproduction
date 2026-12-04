"""独立从发布丰度矩阵重新拟合 NMF，输出与新后验训练隔离。"""
import argparse
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from threadpoolctl import threadpool_limits

from search import RANKS, search

ROOT = Path(__file__).resolve().parents[3]
SOURCE = ROOT / "data/cache/public_sources/unpacked/visium/anndata"


def field(data):
    if isinstance(data, h5py.Group):
        return field(data["categories"])[data["codes"][:]]
    return data.asstr()[:] if data.dtype.kind in "OSU" else data[:]


def published(path):
    with h5py.File(path) as f:
        var, obs, x = f["var"], f["obs"], f["X"]
        cols = field(var["feature_types"]) == "Cell state abundances"
        states = field(var[var.attrs["_index"]])[cols]
        spots = field(obs[obs.attrs["_index"]])
        tissue = field(obs["in_tissue"]).astype(int) == 1
        ptr = x["indptr"][:]
        ix = x["indices"][:]
        selected = cols[ix]
        new_ptr = np.r_[0, np.cumsum(selected, dtype=np.int64)][ptr]
        index_map = np.cumsum(cols) - 1
        mat = csr_matrix((x["data"][:][selected], index_map[ix[selected]], new_ptr),
                         shape=(len(spots), len(states)))
        frame = pd.DataFrame(mat[tissue].toarray(), index=spots[tissue], columns=states)
    if not frame.index.is_unique or not frame.columns.is_unique:
        raise ValueError(f"{path.name} 有重复键或状态")
    return frame


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    groups = defaultdict(list)
    for path in sorted(SOURCE.glob("*.h5ad")):
        groups[path.stem.split("-")[0]].append(path)
    assert len(groups) == 12 and sum(map(len, groups.values())) == 97
    with threadpool_limits(limits=1):
        for patient, paths in groups.items():
            folder = args.out / patient
            if (folder / "COMPLETE").exists():
                continue
            frames = {p.stem: published(p) for p in paths}
            matrix = pd.concat(frames, names=["section", "spot_id"], join="inner")
            assert np.isfinite(matrix).all().all() and matrix.ge(0).all().all()
            folder.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([dict(section=k, spots=len(v), available_states=len(v.columns),
                               shared_states=len(matrix.columns)) for k, v in frames.items()]).to_csv(
                folder / "input_coverage.tsv", sep="\t", index=False)
            print(patient, matrix.shape, flush=True)
            search(matrix, folder, RANKS)
            (folder / "COMPLETE").write_text("发布丰度搜秩已完成\n")


if __name__ == "__main__":
    main()
