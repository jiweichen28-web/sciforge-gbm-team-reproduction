"""逐患者重新拟合 NMF，逐重启存档，明确区分新后验与门户对照。"""
import argparse
from itertools import combinations
import json
import os
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
from sklearn.decomposition import NMF
from sklearn.exceptions import ConvergenceWarning
from threadpoolctl import threadpool_limits

RANKS = (10, 12, 14, 16, 20, 25, 30, 40, 50)


def atomic_npz(path, **arrays):
    temporary = path.with_suffix(".part")
    with temporary.open("wb") as file:
        np.savez_compressed(file, **arrays)
    os.replace(temporary, path)


def stage_input(paths, index):
    frames = {}
    for path in paths:
        frame = pd.read_csv(path, sep="\t", index_col=0)
        frame.columns = frame.columns.str.removeprefix("q05cell_abundance_w_sf_")
        if not frame.index.is_unique or not frame.columns.is_unique:
            raise ValueError(f"{path}: 原始点键或状态列重复")
        frames[index(path)] = frame
    data = pd.concat(frames, names=["section", "spot_id"])
    if not np.isfinite(data).all().all() or data.lt(0).any().any():
        raise ValueError("患者输入出现缺失、非有限或负数状态丰度")
    return data


def stability(loadings):
    scores = []
    for a, b in combinations(loadings, 2):
        k = len(a)
        correlations = np.corrcoef(a, b)[:k, k:]
        if np.isfinite(correlations).all():
            scores.append((correlations.max(axis=0).mean() + correlations.max(axis=1).mean()) / 2)
    return float(np.mean(scores)) if scores else np.nan, len(scores)


def search(data, out, ranks):
    out.mkdir(parents=True, exist_ok=True)
    data.index.to_frame(index=False).to_csv(out / "spot_keys.tsv", sep="\t", index=False)
    pd.Series(data.columns, name="state").to_csv(out / "state_keys.tsv", sep="\t", index=False)
    x = data.to_numpy(dtype=np.float64)
    diagnostics = []
    for rank in ranks:
        h = []
        for seed in range(10):
            path = out / f"rank{rank:02}-seed{seed:02}.npz"
            if not path.is_file():
                fit = NMF(rank, init="random", random_state=seed, max_iter=20000, tol=1e-5)
                with warnings.catch_warnings(record=True) as messages:
                    warnings.simplefilter("always", ConvergenceWarning)
                    weights = fit.fit_transform(x)
                atomic_npz(path, W=weights, H=fit.components_, iterations=fit.n_iter_,
                           error=fit.reconstruction_err_,
                           converged=not any(issubclass(w.category, ConvergenceWarning) for w in messages))
            with np.load(path) as file:
                h.append(file["H"])
                diagnostics.append((rank, seed, int(file["iterations"]), float(file["error"]),
                                    bool(file["converged"])))
        mean, pairs = stability(h)
        print(f"rank={rank} stability={mean:.6g} pairs={pairs}", flush=True)
        pd.DataFrame(diagnostics, columns=["rank", "seed", "iterations", "error", "converged"]).to_csv(
            out / "fit_diagnostics.tsv", sep="\t", index=False)
        with (out / "rank_stability.jsonl").open("a") as log:
            print(json.dumps(dict(rank=rank, average_max_correlation=mean, restart_pairs=pairs)), file=log)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="某患者的空间后验种子目录")
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    paths = sorted(args.input.glob("*/posterior_q05.tsv.gz"))
    if not paths or not all((p.parent / "COMPLETE").exists() for p in paths):
        parser.error("缺已完成切片的新后验")
    # AT14 在四张切片全部完成后才允许开始。
    if any(p.parent.name.startswith("AT14-") for p in paths) and len(paths) != 4:
        parser.error("AT14 尚未完成四张切片")
    data = stage_input(paths, lambda path: path.parent.name)
    with threadpool_limits(limits=3):
        search(data, args.out, RANKS)


if __name__ == "__main__":
    main()
