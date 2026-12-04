"""Fit the notebook's rank-16 recipe and save each unscaled solution as it completes."""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import sys
import time
from unittest.mock import patch
import warnings

import numpy as np
import pandas as pd
from sklearn.decomposition import NMF
from sklearn.exceptions import ConvergenceWarning
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from publisher import SOURCE, published
from search import atomic_npz


def main(patient, out, branch, rank=16):
    out.mkdir(parents=True)
    sections = sorted(SOURCE.glob(f"{patient}-*.h5ad"))
    frames = {p.stem: published(p) for p in sections}
    frame = pd.concat(frames, names=["section", "spot_id"], join="inner")
    x = np.ascontiguousarray(frame.to_numpy(dtype=np.float64))
    assert frame.index.is_unique and x.min() >= 0 and np.isfinite(x).all()
    if patient == "AT14":
        assert len(sections) == 4 and x.shape == (13387, 89)
    frame.index.to_frame(index=False).to_csv(out / "spot_keys.tsv", sep="\t", index=False)
    pd.Series(frame.columns, name="state").to_csv(out / "state_keys.tsv", sep="\t", index=False)
    np.save(out / "input.npy", x, allow_pickle=False)
    with (out / "input.npy").open("rb") as handle:
        matrix_hash = hashlib.file_digest(handle, "sha256").hexdigest()
    (out / "input.sha256").write_text(f"{matrix_hash}  input.npy\n")
    print(f"{patient} {branch}, {x.shape}, SHA-256 {matrix_hash}", flush=True)
    started = time.monotonic()
    original_fit = NMF.fit_transform
    records = []
    slot = None

    def recorded(fit, data, *args, **kwargs):
        restart = len(records) + 1
        rng = np.random.get_state()
        rng_hash = hashlib.sha256(rng[1].tobytes() + str(rng[2:]).encode()).hexdigest()
        start = time.monotonic()
        with warnings.catch_warnings(record=True) as messages:
            warnings.simplefilter("always", ConvergenceWarning)
            w = original_fit(fit, data, *args, **kwargs)
        row = dict(restart=restart, iterations=fit.n_iter_, error=float(fit.reconstruction_err_),
                   wall_s=time.monotonic() - start, max_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   converged=not any(issubclass(m.category, ConvergenceWarning) for m in messages),
                   rng_state_sha256=rng_hash)
        atomic_npz(out / f"init_{restart}.npz", W=w, H=fit.components_)
        records.append(row)
        pd.DataFrame(records).to_csv(out / "fit.tsv", sep="\t", index=False)
        if restart == 1:
            (out / "solver.json").write_text(json.dumps(fit.get_params(), indent=2) + "\n")
        print(json.dumps(row), flush=True)
        return w

    with threadpool_limits(limits=1), patch.object(NMF, "fit_transform", recorded):
        if branch == "colocated":
            from cell2location.models.downstream import CoLocatedGroupsSklearnNMF

            model = CoLocatedGroupsSklearnNMF(
                rank, x, n_iter=20000, verbose=False, var_names=frame.columns.tolist(),
                obs_names=frame.index.get_level_values("spot_id").tolist(),
                fact_names=[f"fact_{i}" for i in range(rank)],
                sample_id=frame.index.get_level_values("section").to_numpy(),
                init="random", random_state=0, alpha=.01, nmf_kwd_args={"tol": 1e-5})
            model.fit(n=10, n_type="restart")
            model.sample_posterior(node="all", n_samples=1000, save_samples=False, mean_field_slot="init_1")
            slot, = [name for name, samples in model.results.items() if samples is model.samples]
            model.sample2df(node_name="nUMI_factors", ct_node_name="cell_type_factors")
            model.cell_type_fractions.to_csv(out / "wrapper-fractions.tsv", sep="\t")
        else:
            NMF(rank, init="random", random_state=0, max_iter=20000, tol=1e-5).fit_transform(x)
    (out / "summary.json").write_text(json.dumps(dict(patient=patient, branch=branch, rank=rank,
        requested_mean_field_slot="init_1" if branch == "colocated" else None,
        actual_export_slot=slot, sections=len(sections), spots=x.shape[0], states=x.shape[1],
        matrix_sha256=matrix_hash, wall_seconds=time.monotonic()-started,
        max_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        max_rss_unit="bytes on macOS"), indent=2) + "\n")
    (out / "COMPLETE").touch()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("patient")
    p.add_argument("out", type=Path)
    p.add_argument("branch", choices=("colocated", "independent"))
    p.add_argument("--rank", type=int, choices=(10, 12, 14, 16, 20, 25, 30, 40, 50), default=16)
    main(**vars(p.parse_args()))
