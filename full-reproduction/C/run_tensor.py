"""Build a masked Tensor-cell2cell input and checkpoint each completed restart."""
import csv
import fcntl
import json
import io
import os
import resource
import sys
import time
from importlib.metadata import version
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import cell2cell
import liana as li
import numpy as np
import pandas as pd
import psutil
import tensorly as tl
from cell2cell.tensor.factorization import _compute_elbow, _compute_norm_error, _compute_tensor_factorization
from scipy.optimize import linear_sum_assignment
from threadpoolctl import threadpool_info, threadpool_limits

from run_liana import DONORS, ROOT, atomic_json, sha

RANKS = range(1, 16)
SEARCH = 20
FINAL = 100
ITERATIONS = 500
TOLERANCE = 1e-8


def load(route):
    base = ROOT / f"liana-{route}"
    complete = json.loads((base / "done.json").read_text())
    assert complete["config_sha"] == sha(base / "config.json") and complete["donors"] == DONORS
    frames = []
    for donor in DONORS:
        stage = base / donor
        assert complete["receipts"][donor] == sha(stage / "done.json")
        receipt = json.loads((stage / "done.json").read_text())
        edges = stage / "edges.tsv.gz"
        assert receipt["edges_sha"] == sha(edges)
        frame = pd.read_csv(edges, sep="\t")
        assert len(frame) == receipt["n_edges"] and frame.donor_id.eq(donor).all() and len(frame)
        frames.append(frame)
    return pd.concat(frames, ignore_index=True), complete


def wait_for_resources(entries):
    """Wait only for explicit pause or memory headroom; nice limits CPU priority."""
    strictly_needed = max(2 * 1024**3, entries * 8 * 16)
    delay = False
    while True:
        free = psutil.virtual_memory().available
        paused = (ROOT / "pause-tensor").exists()
        if not paused and free >= strictly_needed:
            return
        if not delay:
            print(f"Tensor waiting: paused={paused}, available={free}, required={strictly_needed}", flush=True)
            delay = True
        time.sleep(10)


def other_solver():
    """Load the frozen Other executor, retaining the official default."""
    selection = ROOT / "tensor-other-executor.json"
    if not selection.exists():
        return {}, None
    frozen = json.loads(selection.read_text())
    module_path = ROOT / "tensor-diagnostic-v1/coo_cp.py"
    assert frozen == dict(name="coo-mttkrp", implementation_sha256=sha(module_path),
                          tensorly=version("tensorly"), numba=version("numba"))
    spec = spec_from_file_location("tensor_coo", module_path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    entries = None

    def solve(obj, rank, seed):
        nonlocal entries
        if entries is None:
            entries = module.observed(obj.tensor, obj.mask)
        return module.fit(obj.tensor, obj.mask, rank, seed, ITERATIONS, TOLERANCE, entries)

    return {"executor": frozen}, solve


def checkpoint(out, obj, config_sha, phase, rank, seed, solver=None):
    directory = out / "checkpoints" / phase / f"rank-{rank:02d}"
    directory.mkdir(parents=True, exist_ok=True)
    params = dict(phase=phase, config_sha=config_sha, rank=rank, seed=seed)
    result = directory / f"{seed:03d}.npz"
    receipt = directory / f"{seed:03d}.json"
    if receipt.exists() and result.exists():
        prior = json.loads(receipt.read_text())
        if all(prior.get(k)==v for k,v in params.items()) and prior.get("sha256") == sha(result):
            with np.load(result, allow_pickle=False) as stored:
                for mode, dim in enumerate(obj.tensor.shape):
                    assert stored[f"factor_{mode}"].shape == (dim, rank)
                assert len(stored["errors"]) == prior["iterations"] and np.isfinite(stored["errors"]).all()
            return prior
    wait_for_resources(int(np.prod(obj.tensor.shape)))
    start = time.monotonic()
    if solver is None:
        model, errors = _compute_tensor_factorization(
            tensor=obj.tensor, rank=rank, tf_type="non_negative_cp", init="random",
            svd="numpy_svd", random_state=seed, mask=obj.mask, n_iter_max=ITERATIONS,
            tol=TOLERANCE, return_errors=True, verbose=False)
    else:
        model, errors = solver(obj, rank, seed)
    score = float(_compute_norm_error(obj.tensor, model, obj.mask))
    errors = np.asarray(errors)
    weights, factors = tl.cp_tensor.cp_normalize(model)
    assert np.isfinite(score) and np.isfinite(errors).all() and errors.size
    assert np.isfinite(weights).all() and all(np.isfinite(f).all() for f in factors)
    temp = result.with_suffix(".tmp.npz")
    np.savez_compressed(temp, errors=errors, weights=weights,
                        **{f"factor_{i}":f for i,f in enumerate(factors)})
    temp.replace(result)
    record = dict(**params, sha256=sha(result), loss=score, iterations=len(errors),
                  stop=("before_iteration_limit" if len(errors)<ITERATIONS else "iteration_limit"),
                  last_error_change=float(abs(errors[-1] - errors[-2])) if len(errors)>1 else None,
                  seconds=time.monotonic()-start, peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  process_threads=psutil.Process().num_threads(), checkpoint=str(result.relative_to(out)))
    atomic_json(receipt, record)
    print(phase, rank, seed, f"loss={score:.9g}", "iterations", len(errors), flush=True)
    return record


def export(out, records, order_names):
    best = min(records, key=lambda record: record["loss"])
    with np.load(out / best["checkpoint"], allow_pickle=False) as obj:
        order = np.argsort(obj["weights"])[::-1]
        reference = [obj[f"factor_{i}"][:, order] for i in range(len(order_names))]
        pd.DataFrame({"factor":np.arange(1,len(order)+1), "weight":obj["weights"][order]}).to_csv(
            out / "factor_weights.tsv", sep="\t", index=False)
    for i, factors in enumerate(reference):
        pd.DataFrame(factors, index=order_names[i]).to_csv(out / f"factors_axis_{i}.tsv", sep="\t", index_label="key")
    rows = []
    for record in records:
        with np.load(out / record["checkpoint"], allow_pickle=False) as obj:
            similarity = np.mean([ref.T @ obj[f"factor_{i}"] for i,ref in enumerate(reference)], axis=0)
        x, y = linear_sum_assignment(similarity, maximize=True)
        rows.append((record["seed"], float(similarity[x,y].mean())))
    pd.DataFrame(rows, columns=["seed","matched_mean_cosine"]).to_csv(out / "factor_stability.tsv", sep="\t", index=False)
    return best


def main():
    route = sys.argv[1]
    out = ROOT / f"tensor-{route}"
    tl.set_backend("numpy")
    data, liana_receipts = load(route)
    args = dict(sample_key="donor_id", source_key="source", target_key="target",
                ligand_key="ligand_complex", receptor_key="receptor_complex",
                score_key="magnitude_rank", how="outer", outer_fraction=1/3)
    obj = li.multi.to_tensor_c2c(liana_res=data, inverse_fun=lambda x:1-x, context_order=DONORS, **args)
    config = dict(**args, context_order=DONORS, transformed_score="1-magnitude_rank",
                  liana_receipts=liana_receipts, script_sha=sha(Path(__file__)), device="cpu", blas_threads=1,
                  ranks=list(RANKS), search_seeds=list(range(SEARCH)), final_seeds=list(range(FINAL)),
                  iterations=ITERATIONS, tolerance=TOLERANCE, initialization="random", svd="numpy_svd",
                  shape=list(obj.tensor.shape), packages={k:version(k) for k in ["liana","cell2cell","tensorly","numpy"]})
    executor_config, solver = other_solver() if route == "other" else ({}, None)
    config.update(executor_config)
    shape = obj.tensor.shape
    assert np.isfinite(obj.tensor).all() and np.max(obj.tensor) > 0
    axes = io.StringIO(newline="")
    writer = csv.writer(axes, delimiter="\t")
    writer.writerow(["axis", "index", "key"])
    for i, keys in enumerate(obj.order_names):
        writer.writerows((i, j, key) for j, key in enumerate(keys))
    axes_bytes = axes.getvalue().encode()
    axes_file = out / "axes.tsv"
    tensor_file = out / "tensor.npz"
    config_path = out / "config.json"
    mask = np.ones(shape,dtype=np.uint8) if obj.mask is None else obj.mask
    if config_path.exists():
        original = json.loads(config_path.read_text())
        assert axes_file.read_bytes() == axes_bytes
        assert sha(axes_file) == original["axes_sha"] and sha(tensor_file) == original["tensor_sha"]
        with np.load(tensor_file, allow_pickle=False) as saved:
            for key, rebuilt in [("tensor", obj.tensor), ("mask", mask)]:
                assert saved[key].dtype == rebuilt.dtype and np.array_equal(saved[key], rebuilt)
        config.update(axes_sha=original["axes_sha"], tensor_sha=original["tensor_sha"])
        assert all(config[k] == original[k] for k in config if k != "script_sha")
        assert set(config) == set(original)
        print("Rebuilt data, mask, axes and fit parameters match; preserving prior seed identity.", flush=True)
    else:
        axes_file.write_bytes(axes_bytes)
        np.savez_compressed(tensor_file, tensor=obj.tensor, mask=mask)
        config.update(axes_sha=sha(axes_file), tensor_sha=sha(tensor_file))
        atomic_json(config_path, config)
    config_sha = sha(config_path)
    atomic_json(out / "input-receipt.json", dict(config_sha=config_sha, shape=list(shape),
                entries=int(np.prod(shape)), observed=int(mask.sum()),
                scheduler_script_sha=sha(Path(__file__)), nice=os.nice(0),
                runtime_threadpools=threadpool_info()))
    smoke_rank = 5 if route == "gliosis" else 8
    quick = checkpoint(out, obj, config_sha, "quick", smoke_rank, 0, solver)
    atomic_json(out / "quick-receipt.json", quick)
    records = []
    for rank in RANKS:
        for seed in range(SEARCH):
            records.append(checkpoint(out, obj, config_sha, "search", rank, seed, solver))
    search = pd.DataFrame(records)
    search.to_csv(out / "search.tsv", sep="\t", index=False)
    means = search.groupby("rank").loss.mean()
    rank = _compute_elbow(list(means.items()))
    if rank is None:
        raise RuntimeError("Kneedle returned no elbow. Search checkpoints saved; no rank substituted.")
    rank = int(rank)
    atomic_json(out / "rank.json", dict(rank=rank, method="Kneedle convex/decreasing on mean masked errors"))
    final = [checkpoint(out, obj, config_sha, "final", rank, seed, solver) for seed in range(FINAL)]
    pd.DataFrame(final).to_csv(out / "final.tsv", sep="\t", index=False)
    best = export(out, final, obj.order_names)
    atomic_json(out / "done.json", dict(config_sha=config_sha, rank=rank, best=best, search=len(records), final=len(final)))


if __name__ == "__main__":
    if sys.argv[1] == "gliosis" and "--dedicated" not in sys.argv[2:]:
        print("Gliosis is assigned to its dedicated worker; supervisor will not write it.")
        sys.exit(0)
    priority = os.nice(0)
    if priority < 12:
        os.nice(12 - priority)
    with (ROOT / "tensor.lock").open("a+") as lock, threadpool_limits(limits=1):
        fcntl.flock(lock, fcntl.LOCK_EX)
        main()
