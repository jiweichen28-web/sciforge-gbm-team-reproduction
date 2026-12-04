"""Isolated parity and timing checks; never writes production checkpoints."""
import argparse
from hashlib import file_digest
import json
from pathlib import Path
import resource
import sys
import time

import numpy as np
import tensorly as tl
from threadpoolctl import threadpool_limits

from coo_cp import correction, fit, observed

C = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(C))
from run_tensor import (DONORS, TOLERANCE, _compute_norm_error,
                        _compute_tensor_factorization, li, load)


def input_for(route):
    if route == "small":
        rng = np.random.default_rng(914)
        x = rng.random((3, 6, 5, 4))
        mask = (rng.random(x.shape) < .4).astype(np.int64)
        return x, mask
    if route == "gliosis":
        path = C / "tensor-gliosis/tensor.npz"
        with path.open("rb") as stream:
            assert file_digest(stream,"sha256").hexdigest() == json.loads(
                (path.parent/"config.json").read_text())["tensor_sha"]
        with np.load(path, allow_pickle=False) as data:
            return data["tensor"], data["mask"]
    data, _ = load(route)
    obj = li.multi.to_tensor_c2c(
        liana_res=data, inverse_fun=lambda x: 1-x, context_order=DONORS,
        sample_key="donor_id", source_key="source", target_key="target",
        ligand_key="ligand_complex", receptor_key="receptor_complex",
        score_key="magnitude_rank", how="outer", outer_fraction=1/3)
    assert tuple(obj.tensor.shape) == (7, 1889, 20, 24) and obj.mask.sum() == 866373
    return obj.tensor, obj.mask


def run(route, cases, repeat):
    tensor, mask = input_for(route)
    start = time.perf_counter()
    coords, values = observed(tensor, mask)
    setup = time.perf_counter() - start
    dims = tensor.ndim
    start = time.perf_counter()
    correction(np.zeros((1,dims),dtype=coords.dtype), np.ones(1,dtype=values.dtype),
               np.ones(1), tuple(np.ones((1,1)) for _ in range(dims)), 0)
    compile_seconds = time.perf_counter() - start
    for rank, seed, limit in cases:
        record = dict(route=route, shape=tensor.shape, observed=len(values), rank=rank,
                      seed=seed, limit=limit, coo_setup_seconds=setup, jit_seconds=compile_seconds)
        results = {}
        for repetition in range(repeat):
            for method in (("official","coo") if repetition%2==0 else ("coo","official")):
                start = time.perf_counter()
                if method == "official":
                    model, error = _compute_tensor_factorization(
                        tensor=tensor, rank=rank, tf_type="non_negative_cp", init="random",
                        svd="numpy_svd", random_state=seed, mask=mask, n_iter_max=limit,
                        tol=TOLERANCE, return_errors=True, verbose=False)
                else:
                    model, error = fit(tensor,mask,rank,seed,limit,TOLERANCE,(coords,values))
                elapsed = time.perf_counter()-start
                loss = float(_compute_norm_error(tensor,model,mask))
                record.setdefault(method+"_seconds",[]).append(elapsed)
                record[method+"_iterations"] = len(error)
                record[method+"_masked_loss"] = loss
                assert np.isfinite(error).all() and np.isfinite(loss)
                results[method] = tl.cp_tensor.cp_normalize(model), np.asarray(error)
        (a,ea),(b,eb) = results["official"],results["coo"]
        record["iteration_delta"] = len(eb)-len(ea)
        width = min(len(ea),len(eb))
        record["error_max_abs_delta"] = float(np.max(np.abs(ea[:width]-eb[:width])))
        record["factor_max_abs_delta"] = float(max(np.max(abs(x-y)) for x,y in zip(a.factors,b.factors)))
        record["weight_max_relative_delta"] = float(np.max(abs(a.weights-b.weights))/np.max(abs(a.weights)))
        record["masked_loss_abs_delta"] = abs(record["coo_masked_loss"]-record["official_masked_loss"])
        record["speedup_median"] = float(np.median(record["official_seconds"])/np.median(record["coo_seconds"]))
        record["process_peak_rss_bytes"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        record["official_errors"] = ea.tolist()
        record["coo_errors"] = eb.tolist()
        print(json.dumps(record),flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("route", choices=["small","gliosis","other"])
    route = parser.parse_args().route
    assert tl.__version__ == "0.8.1"
    tl.set_backend("numpy")
    cases = {"small":[(r,s,500) for r in (1,3,5) for s in (0,7)],
             "gliosis":[(r,s,500) for r in (1,5,7) for s in (0,7)],
             "other":[(r,s,4) for r in (1,8,15) for s in (0,7)]}
    with threadpool_limits(limits=1):
        run(route,cases[route],2 if route=="other" else 1)
