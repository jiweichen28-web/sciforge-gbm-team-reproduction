"""Stage a small, study- and batch-stratified projection of publisher counts."""
from concurrent.futures import ProcessPoolExecutor
from hashlib import file_digest
import json
import os
from pathlib import Path
import runpy

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix


PUBLIC = runpy.run_path(str(Path(__file__).with_name("extract-public-gbo-obs.py")))
ROOT, URL, LENGTH = (PUBLIC[key] for key in ("ROOT", "URL", "LENGTH"))
READ_FIELDS = PUBLIC["read_values"]
DEST = ROOT / "GBO_published_counts_sample"
FIELDS = ("study", "batch_category", "sample_name", "cell_id", "predictions")


def remote():
    return PUBLIC["RangeSource"](URL, LENGTH, ROOT / "gbo-ranges")


def plan():
    with remote() as reader, h5py.File(reader, "r") as h5:
        obs = h5["obs"]
        studies = obs["study/categories"].asstr()[:]
        batches = obs["batch_category/categories"].asstr()[:]
        sc, bc = obs["study/codes"][:], obs["batch_category/codes"][:]
    rng = np.random.default_rng(116)
    groups = []
    order = ("parse_data", "xenium_GFP_data", "GBM-space")
    for study in order:
        code = int(np.flatnonzero(studies == study)[0])
        study_batch_codes = np.unique(bc[sc == code])
        if study == "GBM-space":
            study_batch_codes = np.sort(rng.choice(study_batch_codes, 16, replace=False))
        for batch_code in study_batch_codes:
            candidates = np.flatnonzero((sc == code) & (bc == batch_code))
            max_first = max(0, len(candidates) - 128)
            first = int(rng.integers(0, max_first + 1))
            rows = candidates[first:first + 128]
            groups.append((study, batches[batch_code], rows))
    return groups


def stage(group):
    study, batch, rows = group
    target = DEST / f"{study}--{batch}.h5ad"
    receipt = target.with_suffix(".json")
    if target.exists() and receipt.exists():
        return True
    try:
        left, right = int(rows[0]), int(rows[-1]) + 1
        with remote() as reader, h5py.File(reader, "r") as h5:
            matrix = h5["layers/counts"]
            if right - left > 8192:
                raise ValueError(f"Unexpected noncontiguous publisher rows: {right-left}")
            ptr = matrix["indptr"][left:right + 1]
            sl = slice(int(ptr[0]), int(ptr[-1]))
            x = csr_matrix((matrix["data"][sl], matrix["indices"][sl], ptr - ptr[0]),
                           shape=(right - left, matrix.attrs["shape"][1]))[rows - left]
            if not np.all(np.isfinite(x.data) & (x.data >= 0) & (x.data == np.floor(x.data))):
                raise ValueError("Source layers/counts contains a non-integer entry")
            obs = pd.DataFrame({name: READ_FIELDS(h5["obs"][name], left, right)[rows - left]
                                for name in FIELDS})
            genes = h5["var/_index"].asstr()[:]
        if not obs.study.eq(study).all() or not obs.batch_category.eq(batch).all():
            raise ValueError("Publication rows do not belong to the expected source batches")
        obs["publisher_row"] = rows
        obs.index = pd.Index(obs.publisher_row.astype(str), name="obs_key")
        if len(set(genes)) != len(genes):
            raise ValueError("The source contains duplicate symbols")
        data = ad.AnnData(x, obs=obs, var=pd.DataFrame(index=genes))
        temp = target.with_suffix(".partial")
        data.write_h5ad(temp, compression="gzip")
        with temp.open("rb") as stream:
            sha = file_digest(stream, "sha256").hexdigest()
        temp.replace(target)
        receipt.write_text(json.dumps({
            "source": URL, "source_bytes": LENGTH, "source_layer": "layers/counts",
            "study": study, "batch": batch, "publisher_rows": rows.tolist(),
            "selection": "128 successive source rows within a batch, seeded uniform start; no label used",
            "matrix_shape": list(x.shape), "nonzero": x.nnz, "sha256": sha,
        }, indent=2) + "\n")
        print(f"{study} {batch}: {x.shape[0]} source cells x {x.shape[1]} genes", flush=True)
        return True
    except Exception as exc:
        print(f"{study} {batch} pending: {type(exc).__name__}: {exc}", flush=True)
        return False


def main():
    DEST.mkdir(exist_ok=True)
    groups = plan()
    print(f"Selected {len(groups)} publisher study/batch slices", flush=True)
    with ProcessPoolExecutor(max_workers=4) as pool:
        statuses = list(pool.map(stage, groups))
    print(f"{sum(statuses)}/{len(groups)} count objects verified", flush=True)
    if not all(statuses):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
