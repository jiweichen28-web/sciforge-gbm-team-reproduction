"""Verify frozen G03 labels and predictions against the saved model and sources."""
import argparse
import json
from pathlib import Path
import sys

import anndata as ad
import numpy as np
import pandas as pd
from scvi import REGISTRY_KEYS
from scvi.model import SCANVI

A = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(A / "G03"))
from train_sample import inventory, load_shards

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("checkpoint", type=Path)
parser.add_argument("public_cache", type=Path)
parser.add_argument("--out", type=Path, required=True)
args = parser.parse_args()
run = A / "G03/short-run"
read = lambda path, **kw: pd.read_csv(path, sep="\t", **kw)
entries = inventory(args.public_cache / "GBO_published_counts_sample", run / "inputs.tsv")
atlas = args.public_cache / "unpacked/snrna/GBM_space_snRNA.h5ad"
adata, published = load_shards(ad, entries, atlas)
model = SCANVI.load(args.checkpoint, adata=adata, accelerator="cpu", device=1)
manager = model.get_anndata_manager(adata, required=True)
categories = manager.get_state_registry(REGISTRY_KEYS.LABELS_KEY).categorical_mapping
codes = np.asarray(manager.get_from_registry(REGISTRY_KEYS.LABELS_KEY)).ravel()
fields = ["study", "batch_category", "cell_id", "publisher_row"]
out = adata.obs[fields].copy()
out["registered_label"] = np.asarray(categories)[codes]
out["label_source"] = np.where(out.study.eq("GBM-space"), "independent_snRNA_annotation_coarse", "query_mask")
out["independent_prediction"] = model.predict(adata)
out["publisher_prediction"] = published
frozen = read(run / "predictions.tsv", index_col=0).rename(columns={"label": "registered_label"})
pd.testing.assert_frame_equal(out.drop(columns="label_source"), frozen, check_dtype=False)
assert out.loc[out.study.ne("GBM-space"), "registered_label"].eq("Unknown").sum() == 7296
assert out.loc[out.study.eq("GBM-space"), "registered_label"].ne("Unknown").all()
out["exact_agreement"] = out.independent_prediction.eq(out.publisher_prediction)
agreement = out.groupby("study").exact_agreement.agg(["size", "sum"])
assert agreement.to_dict("index") == {
    "GBM-space": {"size": 1819, "sum": 1590},
    "parse_data": {"size": 1024, "sum": 677},
    "xenium_GFP_data": {"size": 6272, "sum": 3483},
}
published_keys = read(A / "G03/full-key-check/model_public_join.tsv.gz")
key_columns = fields + ["independent_prediction"]
join = out[key_columns].merge(published_keys, on=key_columns, validate="one_to_one")
assert len(join) == len(out)
sample_col = "sample_name"
composition = (join.loc[join.study.ne("GBM-space")]
               .groupby(["study", sample_col, "independent_prediction"]).size().rename("n").reset_index())
expected = read(A / "G03/full-key-check/independent_composition.tsv").drop(columns="denominator")
pd.testing.assert_frame_equal(composition.reset_index(drop=True), expected.reset_index(drop=True))
for stem in ("scvi", "scanvi"):
    history = read(run / f"{stem}_history.tsv", header=[0, 1], index_col=0)
    assert list(map(int, history.index)) == [0, 1, 2] and np.isfinite(history.values).all()
args.out.mkdir(parents=True, exist_ok=True)
out.to_csv(args.out / "registered-prediction-keys.tsv.gz", sep="\t", index=False,
           compression={"method": "gzip", "mtime": 0})
print(json.dumps({"cells": len(out), "query_unknown": 7296, "atlas_label_source": str(atlas),
                  "prediction_reload_exact": len(out), "epochs": [3, 3],
                  "agreement": agreement.to_dict("index"),
                  "query_composition_rows": len(composition)}, indent=2))
