"""Fit an independent short SCVI/SCANVI run on verified three-modality count shards.

Inputs are finalized publisher count H5AD shards and their JSON provenance.
Each H5AD X stores the publisher counts layer. Query predictions are used only
for a post-fit agreement table; phase is unavailable in these shard exports.
"""
import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

ATLAS = "GBM-space"
STUDIES = {ATLAS: 16, "parse_data": 8, "xenium_GFP_data": 49}


def inventory(source, frozen=None):
    entries = []
    if frozen is None:
        paths = sorted(source.glob("*.h5ad"))
    else:
        expected = pd.read_csv(frozen, sep="\t", dtype=str).set_index("file").sha256.to_dict()
        paths = [source/name for name in sorted(expected)]
    for path in paths:
        manifest = path.with_suffix(".json")
        if not manifest.is_file():
            continue
        spec = json.loads(manifest.read_text())
        assert spec["source_layer"] == "layers/counts"
        assert spec["source_bytes"] == 40815560940
        assert spec["study"] in STUDIES
        if frozen is not None:
            assert spec["sha256"] == expected[path.name]
        entries.append((path, spec))
    if frozen is not None:
        assert len(entries) == len(expected)
    return entries


def load_shards(ad, entries, atlas_path):
    with h5py.File(atlas_path) as h:
        obs = h["obs"]
        labels = obs["annotation_coarse"]
        atlas = pd.DataFrame({"label": pd.Categorical.from_codes(labels["codes"][:],
                                  labels["categories"].asstr()[:]),
                              "batch": pd.Categorical.from_codes(obs["sample/codes"][:],
                                  obs["sample/categories"].asstr()[:])},
                             index=pd.Index(obs["cell_id"].asstr()[:]))
    assert atlas.index.is_unique
    shards, diagnostics = [], []
    for path, spec in entries:
        study, batch = spec["study"], spec["batch"]
        with path.open("rb") as f:
            assert hashlib.file_digest(f,"sha256").hexdigest() == spec["sha256"], path
        sample = ad.read_h5ad(path)
        counts = csr_matrix(sample.X)
        data = counts.data
        assert np.isfinite(data).all() and (data >= 0).all() and (data == np.floor(data)).all()
        assert list(counts.shape) == spec["matrix_shape"] and counts.nnz == spec["nonzero"]
        assert sample.var_names.is_unique and 0 < sample.n_obs <= 128
        assert sample.obs.study.eq(study).all() and sample.obs.batch_category.eq(batch).all()
        fields = sample.obs[["cell_id","publisher_row"]].copy()
        assert fields.notna().all().all()
        assert fields.publisher_row.to_list() == spec["publisher_rows"]
        fields["cell_id"] = fields.cell_id.astype(str)
        assert fields.cell_id.ne("").all() and fields.cell_id.is_unique
        fields["batch_category"] = batch
        fields["study"] = study
        if study == ATLAS:
            ref = atlas.loc[fields.cell_id]
            assert ref.batch.eq(batch).all() and ref.label.notna().all()
            fields["label"] = ref.label.astype(str).to_numpy()
        else:
            fields["label"] = "Unknown"
        fields.index = pd.Index([f"{study}|{batch}|{value}" for value in fields.cell_id])
        if "predictions" in sample.obs:
            comparison = pd.Series(sample.obs.predictions.to_numpy(), index=fields.index)
            diagnostics.append(comparison.rename("publisher_prediction"))
        shards.append(ad.AnnData(X=counts.astype("float32"), obs=fields, var=sample.var.iloc[:,0:0].copy()))
    combined = ad.concat(shards, join="inner")
    assert combined.n_vars > 0 and combined.obs_names.is_unique and combined.obs.publisher_row.is_unique
    assert np.asarray(combined.X.sum(axis=1)).min() > 0
    published = pd.concat(diagnostics) if diagnostics else pd.Series(dtype=str, name="publisher_prediction")
    return combined, published


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("atlas", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--scvi-epochs", type=int, default=3)
    p.add_argument("--scanvi-epochs", type=int, default=3)
    p.add_argument("--check-only", action="store_true")
    p.add_argument("--inventory", type=Path, help="Replay an earlier frozen shard inventory")
    a = p.parse_args()
    assert a.scvi_epochs > 0 and a.scanvi_epochs > 0
    import anndata as ad

    entries = inventory(a.source, a.inventory)
    a.out.mkdir(exist_ok=True, parents=True)
    if not entries:
        p.error("No finalized shard with JSON provenance")
    declared_keys = {(spec["study"],spec["batch"]) for _,spec in entries}
    assert len(declared_keys) == len(entries)
    observed = {study:sum(s == study for s,_ in declared_keys) for study in STUDIES}
    if not a.check_only and observed != STUDIES:
        p.error(f"Incomplete three-modality inventory: observed {observed}, expected {STUDIES}")
    combined, published = load_shards(ad, entries, a.atlas)
    pd.DataFrame([(f.name, spec["study"], spec["batch"], spec["sha256"])
                  for f,spec in entries], columns=["file","study","batch","sha256"]).to_csv(
                      a.out/"inputs.tsv",sep="\t",index=False)
    coverage = combined.obs.groupby(["study","batch_category"], observed=True).size()
    coverage.rename("n_cells").to_csv(a.out/"coverage.tsv",sep="\t")
    audit = {"cells":combined.n_obs, "features":combined.n_vars, "batches":len(coverage),
             "counts_umi":int(combined.X.sum(dtype="int64")), "seed":a.seed,
             "scvi_epochs_requested":a.scvi_epochs, "scanvi_epochs_requested":a.scanvi_epochs,
             "observed_batches":observed, "includes_phase_covariate":False,
             "training_complete":False}
    (a.out/"audit.json").write_text(json.dumps(audit,indent=2)+"\n")
    print(json.dumps(audit), flush=True)
    if a.check_only:
        return
    import scvi
    import torch
    from scvi.model import SCANVI, SCVI

    torch.set_num_threads(1)
    scvi.settings.seed = a.seed
    SCVI.setup_anndata(combined, batch_key="batch_category", labels_key="label",
                       categorical_covariate_keys=["study"])
    model = SCVI(combined, n_hidden=1024, n_layers=2, n_latent=50, gene_likelihood="nb",
                 dispersion="gene-batch", use_observed_lib_size=True)
    model.train(max_epochs=a.scvi_epochs, batch_size=256, accelerator="cpu", devices=1,
                train_size=.99)
    model.save(a.out/"scvi")
    classifier = SCANVI.from_scvi_model(model, unlabeled_category="Unknown")
    classifier.train(max_epochs=a.scanvi_epochs, batch_size=256, accelerator="cpu", devices=1)
    classifier.save(a.out/"scanvi")
    for name, fitted in (("scvi",model),("scanvi",classifier)):
        history = pd.concat(fitted.history,axis=1)
        history.to_csv(a.out/f"{name}_history.tsv",sep="\t")
    predictions = combined.obs[["study","batch_category","cell_id","publisher_row","label"]].copy()
    predictions["independent_prediction"] = classifier.predict()
    predictions.join(published).to_csv(a.out/"predictions.tsv",sep="\t")
    audit["training_complete"] = True
    audit["scvi_version"] = scvi.__version__
    (a.out/"audit.json").write_text(json.dumps(audit,indent=2)+"\n")


if __name__ == "__main__":
    main()
