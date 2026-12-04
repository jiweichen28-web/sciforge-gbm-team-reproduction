"""隔离的小计数 CPU/MPS 诊断，使用正式模型及后验接口。"""
import argparse
import json
from pathlib import Path
import time

from train import PUBLISHER, ad, count_rows, check_counts, section, Cell2location, RegressionModel
import numpy as np
import pandas as pd
import pyro
import scvi
import torch


def small_inputs():
    vis = section(sorted((PUBLISHER / "visium/anndata").glob("AT14-*.h5ad"))[0])
    path = PUBLISHER / "snrna/GBM_space_snRNA.h5ad"
    ref = ad.read_h5ad(path, backed="r")
    try:
        obs = ref.obs
        labels = obs.loc[obs.donor_id.eq("AT14"), "annotation_granular"].value_counts().head(3).index
        selected = obs.loc[obs.donor_id.eq("AT14") & obs.annotation_granular.isin(labels)].groupby(
            "annotation_granular", observed=True).head(32)
        mask = obs.index.isin(selected.index)
        reference = ad.AnnData(count_rows(path, mask), obs=obs.loc[mask, ["sample", "annotation_granular"]].copy(),
                               var=ref.var.copy())
    finally:
        ref.file.close()
    reference.var_names = reference.var.SYMBOL.astype(str)
    reference = reference[:, ~reference.var_names.duplicated()].copy()
    common = reference.var_names.intersection(vis.var_names)
    reference = reference[:, common]
    depth = np.asarray(reference.X.sum(axis=0)).ravel()
    genes = common[np.argsort(-depth, kind="stable")[:128]]
    return reference[:, genes].copy(), vis[:48, genes].copy()


def fit(model, backend, path, batch, layer):
    start = time.monotonic()
    model.train(max_epochs=3, batch_size=batch, train_size=1, lr=.002,
                accelerator=backend, device=1, default_root_dir=path, enable_progress_bar=False,
                enable_checkpointing=False)
    elapsed = time.monotonic() - start
    result = model.history["elbo_train"]
    assert len(result) == 3 and np.isfinite(result.to_numpy(dtype=float)).all()
    result.to_csv(path / f"{layer}_epoch.tsv", sep="\t")
    return elapsed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("backend", choices=["cpu", "mps"])
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    torch.set_num_threads(1)
    scvi.settings.seed = 47
    pyro.set_rng_seed(47)
    reference, spatial = small_inputs()
    for name, data in [("reference", reference), ("spatial", spatial)]:
        check_counts(data)
        pd.Series(data.obs_names).to_csv(args.out / f"{name}_keys.tsv", sep="\t", index=False)
        pd.Series(data.var_names).to_csv(args.out / f"{name}_genes.tsv", sep="\t", index=False)
    RegressionModel.setup_anndata(reference, batch_key="sample", labels_key="annotation_granular")
    model = RegressionModel(reference)
    ref_s = fit(model, args.backend, args.out, 32, "reference")
    reference = model.export_posterior(reference, sample_kwargs={
        "num_samples": 32, "batch_size": 32, "accelerator": args.backend})
    names = reference.uns["mod"]["factor_names"]
    inf = reference.varm["q05_per_cluster_mu_fg"][[f"q05_per_cluster_mu_fg_{n}" for n in names]].copy()
    inf.columns = names
    assert np.isfinite(inf).all().all() and inf.ge(0).all().all()
    inf.to_csv(args.out / "signature_q05.tsv", sep="\t")
    pyro.clear_param_store()
    pyro.set_rng_seed(47)
    Cell2location.setup_anndata(spatial, batch_key="sample")
    spatial_model = Cell2location(spatial, cell_state_df=inf, N_cells_per_location=30, detection_alpha=200)
    sp_s = fit(spatial_model, args.backend, args.out, 12, "spatial")
    x = spatial_model.export_posterior(spatial, use_quantiles=True, add_to_obsm=["q05"],
                                       sample_kwargs={"batch_size": 24, "accelerator": args.backend})
    post = x.obsm["q05_cell_abundance_w_sf"]
    assert post.shape == (48, 3) and np.isfinite(post).all().all() and post.ge(0).all().all()
    post.to_csv(args.out / "spatial_q05.tsv", sep="\t")
    (args.out / "complete.json").write_text(json.dumps(dict(backend=args.backend, reference_seconds=ref_s,
        spatial_seconds=sp_s, reference=reference.shape, spatial=spatial.shape)) + "\n")


if __name__ == "__main__":
    main()
