"""AT14：只从公开计数训练，按种子训练 AT14 参考及四片联合空间模型。"""
import argparse
import gc
import json
import math
from datetime import datetime
import time
from pathlib import Path

import anndata as ad
import h5py
from scipy.sparse import csr_matrix, vstack
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyro
import scvi
import torch
from cell2location.models import Cell2location, RegressionModel
from cell2location.utils.filtering import filter_genes
from lightning.pytorch.callbacks import Callback, ModelCheckpoint

ROOT = Path(__file__).resolve().parents[3]
PUBLISHER = ROOT / "data/cache/public_sources/unpacked"


def check_counts(adata):
    values = adata.X.data
    if not np.isfinite(values).all() or (values < 0).any() or not np.equal(values, np.floor(values)).all():
        raise ValueError("输入 X 不是非负整数计数")


def count_rows(path, selected):
    # 用 HDF5 CSR 的连续行切片，避免加载全队列及私有 SciPy 索引接口。
    rows = np.flatnonzero(selected)
    if not len(rows):
        raise ValueError(f"{path.name} 无选中计数行")
    with h5py.File(path) as handle:
        x = handle["X"]
        if x.attrs["encoding-type"] != "csr_matrix":
            raise ValueError(f"{path.name} 需要 CSR 计数")
        blocks = []
        for run in np.split(rows, np.flatnonzero(np.diff(rows) > 1) + 1):
            ptr = x["indptr"][run[0]:run[-1]+2]
            start, end = int(ptr[0]), int(ptr[-1])
            blocks.append(csr_matrix((x["data"][start:end], x["indices"][start:end], ptr-start),
                                     shape=(len(run), x.attrs["shape"][1])))
    return vstack(blocks, format="csr")


def reference():
    path = PUBLISHER / "snrna/GBM_space_snRNA.h5ad"
    obj = ad.read_h5ad(path, backed="r")
    try:
        selected = obj.obs.donor_id.eq("AT14").to_numpy()
        obs = obj.obs.loc[selected, ["cell_id", "sample", "annotation_granular", "site_id"]].copy()
        var = obj.var[["SYMBOL", "ENSEMBL"]].copy()
        sample = ad.AnnData(X=count_rows(path, selected), obs=obs, var=var)
    finally:
        obj.file.close()
    assert sample.n_obs == 32488 and sample.obs.cell_id.is_unique
    check_counts(sample)
    sample.var_names = sample.var.SYMBOL.astype(str)
    sample = sample[:, ~sample.var_names.duplicated()].copy()
    keep = filter_genes(sample, cell_count_cutoff=100, cell_percentage_cutoff2=.5, nonz_mean_cutoff=1.1)
    return sample[:, keep].copy()


def section(path):
    obj = ad.read_h5ad(path, backed="r")
    try:
        obs = obj.obs.copy()
        use = obs.in_tissue.eq(1).to_numpy()
        data = ad.AnnData(X=count_rows(path, use), obs=obs.loc[use].copy(), var=obj.var.copy(),
                          obsm={"spatial": obj.obsm["spatial"][use]})
    finally:
        obj.file.close()
    assert data.obs_names.is_unique and data.obs.sample_name.eq(path.stem).all()
    assert not data.obs[["array_row", "array_col"]].duplicated().any()
    data = data[:, data.var.feature_types.eq("Gene Expression")].copy()
    check_counts(data)
    data = data[:, ~data.var_names.str.startswith("MT-") & ~data.var_names.duplicated()].copy()
    return data


class EpochTrace(Callback):
    def __init__(self, directory):
        self.path = directory / "epoch.tsv"
        self.clock = directory / "epoch_wallclock.tsv"

    def on_train_epoch_start(self, trainer, module):
        self.started = time.monotonic()

    def on_fit_start(self, trainer, module):
        with self.clock.open("x") as handle:
            handle.write("epoch\tfinished_at\twall_seconds\n")

    def on_train_epoch_end(self, trainer, module):
        elapsed = time.monotonic() - self.started
        with self.clock.open("a") as handle:
            handle.write(f"{trainer.current_epoch + 1}\t{datetime.now().astimezone().isoformat()}\t{elapsed:.6f}\n")
        metrics = {key: float(val.detach().cpu()) for key, val in trainer.callback_metrics.items()}
        with self.path.open("a") as handle:
            handle.write(f"{trainer.current_epoch + 1}\t{json.dumps(metrics)}\n")


def fit(model, folder, epochs, batch, lr):
    folder.mkdir(parents=True, exist_ok=True)
    history = folder / "epoch.tsv"
    if history.exists():
        history.rename(folder / f"epoch.previous-{history.stat().st_mtime_ns}.tsv")
    history.write_text("epoch\tmetrics_json\n")
    clock = folder / "epoch_wallclock.tsv"
    if clock.exists():
        clock.rename(folder / f"epoch_wallclock.previous-{clock.stat().st_mtime_ns}.tsv")
    checkpoint = ModelCheckpoint(dirpath=folder / "checkpoints", save_last=True, save_top_k=1,
                                 every_n_epochs=min(epochs, 10), save_on_train_epoch_end=True)
    model.train(max_epochs=epochs, batch_size=batch, train_size=1, lr=lr,
                accelerator="cpu", device=1, enable_progress_bar=False,
                callbacks=[EpochTrace(folder), checkpoint], enable_checkpointing=True,
                default_root_dir=folder, log_every_n_steps=1)
    for name, table in (model.history or {}).items():
        table.to_csv(folder / f"{name}.tsv", sep="\t")
    model.save(folder / "model", overwrite=True)
    if model.history:
        model.plot_history()
        plt.savefig(folder / "training.png", dpi=140)
        plt.close("all")


def write_complete(folder):
    (folder / "COMPLETE").write_text("后验输出已完成\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--reference-epochs", type=int, default=400)
    parser.add_argument("--spatial-epochs", type=int, default=6000)
    parser.add_argument("--reference-samples", type=int, default=32)
    args = parser.parse_args()
    torch.set_num_threads(3)
    scvi.settings.seed = args.seed
    pyro.set_rng_seed(args.seed)
    ref = args.out / f"seed-{args.seed}" / "reference"
    ref.mkdir(parents=True, exist_ok=True)
    configuration = {**vars(args), "out": str(args.out), "device": "cpu"}
    config_path = ref.parent / "config.json"
    if config_path.exists() and json.loads(config_path.read_text()) != configuration:
        raise ValueError("该种子目录已绑定其他参数")
    config_path.write_text(json.dumps(configuration, indent=2) + "\n")
    if not (ref / "COMPLETE").exists():
        print("开始构建 AT14 参考", flush=True)
        data = reference()
        print(f"参考输入 {data.shape}", flush=True)
        data.obs.groupby(["site_id", "sample", "annotation_granular"], observed=True).size().to_csv(
            ref / "denominators.tsv", sep="\t")
        RegressionModel.setup_anndata(data, batch_key="sample", labels_key="annotation_granular")
        model = RegressionModel(data)
        fit(model, ref, args.reference_epochs, 10000, .002)
        data = model.export_posterior(data, sample_kwargs={
            "num_samples": args.reference_samples, "batch_size": 10000, "accelerator": "cpu"})
        cols = [f"q05_per_cluster_mu_fg_{name}" for name in data.uns["mod"]["factor_names"]]
        signature = data.varm["q05_per_cluster_mu_fg"][cols].copy()
        signature.columns = data.uns["mod"]["factor_names"]
        signature.to_csv(ref / "signature.tsv", sep="\t")
        write_complete(ref)
        del data, model
        gc.collect()
    signature = pd.read_csv(ref / "signature.tsv", sep="\t", index_col=0)
    vis = sorted((PUBLISHER / "visium/anndata").glob("AT14-*.h5ad"))
    assert len(vis) == 4
    joint = ref.parent / "joint-spatial"
    if (joint / "COMPLETE").exists():
        return
    print("开始 AT14 四片联合空间模型", flush=True)
    pyro.clear_param_store()
    pyro.set_rng_seed(args.seed)
    sections = {path.stem: section(path) for path in vis}
    data = ad.concat(sections, label="portal_section", join="inner", index_unique=None)
    assert data.n_obs == 13387 and data.obs_names.is_unique
    assert data.obs["sample"].nunique() == 4
    genes = signature.index.intersection(data.var_names)
    data = data[:, genes].copy()
    print(f"联合空间输入 {data.shape}", flush=True)
    joint.mkdir(parents=True, exist_ok=True)
    data.obs[["sample", "portal_section", "array_row", "array_col"]].to_csv(
        joint / "keys.tsv", sep="\t")
    Cell2location.setup_anndata(data, batch_key="sample")
    model = Cell2location(data, cell_state_df=signature.loc[genes], N_cells_per_location=30, detection_alpha=200)
    fit(model, joint, args.spatial_epochs, math.ceil(data.n_obs / 4), .002)
    data = model.export_posterior(data, use_quantiles=True,
                                  sample_kwargs={"batch_size": 1024, "accelerator": "cpu"})
    abundance = data.obsm["q05_cell_abundance_w_sf"].copy()
    for name in sections:
        folder = ref.parent / name
        folder.mkdir(parents=True, exist_ok=True)
        mask = data.obs.portal_section.eq(name)
        data.obs.loc[mask, ["sample", "portal_section", "array_row", "array_col"]].to_csv(
            folder / "keys.tsv", sep="\t")
        abundance.loc[mask].to_csv(folder / "posterior_q05.tsv.gz", sep="\t")
        (folder / "checkpoint_path.txt").write_text("../joint-spatial/checkpoints/last.ckpt\n")
        write_complete(folder)
    write_complete(joint)


if __name__ == "__main__":
    main()
