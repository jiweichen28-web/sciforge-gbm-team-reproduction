"""独立参考与联合空间入口，支持本轮已训练模型的后验重导出。"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil
import tempfile

from train import (PUBLISHER, ad, check_counts, section, reference, fit,
                   Cell2location, RegressionModel, write_complete)
import numpy as np
import pandas as pd
import pyro
import scvi
import torch

SITE = "per_cluster_mu_fg"


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def signature_draws(model, data, out, draws, seed):
    pyro.set_rng_seed(seed)
    if draws < 32:
        raise ValueError("后验对照至少需要 32 draws")
    names = list(model.factor_names_)
    shape = (len(names), data.n_vars)
    tile = 64
    width = math.ceil(math.prod(shape) / tile) * tile
    needed = draws * width * 4
    if shutil.disk_usage(out).free < needed + 2**30:
        raise OSError(f"后验磁盘空间不足，需要约 {needed/2**30:.1f} GiB 及余量")
    with tempfile.TemporaryDirectory(prefix="reference-draws-", dir=out) as temporary:
        spool = np.memmap(Path(temporary) / "mu.bin", mode="w+", dtype="float32",
                         shape=(width // tile, draws, tile))
        actual = 0
        while actual < draws:
            requested = min(64, draws-actual)
            samples = model.sample_posterior(num_samples=requested, batch_size=10000,
                accelerator="cpu", return_sites=[SITE], return_samples=True, summary_fun={}
            )["posterior_samples"]
            mu = np.asarray(samples[SITE])
            if mu.shape != (requested, *shape):
                raise ValueError(f"后验实际批次形状不符 {mu.shape}")
            if not np.isfinite(mu).all() or (mu < 0).any():
                raise ValueError("后验抽样出现无效值")
            padded = np.zeros((requested, width), dtype=np.float32)
            padded[:, :math.prod(shape)] = mu.reshape(requested, -1)
            spool[:, actual:actual+requested] = padded.reshape(requested, -1, tile).transpose(1, 0, 2)
            actual += requested
            if actual % 512 == 0 or actual == draws:
                print(f"参考后验完成 {actual}/{draws} draws", flush=True)
        full = np.empty(width)
        short = np.empty(width)
        for i in range(width // tile):
            full[i*tile:(i+1)*tile] = np.quantile(spool[i], .05, axis=0)
            short[i*tile:(i+1)*tile] = np.quantile(spool[i, :32], .05, axis=0)
        full = full[:math.prod(shape)].reshape(shape)
        short = short[:math.prod(shape)].reshape(shape)
        del spool
    for name, values in [("signature", full), ("signature_first32", short)]:
        pd.DataFrame(values.T, index=data.var_names, columns=names).to_csv(out / (name+".tsv"), sep="\t")
    error = np.abs(short-full)
    positive = full > 0
    stats = dict(actual_draws=actual, comparison_draws=min(actual, 32),
                 median_abs=float(np.median(error)), p95_abs=float(np.quantile(error,.95)),
                 median_relative=float(np.median(error[positive]/full[positive])),
                 p95_relative=float(np.quantile(error[positive]/full[positive],.95)))
    return stats


def lock_new(path):
    path.mkdir(parents=True, exist_ok=False)


def ref_stage(args):
    lock_new(args.out)
    if args.diagnostic:
        from backend_probe import small_inputs
        data, _ = small_inputs()
    else:
        data = reference()
    if args.model:
        model_path = args.model.resolve()
        if not args.diagnostic:
            expected = (PUBLISHER.parents[1] / "b-full-runs/AT14/seed-0/reference/model").resolve()
            if model_path != expected or not (model_path.parent / "COMPLETE").is_file():
                raise ValueError("仅接受本轮已完成参考训练的模型路径")
    else:
        RegressionModel.setup_anndata(data, batch_key="sample", labels_key="annotation_granular")
        fit(RegressionModel(data), args.out, args.epochs, 32 if args.diagnostic else 10000, .002)
        model_path = (args.out / "model").resolve()
    pyro.clear_param_store()
    model = RegressionModel.load(model_path, adata=data, accelerator="cpu")
    stats = signature_draws(model, data, args.out, args.draws, args.seed)
    stats.update(model=str(model_path), model_sha256=digest(model_path/"model.pt"), diagnostic=args.diagnostic,
                 signature_sha256=digest(args.out/"signature.tsv"), seed=args.seed,
                 profile=args.profile, reference_epochs=args.epochs, reference_cells=data.n_obs)
    (args.out/"provenance.json").write_text(json.dumps(stats, indent=2)+"\n")
    write_complete(args.out)


def spatial_stage(args, *, authorized_epochs=6000, on_input=None):
    src = args.reference
    provenance = json.loads((src/"provenance.json").read_text())
    if not (src/"COMPLETE").exists() or provenance["diagnostic"] != args.diagnostic:
        raise ValueError("参考层未完成或诊断口径不符")
    previous_profile = provenance.get("profile", "tiny" if provenance["diagnostic"] else "formal")
    if previous_profile != args.profile:
        raise ValueError("参考输出与空间运行的配置类型不同")
    if args.full_short and (provenance["reference_epochs"] != 3 or provenance["reference_cells"] != 32488):
        raise ValueError("S05 要求本轮全尺寸 3 轮参考")
    if args.profile == "formal":
        from s06_reference import validate
        validate(src, PUBLISHER.parents[1] / "b-full-runs/AT14/seed-0/reference")
        if args.epochs != authorized_epochs or args.seed != 0:
            raise ValueError(f"This S06 entry requires seed 0 and {authorized_epochs} spatial epochs")
    if digest(src/"signature.tsv") != provenance["signature_sha256"]:
        raise ValueError("签名哈希发生变化")
    if digest(Path(provenance["model"])/"model.pt") != provenance["model_sha256"]:
        raise ValueError("参考模型哈希发生变化")
    lock_new(args.out)
    signature = pd.read_csv(src/"signature.tsv", sep="\t", index_col=0)
    paths = sorted((PUBLISHER/"visium/anndata").glob("AT14-*.h5ad"))
    assert len(paths) == 4
    frames = {}
    for path in paths:
        a = section(path)
        frames[path.stem] = a[:12, a.var_names.intersection(signature.index)].copy() if args.diagnostic else a
    data = ad.concat(frames, label="portal_section", join="inner", index_unique=None)
    assert data.n_obs == (48 if args.diagnostic else 13387)
    assert data.obs_names.is_unique and data.obs["sample"].nunique() == 4
    genes = signature.index.intersection(data.var_names)
    data = data[:, genes].copy()
    if args.profile == "formal":
        from s06_reference import SECTIONS
        if data.obs.portal_section.value_counts().to_dict() != SECTIONS or signature.shape[1] != 89:
            raise ValueError("S06 sections or state count differ")
    check_counts(data)
    if on_input is not None:
        on_input(data, signature, provenance)
    Cell2location.setup_anndata(data, batch_key="sample")
    model = Cell2location(data, cell_state_df=signature.loc[genes], N_cells_per_location=30, detection_alpha=200)
    fit(model, args.out, args.epochs, math.ceil(data.n_obs/4), .002)
    post = model.export_posterior(data, use_quantiles=True, add_to_obsm=["q05"],
                  sample_kwargs={"batch_size": 1024, "accelerator": "cpu"}).obsm["q05_cell_abundance_w_sf"]
    assert post.index.equals(data.obs_names) and np.isfinite(post).all().all() and post.ge(0).all().all()
    for name in frames:
        folder = args.out/name
        folder.mkdir()
        use = data.obs.portal_section.eq(name)
        data.obs.loc[use, ["sample","portal_section","array_row","array_col"]].to_csv(folder/"keys.tsv", sep="\t")
        post.loc[use].to_csv(folder/"posterior_q05.tsv.gz", sep="\t")
        write_complete(folder)
    (args.out/"provenance.json").write_text(json.dumps(dict(reference=str(src.resolve()),
        reference_sha256=provenance["signature_sha256"], reference_draws=provenance["actual_draws"],
        reference_model_sha256=provenance["model_sha256"], spatial_epochs=args.epochs,
        spots=data.n_obs, genes=len(genes), diagnostic=args.diagnostic, profile=args.profile),indent=2)+"\n")
    write_complete(args.out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="stage", required=True)
    ref = commands.add_parser("reference-only")
    ref.add_argument("--model", type=Path)
    ref.add_argument("--draws", type=int, default=10000)
    spatial = commands.add_parser("joint-spatial")
    spatial.add_argument("--reference", required=True, type=Path)
    for cmd, epochs in [(ref,400),(spatial,6000)]:
        cmd.add_argument("--out", type=Path, required=True)
        cmd.add_argument("--seed", type=int, default=0)
        cmd.add_argument("--epochs", type=int, default=epochs)
        profile = cmd.add_mutually_exclusive_group()
        profile.add_argument("--diagnostic", action="store_true")
        profile.add_argument("--full-short", action="store_true")
    args = parser.parse_args()
    args.profile = "tiny" if args.diagnostic else "full-short" if args.full_short else "formal"
    if args.full_short:
        if args.seed != 0 or (args.stage == "reference-only" and (args.epochs != 3 or args.model)):
            parser.error("S05 参考须种子 0 并独立训练 3 轮")
        if args.stage == "joint-spatial" and args.epochs not in (3, 35):
            parser.error("S05 联合空间轮数须为 3 或 35")
    torch.set_num_threads(1 if args.profile != "formal" else 3)
    scvi.settings.seed = args.seed
    pyro.set_rng_seed(args.seed)
    (ref_stage if args.stage == "reference-only" else spatial_stage)(args)


if __name__ == "__main__":
    main()
