"""用现有 48 点四片诊断检验跨进程续训。"""
from pathlib import Path
import argparse
import math

from train import ad, Cell2location, section, PUBLISHER, EpochTrace, check_counts
from pyro_resume import checkpoint_args
import numpy as np
import pandas as pd
import pyro
import scvi
import torch


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("signature", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--epochs", type=int, required=True)
    parser.add_argument("--resume", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    torch.set_num_threads(1)
    scvi.settings.seed = 0
    pyro.set_rng_seed(0)
    sig = pd.read_csv(args.signature, sep="\t", index_col=0)
    sections = {}
    for path in sorted((PUBLISHER/"visium/anndata").glob("AT14-*.h5ad")):
        a = section(path)
        sections[path.stem] = a[:12, a.var_names.intersection(sig.index)].copy()
    data = ad.concat(sections, label="portal_section", join="inner", index_unique=None)
    assert data.shape == (48, 128)
    check_counts(data)
    Cell2location.setup_anndata(data, batch_key="sample")
    model = Cell2location(data, cell_state_df=sig.loc[data.var_names], N_cells_per_location=30, detection_alpha=200)
    batch_size = math.ceil(data.n_obs/4)
    options = checkpoint_args(model, args.out/"checkpoints", 5, args.resume, batch_size=batch_size)
    (args.out/"epoch.tsv").write_text("epoch\tmetrics_json\n")
    options["callbacks"].insert(0, EpochTrace(args.out))
    model.train(max_epochs=args.epochs, batch_size=batch_size, train_size=1, lr=.002,
                accelerator="cpu", device=1, enable_progress_bar=False, default_root_dir=args.out, **options)
    model.history["elbo_train"].to_csv(args.out/"elbo.tsv", sep="\t")
    post = model.export_posterior(data, use_quantiles=True, add_to_obsm=["q05"],
                sample_kwargs={"batch_size": 24, "accelerator": "cpu"}).obsm["q05_cell_abundance_w_sf"]
    assert np.isfinite(post).all().all()
    post.to_csv(args.out/"q05.tsv", sep="\t")


if __name__ == "__main__":
    main()
