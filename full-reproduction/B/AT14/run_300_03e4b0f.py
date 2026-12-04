"""Launch the explicitly authorized, independent AT14 300-epoch run."""
import argparse
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import pandas as pd
import pyro
import scvi
import torch

from s06_reference import SECTIONS, digest, epoch_numbers, validate
import stages
import train

ROOT = Path(__file__).resolve().parents[3]
SEED = ROOT / "data/cache/b-full-runs/AT14/seed-0"
OUT = SEED / "joint-spatial-300-03e4b0f"
REF = SEED / "reference-official32-v3"
TASK = ROOT / "full-reproduction/incoming/task-B-S06-AT14-300-03e4b0f.md"
REFERENCE_SHA = "8169aced2b5854430476020036b8c68ada3bf03aaa1fbddd0bc9d279de02051d"
CHECKPOINT_SHA = "627b123d8af272450d796a2cc653b430b135e3729b878ab57d15fc87880ac5bb"


def main():
    argparse.ArgumentParser(description=__doc__).parse_args()
    record = validate(REF, SEED / "reference")
    assert record["signature_sha256"] == REFERENCE_SHA
    old = SEED / "joint-spatial-early-protected/epoch=309-step=1240.ckpt"
    if digest(old) != CHECKPOINT_SHA:
        raise ValueError("Protected 310-epoch checkpoint digest differs")
    paths = sorted((train.PUBLISHER / "visium/anndata").glob("AT14-*.h5ad"))
    assert {p.stem for p in paths} == set(SECTIONS)
    inputs = [*paths, TASK, REF / "signature.tsv", REF / "provenance.json",
              SEED / "reference/model/model.pt", SEED / "config.json", old]
    code = [Path(p) for p in (__file__, stages.__file__, train.__file__)]
    code.append(Path(__file__).with_name("s06_reference.py"))
    manifest = {str(p.resolve()): digest(p) for p in inputs + code}

    def input_ready(data, signature, _):
        assert data.shape == (13387, 12338) and signature.shape[1] == 89
        keys = data.obs[["sample", "portal_section", "array_row", "array_col"]]
        assert keys.index.is_unique and not keys.duplicated(["sample", "array_row", "array_col"]).any()
        keys.to_csv(OUT / "input-spot-keys.tsv", sep="\t", index_label="spot_id")
        pd.Series(data.var_names, name="gene").to_csv(OUT / "input-gene-keys.tsv", sep="\t", index=False)
        pd.Series(signature.columns, name="state").to_csv(OUT / "input-state-keys.tsv", sep="\t", index=False)
        for file in OUT.glob("input-*-keys.tsv"):
            manifest[str(file)] = digest(file)
        (OUT / "input.sha256").write_text("".join(f"{sha}  {name}\n" for name, sha in sorted(manifest.items())))
        config = dict(pid=__import__("os").getpid(), argv=[sys.executable, *sys.argv], seed=0,
                      reference_sha256=REFERENCE_SHA, reference_draws=32, spatial_epochs=300,
                      sections=SECTIONS, samples=keys.groupby("portal_section", observed=True)["sample"].first().to_dict(),
                      spots=13387, genes=12338, states=89, optimizer_lr=.002, batch_size=3347,
                      N_cells_per_location=30, detection_alpha=200, train_size=1,
                      fit_device="cpu", export_mode="q05 quantile", export_batch_size=1024,
                      output=str(OUT), from_scratch=True)
        (OUT / "launch.json").write_text(json.dumps(config, indent=2) + "\n")
        (OUT / "INPUT_READY").touch()
        print(json.dumps(config), flush=True)

    torch.set_num_threads(3)
    scvi.settings.seed = 0
    pyro.set_rng_seed(0)
    args = SimpleNamespace(reference=REF, diagnostic=False, full_short=False, profile="formal",
                           out=OUT, epochs=300, seed=0)
    stages.spatial_stage(args, authorized_epochs=300, on_input=input_ready)
    assert epoch_numbers(OUT / "epoch.tsv") == list(range(1, 301))
    assert epoch_numbers(OUT / "epoch_wallclock.tsv") == list(range(1, 301))
    output = [OUT / p for p in ("model/model.pt", "checkpoints/last.ckpt", "epoch.tsv", "epoch_wallclock.tsv",
                                "elbo_train.tsv", "provenance.json", "launch.json", "input.sha256")]
    for name in SECTIONS:
        folder = OUT / name
        assert (folder / "COMPLETE").is_file()
        output.extend(folder / file for file in ("keys.tsv", "posterior_q05.tsv.gz", "COMPLETE"))
    (OUT / "output.sha256").write_text("".join(f"{digest(p)}  {p.relative_to(OUT)}\n" for p in output))
    (OUT / "S06_300_VERIFIED").touch()


if __name__ == "__main__":
    main()
