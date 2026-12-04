"""Export the paper-size sensitivity signature without entering a spatial fit."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import time

from s06_reference import digest, signature, validate


def wait_for_ram():
    while True:
        reading = subprocess.run(["memory_pressure", "-Q"], capture_output=True, text=True, check=True)
        free = re.search(r"System-wide memory free percentage:\s+(\d+)%", reading.stdout)
        if not free:
            raise RuntimeError("Cannot read the machine memory pressure")
        if int(free[1]) >= 50:
            return
        time.sleep(60)


def main(original, bound, out, diagnostic):
    record = validate(bound, original, diagnostic=diagnostic)
    if not diagnostic:
        wait_for_ram()
    import numpy as np
    import pyro
    import torch
    from stages import signature_draws, RegressionModel, reference

    torch.set_num_threads(1)
    if diagnostic:
        from backend_probe import small_inputs
        data, _ = small_inputs()
    else:
        data = reference()
    out.mkdir(parents=True)
    model = RegressionModel.load(record["model"], adata=data, accelerator="cpu")
    official = signature(bound / "signature.tsv", len(record["states"]))
    if list(data.var_names) != list(official.index) or list(model.factor_names_) != list(official):
        raise ValueError("Reference model and official signature keys differ")

    pyro.set_rng_seed(record["seed"])
    exported = model.export_posterior(data, add_to_varm=["q05"], sample_kwargs={
        "num_samples": 32, "batch_size": 10000, "accelerator": "cpu"})
    has_detection = "detection_y_c" in model.samples["post_sample_q05"]
    if has_detection:
        raise ValueError("Official detection scaling present; revalidate tiled estimator before export")
    official_replay = exported.varm["q05_per_cluster_mu_fg"].loc[
        official.index, [f"q05_per_cluster_mu_fg_{s}" for s in official]]
    stats = signature_draws(model, data, out, 10000, record["seed"])
    first = signature(out / "signature_first32.tsv", len(official.columns))
    np.testing.assert_allclose(first, official_replay, rtol=1e-6, atol=1e-8)
    extended = signature(out / "signature.tsv", len(official.columns))
    assert official.index.equals(extended.index) and official.columns.equals(extended.columns)
    delta = (extended - official).abs()
    positive = official > 0
    relative = (delta / official.where(positive)).to_numpy()
    stats.update(spatial_fit=False, seed=record["seed"], batch_size=10000, draws_per_chunk=64,
                 quantile=.05, quantile_method="numpy linear on float32 draw spool",
                 detection_y_c=has_detection, official_replay_vs_tiled_first32_max_abs=float(
                     np.max(np.abs(first.to_numpy() - official_replay.to_numpy()))),
                 model_sha256=record["model_sha256"], official32_sha256=record["signature_sha256"],
                 signature_sha256=digest(out / "signature.tsv"), first32_sha256=digest(out / "signature_first32.tsv"),
                 missing_genes=0, missing_states=0, median_abs_vs_official32=float(np.median(delta)),
                 p95_abs_vs_official32=float(np.quantile(delta, .95)),
                 median_relative_vs_official32=float(np.nanmedian(relative)),
                 p95_relative_vs_official32=float(np.nanquantile(relative, .95)))
    validate(bound, original, diagnostic=diagnostic)
    (out / "provenance.json").write_text(json.dumps(stats, indent=2) + "\n")
    (out / "COMPLETE").touch()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "bound", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--diagnostic", action="store_true")
    main(**vars(parser.parse_args()))
