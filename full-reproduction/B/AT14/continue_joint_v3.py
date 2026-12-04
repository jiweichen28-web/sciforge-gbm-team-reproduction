"""Supervise the single official 32-draw spatial continuation and its downstream NMF."""
import fcntl
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

from s06_reference import SECTIONS, digest, epoch_numbers, protect, signature, validate

ROOT = Path(__file__).resolve().parents[3]
RUN = ROOT / "data/cache/b-full-runs"
SEED = RUN / "AT14/seed-0"
REF = SEED / "reference"
BOUND = SEED / "reference-official32-v3"
NEW = SEED / "joint-spatial-official32-v3"
LEGACY = SEED / "joint-spatial"
TRAIN_LOG = RUN / "AT14-seed0.log"
HERE = Path(__file__).resolve().parent
KEY_COLS = ["sample", "portal_section", "array_row", "array_col"]


def process(pid):
    result = subprocess.run(["ps", "-p", str(pid), "-o", "command="], capture_output=True, text=True)
    return result.stdout.strip()


def call(script, *args, **kwargs):
    return subprocess.Popen([sys.executable, "-u", str(script), *map(str, args)], cwd=ROOT, **kwargs)


def inspect_spatial(signature_path):
    import anndata as ad
    import pandas as pd

    sig = signature(signature_path, 89)
    keys, gene_sets = {}, []
    source = ROOT / "data/cache/public_sources/unpacked/visium/anndata"
    for name, expected in SECTIONS.items():
        obj = ad.read_h5ad(source / f"{name}.h5ad", backed="r")
        try:
            obs = obj.obs.loc[obj.obs.in_tissue.eq(1), ["sample", "sample_name", "array_row", "array_col"]]
            assert len(obs) == expected and obs.index.is_unique and obs["sample"].nunique() == 1
            assert obs.sample_name.eq(name).all() and not obs[["array_row", "array_col"]].duplicated().any()
            keys[name] = obs.drop(columns="sample_name").assign(portal_section=name)[KEY_COLS]
            vars_ = obj.var.loc[obj.var.feature_types.eq("Gene Expression")].index
            gene_sets.append({gene for gene in vars_ if not gene.startswith("MT-")})
            states = set(obj.var_names[obj.var.feature_types.eq("Cell state abundances")])
            states = {s.removesuffix(" (cell state)") if s.startswith("Hypoxic ") else s for s in states}
            assert set(sig.columns) == states
        finally:
            obj.file.close()
    combined = pd.concat(keys.values())
    assert len(combined) == 13387 and combined.index.is_unique and combined["sample"].nunique() == 4
    genes = [gene for gene in sig.index if all(gene in group for group in gene_sets)]
    assert genes
    print(f"Spatial input: {len(keys)} sections, {len(combined)} spots, {len(sig.columns)} states, "
          f"{len(genes)} intersecting genes", flush=True)
    return keys, genes


def seal_spatial(spatial, sections_root, record, keys, genes, route):
    import numpy as np
    import pandas as pd

    validate(BOUND, REF)
    assert (spatial / "COMPLETE").is_file()
    assert epoch_numbers(spatial / "epoch.tsv") == list(range(1, 6001))
    if route == "new":
        prov = json.loads((spatial / "provenance.json").read_text())
        assert prov["reference_draws"] == 32 and prov["reference_sha256"] == record["signature_sha256"]
        assert prov["reference_model_sha256"] == record["model_sha256"] and prov["genes"] == len(genes)
    manifest = {}
    paths = set(sections_root.glob("*/posterior_q05.tsv.gz"))
    if paths != {sections_root / name / "posterior_q05.tsv.gz" for name in keys}:
        raise ValueError("NMF input directory does not contain exactly the four sealed posteriors")
    for name, expected in keys.items():
        folder = sections_root / name
        keyfile, posterior = folder / "keys.tsv", folder / "posterior_q05.tsv.gz"
        actual = pd.read_csv(keyfile, sep="\t", index_col=0)
        pd.testing.assert_frame_equal(actual.sort_index(), expected.sort_index(), check_dtype=False)
        post = pd.read_csv(posterior, sep="\t", index_col=0)
        assert (folder / "COMPLETE").is_file() and actual.index.equals(post.index)
        assert list(post.columns) == ["q05cell_abundance_w_sf_" + s for s in record["states"]]
        assert np.isfinite(post).all().all() and post.ge(0).all().all()
        for path in (keyfile, posterior):
            manifest[str(path)] = digest(path)
    manifest[str(spatial / "model/model.pt")] = digest(spatial / "model/model.pt")
    note = dict(route=route, reference_draws=32, reference_sha256=record["signature_sha256"],
                reference_model_sha256=record["model_sha256"], spatial_epochs=6000,
                spots=sum(map(len, keys.values())), states=89, intersecting_genes=genes,
                posterior_mode="analytic q05; CPU export batch 1024", sha256=manifest)
    target = spatial / "s06-audit.json"
    with target.open("x") as file:
        json.dump(note, file, indent=2)
    sha_check(manifest)


def sha_check(manifest):
    if any(digest(Path(name)) != value for name, value in manifest.items()):
        raise ValueError("Sealed spatial fingerprints changed before NMF")


def select_writer(pid):
    """Observe the live code's post-reference branch before starting another writer."""
    while True:
        tail = TRAIN_LOG.read_text(errors="replace")
        if LEGACY.exists() or "开始 AT14 四片联合空间模型" in tail:
            return "legacy-joint"
        single = [SEED / name for name in SECTIONS if (SEED / name).exists()]
        if single:
            command = process(pid)
            if "full-reproduction/B/AT14/train.py" in command:
                os.kill(pid, signal.SIGTERM)
                while "full-reproduction/B/AT14/train.py" in process(pid):
                    time.sleep(1)
            return "intercepted-single"
        if not process(pid):
            return "legacy-exited-before-spatial"
        if "full-reproduction/B/AT14/train.py" not in process(pid):
            raise RuntimeError("Unexpected reference process identity")
        time.sleep(2)


def main():
    with (RUN / "s06-joint-writer.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        pid = int((RUN / "AT14-seed0.pid").read_text())
        print(f"Unique S06 supervisor PID {os.getpid()}; observing reference PID {pid}", flush=True)
        while not (REF / "COMPLETE").is_file():
            if "full-reproduction/B/AT14/train.py" not in process(pid):
                raise RuntimeError("400-epoch reference writer exited without completion")
            time.sleep(2)
        protect(REF, BOUND)
        record = validate(BOUND, REF)
        route = select_writer(pid)
        print(f"Verified legacy post-reference route: {route}", flush=True)
        keys, genes = inspect_spatial(BOUND / "signature.tsv")

        if route == "legacy-joint":
            spatial, sections_root, writer = LEGACY, SEED, None
        else:
            spatial = sections_root = NEW
            writer = call(HERE / "stages.py", "joint-spatial", "--reference", BOUND,
                          "--out", spatial, "--epochs", 6000, pass_fds=(lock.fileno(),))
            print(f"Official spatial writer PID {writer.pid}", flush=True)

        with (RUN / "AT14-s06-compare-v3.log").open("x") as log:
            comparison = call(HERE / "compare_s06_draws.py", REF, BOUND, SEED / "reference-10000-comparison-v3",
                              stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
        print(f"Independent signature-only comparison PID {comparison.pid}", flush=True)
        if writer is not None:
            if writer.wait():
                raise RuntimeError("Official spatial writer failed")
            route = "new"
        else:
            while not (spatial / "COMPLETE").is_file():
                if "full-reproduction/B/AT14/train.py" not in process(pid):
                    raise RuntimeError("Adopted joint writer exited before completion")
                time.sleep(10)
        seal_spatial(spatial, sections_root, record, keys, genes, route)
        nmf = RUN / "NMF-AT14-official32-v3"
        nmf.mkdir()
        search = call(ROOT / "full-reproduction/B/NMF/search.py", sections_root, nmf)
        if search.wait():
            raise RuntimeError("Official spatial NMF failed")


if __name__ == "__main__":
    main()
