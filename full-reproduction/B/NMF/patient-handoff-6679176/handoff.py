"""Isolated S03 writer candidate. CLI writes only frozen small fixtures."""
import argparse
from contextlib import contextmanager
import fcntl
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from sklearn.decomposition import NMF
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import search
from publisher import ROOT, SOURCE, published

RUN = ROOT / "data/cache/b-full-runs"
LEGACY = RUN / "NMF-publisher"
LOCKS = RUN / "S03-patient-locks"
INDEX = ROOT / "full-reproduction/B/spatial/section_denominators.tsv"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def freeze_json(path, value):
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(value, sort_keys=True, indent=2, allow_nan=False) + "\n")
    os.replace(tmp, path)


def patients():
    index = pd.read_csv(INDEX, sep="\t", usecols=["patient", "section", "spots"])
    assert len(index) == 97 and index.patient.nunique() == 12 and index.section.is_unique
    return index


def whitelist(names):
    allowed = set(patients().patient)
    if not names or len(names) != len(set(names)) or not set(names) <= allowed:
        raise ValueError("Explicit, unique patients from the frozen 12-patient index are required")


def target(root):
    root = root.resolve()
    if root.parent != RUN.resolve() or not root.name.startswith("NMF-handoff-"):
        raise ValueError("Use an isolated NMF-handoff-* sibling of the production tree")
    return root


@contextmanager
def patient_lock(patient):
    whitelist([patient])
    LOCKS.mkdir(exist_ok=True)
    path = LOCKS / f"{patient}.lock"
    with path.open("a+") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError(f"Patient already has an owner: {patient} ({path})") from exc
        yield path


def fixture(root, patient):
    path = root / f"{patient}.npz"
    with np.load(path, allow_pickle=False) as value:
        idx = pd.MultiIndex.from_arrays([value["sections"], value["spots"]], names=["section", "spot_id"])
        return pd.DataFrame(value["X"], index=idx, columns=value["states"]), {str(path): sha(path)}


def original_input(patient):
    selected = patients().query("patient == @patient").set_index("section").sort_index()
    paths = [SOURCE / f"{section}.h5ad" for section in selected.index]
    frames = {path.stem: published(path) for path in paths}
    assert {name: len(frame) for name, frame in frames.items()} == selected.spots.to_dict()
    return pd.concat(frames, names=["section", "spot_id"], join="inner"), {str(p): sha(p) for p in paths}


def identity(patient, frame, sources):
    matrix = np.ascontiguousarray(frame.to_numpy(dtype="<f8"))
    assert frame.index.is_unique and frame.columns.is_unique and np.isfinite(matrix).all() and (matrix >= 0).all()
    keys = frame.index.to_frame(index=False).to_csv(sep="\t", index=False)
    states = pd.Series(frame.columns, name="state").to_csv(sep="\t", index=False)
    config = NMF(16, init="random", random_state=0, max_iter=20000, tol=1e-5).get_params()
    del config["n_components"], config["random_state"]
    return dict(patient=patient, shape=list(matrix.shape),
                matrix_sha256=hashlib.sha256(matrix.tobytes()).hexdigest(),
                spot_sha256=hashlib.sha256(keys.encode()).hexdigest(),
                state_sha256=hashlib.sha256(states.encode()).hexdigest(), source_sha256=sources,
                ranks=list(search.RANKS), seeds=list(range(10)), threads=1, config=config,
                versions={k: version(k) for k in ("numpy", "scipy", "scikit-learn", "pandas", "threadpoolctl")},
                search_sha256=sha(Path(search.__file__)), index_sha256=sha(INDEX))


def checkpoint_names():
    return {f"rank{rank:02}-seed{seed:02}.npz" for rank in search.RANKS for seed in range(10)}


def checked_files(folder, complete=False, legacy=False):
    checkpoints = {p.name for p in folder.glob("rank*.npz")}
    stamps = {p.name.removesuffix(".sha256") for p in folder.glob("rank*.npz.sha256")}
    if not checkpoints <= checkpoint_names() or (complete and checkpoints != checkpoint_names()):
        raise ValueError("Unexpected or missing checkpoint keys")
    if not legacy and stamps != checkpoints:
        raise ValueError("Checkpoint or its SHA is missing; preserve originals")
    values = {name: sha(folder / name) for name in sorted(checkpoints)}
    if not legacy and any((folder / f"{name}.sha256").read_text().strip() != value for name, value in values.items()):
        raise ValueError("Checkpoint SHA conflict; preserve originals")
    return values


def verify_all(folder, frame, record, *, legacy=False):
    result = checked_files(folder, complete=True, legacy=legacy)
    x = frame.to_numpy(dtype=np.float64)
    for name in ("spot_keys.tsv", "state_keys.tsv"):
        result[name] = sha(folder / name)
    if result["spot_keys.tsv"] != record["spot_sha256"] or result["state_keys.tsv"] != record["state_sha256"]:
        raise ValueError("Spot or state order conflicts with the input")
    diagnostics = pd.read_csv(folder / "fit_diagnostics.tsv", sep="\t").set_index(["rank", "seed"])
    if not diagnostics.index.is_unique or len(diagnostics) != 90:
        raise ValueError("Expected 90 unique diagnostic keys")
    logged = [json.loads(line) for line in (folder / "rank_stability.jsonl").read_text().splitlines()]
    if {row["rank"] for row in logged} != set(search.RANKS):
        raise ValueError("Missing or unexpected rank entries")
    for rank in search.RANKS:
        h = []
        for seed in range(10):
            with np.load(folder / f"rank{rank:02}-seed{seed:02}.npz", allow_pickle=False) as fit:
                w, loads = fit["W"], fit["H"]
                assert w.shape == (len(x), rank) and loads.shape == (rank, x.shape[1])
                assert np.isfinite(w).all() and np.isfinite(loads).all() and w.min() >= 0 and loads.min() >= 0
                row = diagnostics.loc[(rank, seed)]
                assert int(fit["iterations"]) == row.iterations and bool(fit["converged"]) == row.converged
                np.testing.assert_allclose(float(fit["error"]), row.error, rtol=1e-10, atol=1e-12)
                np.testing.assert_allclose(np.linalg.norm(x - w @ loads), row.error, rtol=1e-10, atol=1e-12)
                h.append(loads)
        mean, pairs = search.stability(h)
        for row in logged:
            if row["rank"] == rank:
                assert row["restart_pairs"] == pairs
                np.testing.assert_allclose(row["average_max_correlation"], mean, rtol=1e-12, equal_nan=True)
    for name in ("fit_diagnostics.tsv", "rank_stability.jsonl"):
        result[name] = sha(folder / name)
    return dict(identity=record, files=result, sha_provenance="read-only computed snapshot" if legacy else "write-time SHA verified")


def run_one(patient, root, loader, after_save=None):
    root = target(root)
    folder = root / patient
    if folder.is_symlink() or folder.resolve().parent != root:
        raise ValueError("Patient directory escapes the isolated output root")
    with patient_lock(patient) as lock, threadpool_limits(limits=1):
        frame, sources = loader(patient)
        record = identity(patient, frame, sources)
        folder.mkdir(parents=True, exist_ok=True)
        metadata = folder / "input.json"
        if metadata.exists():
            if json.loads(metadata.read_text()) != record:
                raise ValueError("Frozen input or configuration changed")
        elif any(folder.iterdir()):
            raise ValueError("Existing output without frozen input identity")
        else:
            freeze_json(metadata, record)
        print(json.dumps(dict(patient=patient, pid=os.getpid(), lock=str(lock),
                              inputs=sources, output=str(folder))), flush=True)

        def finish_manifest():
            manifest = verify_all(folder, frame, record)
            manifest["files"]["input.json"] = sha(metadata)
            return manifest

        complete = folder / "COMPLETE"
        if complete.exists():
            if sha(folder / "manifest.json") != complete.read_text().strip():
                raise ValueError("Completed manifest SHA conflict")
            if finish_manifest() != json.loads((folder / "manifest.json").read_text()):
                raise ValueError("Completed output differs from its manifest")
            return
        checked_files(folder)
        writer = search.atomic_npz

        def write_checkpoint(path, **arrays):
            writer(path, **arrays)
            stamp = path.with_name(path.name + ".sha256")
            tmp = stamp.with_name(stamp.name + ".tmp")
            tmp.write_text(sha(path) + "\n")
            os.replace(tmp, stamp)
            if after_save:
                after_save(path)

        search.atomic_npz = write_checkpoint
        try:
            search.search(frame, folder, search.RANKS)
        finally:
            search.atomic_npz = writer
        manifest = folder / "manifest.json"
        freeze_json(manifest, finish_manifest())
        tmp = folder / "COMPLETE.tmp"
        tmp.write_text(sha(manifest) + "\n")
        os.replace(tmp, complete)


def audit_legacy(patient, output):
    folder = LEGACY / patient
    if not (folder / "COMPLETE").is_file():
        raise ValueError("Legacy route has no completion marker")
    with threadpool_limits(limits=1):
        frame, sources = original_input(patient)
        seal = verify_all(folder, frame, identity(patient, frame, sources), legacy=True)
    with output.open("x") as f:
        json.dump(seal, f, indent=2)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--patients", nargs="+", required=True)
    p.add_argument("--out", type=Path, required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--fixture", type=Path, help="Small frozen fixture directory; the only writable mode")
    mode.add_argument("--audit-legacy", action="store_true")
    args = p.parse_args()
    whitelist(args.patients)
    root = target(args.out)
    for patient in args.patients:
        if args.audit_legacy:
            root.mkdir(exist_ok=True)
            audit_legacy(patient, root / f"{patient}-legacy-audit.json")
        else:
            def load(key):
                frame, sources = fixture(args.fixture, key)
                if frame.shape[0] > 256 or frame.shape[1] > 128:
                    raise ValueError("Only small fixtures are authorized for this entry")
                return frame, sources
            run_one(patient, root, load)
