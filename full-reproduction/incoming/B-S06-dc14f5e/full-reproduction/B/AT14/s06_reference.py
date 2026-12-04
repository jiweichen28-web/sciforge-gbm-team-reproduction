"""Seal and validate the official 32-draw reference signature."""
import csv
import hashlib
import json
from pathlib import Path
import shutil

FORMAL = {"seed": 0, "reference_epochs": 400, "spatial_epochs": 6000,
          "reference_samples": 32, "device": "cpu"}
SECTIONS = dict(zip((f"AT14-BRA-4-FO-{site}_{rep}" for site in (2, 4) for rep in (1, 2)),
                    (3534, 3192, 2746, 3915), strict=True))


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def epoch_numbers(path):
    with path.open() as handle:
        return [int(row["epoch"]) for row in csv.DictReader(handle, delimiter="\t")]


def signature(path, states):
    import numpy as np
    import pandas as pd

    with path.open() as handle:
        header = next(csv.reader(handle, delimiter="\t"))
    if len(header) != states + 1 or len(set(header[1:])) != states or not all(header[1:]):
        raise ValueError("Unexpected signature state keys")
    frame = pd.read_csv(path, sep="\t", index_col=0)
    if (frame.empty or not frame.index.is_unique or frame.index.hasnans or
            not np.isfinite(frame).all().all() or not frame.ge(0).all().all()):
        raise ValueError("Invalid signature gene keys or values")
    return frame


def inspect_original(ref, *, diagnostic=False):
    expected = FORMAL if not diagnostic else dict(FORMAL, reference_epochs=10, spatial_epochs=1)
    config_path = ref.parent / "config.json"
    if not config_path.is_file() or not (ref / "COMPLETE").is_file():
        raise ValueError("Reference completed artifacts are missing")
    config = json.loads(config_path.read_text())
    if any(config.get(k) != v for k, v in expected.items()):
        raise ValueError("Reference marker or frozen parameters do not match")
    if epoch_numbers(ref / "epoch.tsv") != list(range(1, expected["reference_epochs"] + 1)):
        raise ValueError("Reference epoch history incomplete or inconsistent")
    model = ref / "model/model.pt"
    sig = ref / "signature.tsv"
    frame = signature(sig, 3 if diagnostic else 89)
    return dict(profile="tiny" if diagnostic else "formal", diagnostic=diagnostic, model=str(model.parent),
                model_sha256=digest(model), signature_sha256=digest(sig), actual_draws=32,
                draw_evidence="completed official export_posterior in original train.py; frozen reference_samples=32",
                batch_size=10000, quantile=.05, seed=0, reference_epochs=expected["reference_epochs"],
                reference_cells=96 if diagnostic else 32488, genes=len(frame),
                states=list(frame.columns), origin=str(ref.resolve()), config_sha256=digest(ref.parent / "config.json"))


def protect(ref, out, *, diagnostic=False):
    record = inspect_original(ref, diagnostic=diagnostic)
    out.mkdir(parents=True)
    shutil.copyfile(ref / "signature.tsv", out / "signature.tsv")
    (out / "provenance.json").write_text(json.dumps(record, indent=2) + "\n")
    (out / "COMPLETE").touch()
    validate(out, ref, diagnostic=diagnostic)


def validate(out, original, *, diagnostic=False):
    record = json.loads((out / "provenance.json").read_text())
    if not (out / "COMPLETE").is_file() or record != inspect_original(original, diagnostic=diagnostic):
        raise ValueError("Reference provenance does not match the designated completed model")
    if digest(out / "signature.tsv") != record["signature_sha256"]:
        raise ValueError("Official 32-draw signature digest diverges")
    return record
