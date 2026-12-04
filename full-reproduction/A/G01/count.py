"""Recount composition in available publisher GBO Xenium cell tables."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
import zarr


def categorical(h, field):
    array = h[f"obs/{field}"]
    codes = array["codes"][:]
    return pd.Categorical.from_codes(codes, array["categories"][:]).add_categories(
        ["Unassigned"]
    ).fillna("Unassigned")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--files", type=Path, help="Frozen table of section filenames and SHA-256 values")
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    tables, inputs = [], []
    expected = {}
    if args.files:
        expected = pd.read_csv(args.files, sep="\t").set_index("section_file").sha256.to_dict()
        assert expected
    paths = [args.source / name for name in sorted(expected)] if expected else sorted(
        args.source.glob("*5101plex.zip")
    )
    for path in paths:
        _, _, _, _, line, time, *_ = path.stem.split("-")
        with zarr.storage.ZipStore(str(path), mode="r") as store:
            h = zarr.open_group(store=store, mode="r")
            n, features = h["X"].attrs["shape"]
            counts = h["obs/total_counts"][:]
            cells = h["obs/cell_id"][:]
            assert len(np.unique(cells)) == len(counts) == n
            assert (counts >= 0).all()
            frame = pd.DataFrame({"sample_id": categorical(h, "ID"),
                                  "engrafted_label": h["obs/engrafted"][:],
                                  "predicted_state": categorical(h, "predictions"),
                                  "counts_gt_150": counts > 150})
            group = frame.groupby(list(frame.columns), observed=True).size().rename("n").reset_index()
            assert int(group.n.sum()) == n
            group.insert(0, "time", time)
            group.insert(0, "line", line)
            group.insert(0, "section_file", path.name)
            tables.append(group)
        with path.open("rb") as f:
            digest = hashlib.file_digest(f, "sha256").hexdigest()
        if expected:
            assert digest == expected[path.name], path
        inputs.append((path.name, digest, n, features))
    assert inputs, args.source
    pd.concat(tables).to_csv(args.out / "composition.tsv", sep="\t", index=False)
    pd.DataFrame(inputs, columns=["section_file", "sha256", "cells", "features"]).to_csv(
        args.out / "inputs.tsv", sep="\t", index=False)
    print(f"Processed {len(inputs)} published sections and {sum(row[2] for row in inputs)} cells")


if __name__ == "__main__":
    main()
