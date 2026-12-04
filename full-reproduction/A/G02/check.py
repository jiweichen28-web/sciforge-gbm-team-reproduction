"""Audit publisher Parse baseline cell IDs and state composition against obs codes."""
import argparse
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd


def sha(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    remote = a.source / "GBO_published_Parse_day0.provenance.json"
    metadata = json.loads(remote.read_text())
    cells = a.source / "GBO_published_Parse_day0.obs.tsv.gz"
    codes_path = a.source / "GBO_publisher_obs_codes.zip"
    assert sha(cells) == metadata["sha256"]
    expected_codes_sha = "74e28f13e8ea395ccc27a9a375796836cba133465b769417218833f9c6ad2c99"
    assert sha(codes_path) == expected_codes_sha
    frame = pd.read_csv(cells, sep="\t", keep_default_na=False)
    assert list(frame.columns) == ["publisher_row", *metadata["fields"]]
    assert len(frame) == metadata["count"] and frame.publisher_row.is_unique
    assert frame.cell_id.ne("").all() and frame.cell_id.is_unique
    assert all(key.startswith(f"{batch}#") for key, batch in zip(frame.cell_id, frame.batch_category))
    with ZipFile(codes_path) as z:
        origin = json.loads(z.read("provenance.json"))
        assert (metadata["url"], metadata["remote_bytes"]) == (origin["url"], origin["bytes"])
        arrays = {}
        for col in metadata["fields"][:-1]:
            labels = json.loads(z.read(f"{col}.categories.json"))
            codes = np.load(io.BytesIO(z.read(f"{col}.codes.npy")), allow_pickle=False)
            arrays[col] = pd.Categorical.from_codes(codes, labels)
    full = pd.DataFrame(arrays)
    expected = full.study.eq("parse_data") & full.sample_name.isin(["E25 baseline", "E30 baseine"])
    assert np.array_equal(np.sort(frame.publisher_row), np.flatnonzero(expected))
    for col in arrays:
        assert np.array_equal(full[col].iloc[frame.publisher_row].to_numpy(), frame[col].to_numpy())
    keys = ["sample_name", "batch_category", "predictions"]
    results = frame.groupby(keys).size().rename("n").reset_index()
    results["denominator"] = results.groupby(keys[:2]).n.transform("sum")
    results["proportion"] = results.n / results.denominator
    assert results.n.sum() == len(frame)
    results.to_csv(a.out/"baseline_by_batch.tsv", sep="\t", index=False)
    frame[["publisher_row","cell_id","batch_category","sample_name"]].sort_values(
        "publisher_row").to_csv(a.out/"cell_keys.tsv.gz", sep="\t", index=False,
                                  compression={"method": "gzip", "mtime": 0})
    audit = {"rows": len(frame), "unique_keys": frame.cell_id.nunique(),
             "row_and_label_mismatches": 0, "source_sha256": metadata["sha256"],
             "counts": frame.groupby("sample_name").size().to_dict(),
             "batches": frame.groupby("sample_name").batch_category.nunique().to_dict()}
    (a.out/"audit.json").write_text(json.dumps(audit, indent=2)+"\n")
    print(json.dumps(audit))


if __name__ == "__main__":
    main()
