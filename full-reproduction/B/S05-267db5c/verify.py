"""Check aligned table statistics and missing-region semantics without the audit code."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def main(root, out):
    counts = pd.read_csv(out / "key-counts.tsv", sep="\t")
    assert len(counts) == 8 and counts.groupby("stage").id_matches.sum().eq(13387).all()
    assert counts.iloc[:, -3:].eq(0).all().all()
    summary = pd.read_csv(out / "state-abundance.tsv", sep="\t")
    differences = pd.read_csv(out / "same-spot-difference.tsv", sep="\t")
    region = pd.read_csv(out / "region-effects.tsv", sep="\t")
    assert len(summary) == len(differences) == 1068
    assert len(region) == 560 and not region[["region_label_present", "control_label_present"]].any().any()
    assert region[["region_common", "control_common"]].eq(0).all().all()
    assert region.filter(regex="delta$|^same_direction").isna().all().all()
    for section, rows in differences.groupby("section"):
        points = pd.read_csv(out / f"{section}-aligned.tsv.gz", sep="\t", index_col=0)
        assert points.index.is_unique and len(points) == counts.loc[counts.section.eq(section), "id_matches"].iloc[0]
        for row in rows.itertuples():
            lhs, rhs = (points[f"{layer}:{row.state}"] for layer in (row.left, row.right))
            delta = rhs - lhs
            assert len(delta.dropna()) == row.paired_n == len(points)
            assert (delta.gt(0).sum(), delta.lt(0).sum(), delta.eq(0).sum()) == (row.higher, row.lower, row.equal)
            np.testing.assert_allclose([delta.mean(), delta.abs().mean(), delta.abs().median()],
                                       [row.mean_right_minus_left, row.mae, row.median_abs],
                                       rtol=1e-10, atol=1e-14)
    ref = root / "reference-3"
    provenance = json.loads((ref / "provenance.json").read_text())
    signatures = digest(ref / "signature.tsv")
    assert signatures == provenance["signature_sha256"]
    assert digest(ref / "model/model.pt") == provenance["model_sha256"]
    for epochs in (3, 35):
        stage = root / f"joint-{epochs}"
        record = json.loads((stage / "provenance.json").read_text())
        assert record["spatial_epochs"] == epochs and record["spots"] == 13387
        assert record["reference_sha256"] == signatures and (stage / "COMPLETE").is_file()
        print(f"joint-{epochs} model SHA-256 {digest(stage / 'model/model.pt')}")
    print("PASS: 13,387 spots, 89 states per layer and section, 1,068 pair summaries, 560 explicitly missing region comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    main(**vars(parser.parse_args()))
