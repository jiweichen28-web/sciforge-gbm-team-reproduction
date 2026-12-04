"""Verify the completed 10,000-draw sensitivity comparison against the official signature."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "AT14"))
from s06_reference import digest, signature, validate


def main(seed, out):
    ref = validate(seed / "reference-official32-v3", seed / "reference")
    comp = seed / "reference-10000-comparison-v3"
    assert (comp / "COMPLETE").is_file()
    result = json.loads((comp / "provenance.json").read_text())
    assert result["actual_draws"] == 10000 and result["spatial_fit"] is False
    for field, value in (("model_sha256", ref["model_sha256"]),
                         ("official32_sha256", ref["signature_sha256"]),
                         ("signature_sha256", digest(comp / "signature.tsv"))):
        assert result[field] == value
    a = signature(seed / "reference-official32-v3/signature.tsv", 89)
    b = signature(comp / "signature.tsv", 89)
    assert a.index.equals(b.index) and a.columns.equals(b.columns)
    delta = (b - a).abs()
    relative = delta / a.where(a.gt(0))
    for key, values in (("abs", delta), ("relative", relative)):
        for q, prefix in ((.5, "median"), (.95, "p95")):
            np.testing.assert_allclose(np.nanquantile(values, q), result[f"{prefix}_{key}_vs_official32"])
    out.mkdir(parents=True)
    delta.to_csv(out / "absolute-difference.tsv.gz", sep="\t", compression={"method": "gzip", "mtime": 0})
    (out / "verified.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("out", type=Path)
    main(**vars(parser.parse_args()))
