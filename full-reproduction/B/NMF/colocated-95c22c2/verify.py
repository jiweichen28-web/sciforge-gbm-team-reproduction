"""Independently verify raw NMF restart arrays, error, and export slot."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits


def main(root):
    for dirname in ("colocated", "independent", "AT3-colocated", "AT3-independent"):
        folder = root / dirname
        assert (folder / "COMPLETE").is_file()
        x = np.load(folder / "input.npy", allow_pickle=False)
        with (folder / "input.npy").open("rb") as handle:
            digest = hashlib.file_digest(handle, "sha256").hexdigest()
        assert digest == (folder / "input.sha256").read_text().split()[0]
        keys = pd.read_csv(folder / "spot_keys.tsv", sep="\t")
        states = pd.read_csv(folder / "state_keys.tsv", sep="\t")
        assert x.shape == (len(keys), len(states)) and not keys.duplicated().any() and states.state.is_unique
        stats = pd.read_csv(folder / "fit.tsv", sep="\t")
        expected = 10 if "colocated" in dirname else 1
        assert stats.restart.tolist() == list(range(1, expected + 1))
        assert stats.converged.all() and stats.iterations.between(1, 20000).all()
        assert stats.rng_state_sha256.nunique() == expected
        with threadpool_limits(limits=1):
            for row in stats.itertuples():
                with np.load(folder / f"init_{row.restart}.npz") as model:
                    w, h = model["W"], model["H"]
                assert w.shape == (len(keys), 16) and h.shape == (16, len(states))
                assert np.isfinite(w).all() and np.isfinite(h).all() and w.min() >= 0 and h.min() >= 0
                np.testing.assert_allclose(np.linalg.norm(x - w @ h), row.error, rtol=1e-10)
        if expected == 10:
            record = json.loads((folder / "summary.json").read_text())
            assert record["requested_mean_field_slot"] == "init_1" and record["actual_export_slot"] == "init_10"
            shares = h.T / h.sum(axis=0)[:, None]
            table = pd.read_csv(folder / "wrapper-fractions.tsv", sep="\t", index_col=0)
            assert table.index.tolist() == states.state.tolist()
            np.testing.assert_allclose(shares, table, rtol=1e-10, atol=1e-14)
        print(dirname, x.shape, expected, digest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    main(parser.parse_args().root)
