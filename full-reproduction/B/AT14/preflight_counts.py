"""从发布 H5AD 逐块审计列类型与计数，核对正式联合拟合输入。"""
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from train import PUBLISHER

HERE = Path(__file__).resolve().parent


def audit(path):
    with h5py.File(path) as handle:
        types = handle["var/feature_types"]
        names = types["categories"].asstr()[:]
        codes = types["codes"][:]
        x = handle["X"]
        values = x["data"]
        indices = x["indices"]
        totals = np.zeros((len(names), 4), dtype=np.int64)
        max_error = np.zeros(len(names))
        for lo in range(0, len(values), 1_000_000):
            sl = slice(lo, lo + 1_000_000)
            block, feature = values[sl], codes[indices[sl]]
            for i in range(len(names)):
                vals = block[feature == i]
                finite = vals[np.isfinite(vals)]
                error = np.abs(finite - np.rint(finite))
                totals[i] += [len(vals), len(vals) - len(finite), (finite < 0).sum(), (error > 0).sum()]
                max_error[i] = max(max_error[i], error.max(initial=0))
        return [dict(section=path.stem, feature_type=name, columns=int((codes == i).sum()),
                     stored_values=int(totals[i, 0]), nonfinite=int(totals[i, 1]),
                     negative=int(totals[i, 2]), fractional=int(totals[i, 3]),
                     max_distance_to_integer=max_error[i]) for i, name in enumerate(names)]


def main():
    paths = sorted((PUBLISHER / "visium/anndata").glob("AT14-*.h5ad"))
    assert len(paths) == 4
    table = pd.DataFrame(record for path in paths for record in audit(path))
    expected = {"Gene Expression": 36601, "Cell state abundances": 89, "Spatial niche abundances": 11}
    for _, group in table.groupby("section"):
        assert group.feature_type.is_unique
        assert group.set_index("feature_type")["columns"].to_dict() == expected
    counts = table.loc[table.feature_type.eq("Gene Expression")]
    assert counts[["nonfinite", "negative", "fractional"]].to_numpy().sum() == 0
    table.to_csv(HERE / "count_preflight.tsv", sep="\t", index=False)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
