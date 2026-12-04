"""Match factors after fitting, using exact state keys and a fixed assignment rule."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment


def fractions(raw):
    total = raw.sum(axis=1)
    return raw.div(total.where(total.gt(0)), axis=0)


def load(folder, restart):
    assert (folder / "COMPLETE").is_file()
    keys = pd.read_csv(folder / "state_keys.tsv", sep="\t").state
    with np.load(folder / f"init_{restart}.npz") as matrices:
        h = matrices["H"]
    assert h.shape == (16, len(keys)) and keys.is_unique
    return pd.DataFrame(h.T, index=keys, columns=[f"fact_{i}" for i in range(16)])


def similarity(left, right, name, rows, exclusions, summaries):
    shared = left.dropna().index.intersection(right.dropna().index)
    a, b = left.loc[shared], right.loc[shared]
    a = a.loc[:, a.pow(2).sum().gt(0)]
    b = b.loc[:, b.pow(2).sum().gt(0)]
    x, y = a.to_numpy(), b.to_numpy()
    s = (x.T @ y) / np.outer(np.linalg.norm(x, axis=0), np.linalg.norm(y, axis=0))
    s = np.clip(s, 0, 1)
    i, j = linear_sum_assignment(-s)
    for k, l in zip(i, j, strict=True):
        left_id, right_id = a.columns[k], b.columns[l]
        corresponding = next((column for column in b if column.split("_")[-1] == left_id.split("_")[-1]), None)
        native = s[k, b.columns.get_loc(corresponding)] if corresponding is not None else np.nan
        denom = np.dot(x[:, k], x[:, k])
        scale = np.dot(x[:, k], y[:, l]) / denom
        corr = np.corrcoef(x[:, k], y[:, l])[0, 1] if np.std(x[:, k]) > 0 and np.std(y[:, l]) > 0 else np.nan
        rows.append((name, left_id, right_id, len(shared), native, s[k, l], corr, scale,
                     np.linalg.norm(scale*x[:, k]-y[:, l]), s[k, l] < .5))
    for side, complete, matched in (("left", left, set(a.columns[i])), ("right", right, set(b.columns[j]))):
        for factor in complete.columns.difference(list(matched)):
            exclusions.append((name, side, "factor", factor))
    for side, states in (("left", left.index.difference(shared)), ("right", right.index.difference(shared))):
        exclusions.extend((name, side, "state", state) for state in states)
    summaries.append((name, len(shared), len(i), float(np.mean(s[i, j])), float(np.median(s[i, j])),
                      float(np.min(s[i, j])), int((s[i, j] < .5).sum())))


def main(author, patient, colocated, independent, out):
    out.mkdir(parents=True)
    paper = pd.read_csv(author, index_col=0)
    paper = paper[[f"{patient}_{i}" for i in range(16)]]
    assert paper.index.is_unique and paper.shape == (37, 16)
    np.testing.assert_allclose(paper.sum(axis=1), 1)
    paper.to_csv(out / "author-rank16.tsv", sep="\t")
    c1, c10 = load(colocated, 1), load(colocated, 10)
    observed = pd.read_csv(colocated / "wrapper-fractions.tsv", sep="\t", index_col=0)
    np.testing.assert_allclose(observed, fractions(c10))
    assert not np.allclose(observed, fractions(c1), equal_nan=True)
    models = {"colocated-init_1": c1, "colocated-actual-export-init_10": c10}
    if independent:
        assert (colocated / "input.sha256").read_bytes() == (independent / "input.sha256").read_bytes()
        for name in ("state_keys.tsv", "spot_keys.tsv"):
            assert (colocated / name).read_bytes() == (independent / name).read_bytes()
        models["independent-seed0"] = load(independent, 1)
    pairs = [(name, fractions(frame), paper) for name, frame in models.items()]
    if independent:
        pairs.extend((f"independent-seed0 vs {name} ({kind})", left, right)
                     for name, model in list(models.items())[:2]
                     for kind, left, right in (("raw", models["independent-seed0"], model),
                                               ("fraction", fractions(models["independent-seed0"]), fractions(model))))
    rows, exclusions, summaries = [], [], []
    for name, left, right in pairs:
        similarity(left, right, name, rows, exclusions, summaries)
    for name, data, columns in (
        ("factor-matches", rows, ["comparison", "left", "right", "states", "native_index_cosine",
                                  "aligned_cosine", "signed_pearson", "least_squares_scale_left_to_right",
                                  "scaled_residual_l2", "cosine_below_0_5"]),
        ("unmatched", exclusions, ["comparison", "side", "type", "key"]),
        ("match-summary", summaries, ["comparison", "states", "factor_pairs", "mean_cosine",
                                     "median_cosine", "min_cosine", "cosine_below_0_5"]),
    ):
        pd.DataFrame(data, columns=columns).to_csv(out / f"{name}.tsv", sep="\t", index=False, na_rep="NA")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("author", type=Path)
    p.add_argument("patient")
    p.add_argument("colocated", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--independent", type=Path)
    main(**vars(p.parse_args()))
