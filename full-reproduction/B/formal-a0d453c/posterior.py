"""Compare sealed S06 against the published layer and both frozen S05 fits."""
import argparse
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / folder) for folder in ("S05-267db5c", "AT14")]
import audit as s05
from s06_reference import digest, epoch_numbers


def main(spatial, short, published, out, font):
    seal = json.loads((spatial / "s06-audit.json").read_text())
    assert (spatial / "COMPLETE").is_file() and seal["reference_draws"] == 32
    assert epoch_numbers(spatial / "epoch.tsv") == list(range(1, 6001))
    assert all(digest(Path(path)) == sha for path, sha in seal["sha256"].items())
    root = spatial if seal["route"] == "new" else spatial.parent
    assert all(str(root / name / "posterior_q05.tsv.gz") in seal["sha256"] for name in s05.SECTIONS)
    out.mkdir(parents=True)
    statistics, keys, state_keys, region, maps = [], [], [], [], {}
    labels = (*s05.LABELS, "formal")
    for name in s05.SECTIONS:
        portal, layers, _ = s05.align(short, published, name)
        folder = root / name
        assert (folder / "COMPLETE").is_file()
        posterior = pd.read_csv(folder / "posterior_q05.tsv.gz", sep="\t", index_col=0)
        formal_keys = pd.read_csv(folder / "keys.tsv", sep="\t", index_col=0)
        assert posterior.index.is_unique and posterior.index.equals(formal_keys.index)
        common = posterior.index.intersection(portal.index, sort=False)
        conflict = ~portal.loc[common, s05.KEYS].eq(formal_keys.loc[common, s05.KEYS]).all(axis=1)
        valid_ids = common[~conflict]
        for status, ids in (("joint", valid_ids), ("published_only", portal.index.difference(posterior.index)),
                            ("formal_only", posterior.index.difference(portal.index)), ("key_conflict", common[conflict])):
            keys.extend((name, status, key) for key in ids)
        assert posterior.columns.str.startswith("q05cell_abundance_w_sf_").all()
        posterior.columns = posterior.columns.str.removeprefix("q05cell_abundance_w_sf_")
        assert posterior.columns.is_unique and np.isfinite(posterior).all().all() and posterior.ge(0).all().all()
        layers["formal"] = posterior.reindex(portal.index)
        layers["formal"].loc[portal.index.difference(valid_ids)] = np.nan
        union = sorted(set.union(*(set(frame) for frame in layers.values())))
        point_table = portal[["file", *s05.KEYS, "x_px", "y_px"]].copy()
        for label, frame in layers.items():
            point_table = pd.concat([point_table, frame.reindex(columns=union).add_prefix(label + ":")], axis=1)
        point_table.to_csv(out / f"{name}-aligned.tsv.gz", sep="\t", na_rep="NA",
                           compression={"method": "gzip", "mtime": 0})
        for state in union:
            state_keys.append((name, state, *(state in frame for frame in layers.values())))
            for left, right in combinations(labels, 2):
                a, b = (layers[layer].reindex(columns=[state])[state] for layer in (left, right))
                finite = a.notna() & b.notna()
                x, y = a[finite], b[finite]
                delta = y - x
                rho = spearmanr(x, y).statistic if x.nunique() > 1 and y.nunique() > 1 else np.nan
                statistics.append((name, state, left, right, len(x), x.mean(), y.mean(), delta.mean(),
                                   delta.abs().mean(), rho))
        s05.LABELS = labels
        try:
            # Supply NA columns for targeted states absent in any layer while preserving coverage above.
            targeted = {label: frame.reindex(columns=frame.columns.union([*s05.FOCUS, *s05.SIX]))
                        for label, frame in layers.items()}
            region.extend(s05.effects(name, portal, targeted))
        finally:
            s05.LABELS = labels[:-1]
        maps[name] = portal, {"published": layers["published"], "joint-35": layers["joint-35"],
                              "formal": layers["formal"]}
    for name, rows, header in (
        ("spot-coverage", keys, ["section", "status", "spot_id"]),
        ("state-coverage", state_keys, ["section", "state", *labels]),
        ("same-spot-difference", statistics, ["section", "state", "left", "right", "valid_points", "left_mean",
                                              "right_mean", "mean_right_minus_left", "mae", "spearman"]),
        ("region-effects", region, None)):
        pd.DataFrame(rows, columns=header).to_csv(out / f"{name}.tsv", sep="\t", index=False, na_rep="NA")
    from plots import posterior_maps
    posterior_maps(maps, out, font)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("spatial", "short", "published", "out"):
        p.add_argument(name, type=Path)
    p.add_argument("--font", type=Path, default=Path("/System/Library/Fonts/Supplemental/Arial.ttf"))
    main(**vars(p.parse_args()))
