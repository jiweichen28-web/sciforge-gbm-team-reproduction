"""Match portal and two independent fits, audit raw and compositional effects, and draw maps."""
import argparse
from itertools import combinations
from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.text import Text
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from extract import SECTIONS

KEYS = ["sample", "portal_section", "array_row", "array_col"]
LABELS = ("published", "joint-3", "joint-35")
FOCUS = ("Hypoxic 1", "Hypoxic 2")
SIX = ("Hypoxic 1", "Gliosis-like", "AC-gliosis-like 1", "AC progenitor-like 1",
       "AC progenitor-like 2", "OPC-NPC-like 1")
CELLULAR = "Cellular tumor"
REGIONS = (CELLULAR, "Necrosis", "Perinecrotic zone", "Pseudopalisading cells around necrosis",
           "Leading edge (grey matter)", "Infiltrating tumor (grey matter)",
           "Leading edge (white matter)", "Infiltrating tumor (white matter)")


def align(root, published, section):
    pub = pd.read_csv(published / f"{section}.tsv.gz", sep="\t", index_col="spot_id")
    keys = pub[KEYS]
    assert pub.file.eq(section + ".h5ad").all() and keys.portal_section.eq(section).all()
    assert pub.index.is_unique and not keys.duplicated().any()
    pub_states = pub.filter(like="state:").rename(columns=lambda s: re.sub(r"^state:", "", s))
    pub_states.columns = pub_states.columns.str.replace(r"^(Hypoxic [12]) \(cell state\)$", r"\1", regex=True)
    layers = {"published": pub_states}
    key_rows = []
    for stage in LABELS[1:]:
        folder = root / stage / section
        assert (folder / "COMPLETE").is_file()
        post = pd.read_csv(folder / "posterior_q05.tsv.gz", sep="\t", index_col=0)
        raw_keys = pd.read_csv(folder / "keys.tsv", sep="\t", index_col=0)
        assert post.index.is_unique and raw_keys.index.is_unique
        assert post.index.equals(raw_keys.index)
        overlap = keys.index.intersection(raw_keys.index)
        matches = keys.loc[overlap, KEYS].eq(raw_keys.loc[overlap, KEYS]).all(axis=1)
        key_rows.append((section, stage, len(pub), len(post), len(overlap),
                         len(pub)-len(overlap), len(post)-len(overlap), int((~matches).sum())))
        assert len(overlap) == len(pub) == len(post) and matches.all()
        assert post.columns.str.startswith("q05cell_abundance_w_sf_").all()
        layers[stage] = post.reindex(pub.index).rename(
            columns=lambda s: s.removeprefix("q05cell_abundance_w_sf_"))
    for frame in layers.values():
        assert frame.columns.is_unique and np.isfinite(frame).all().all() and frame.ge(0).all().all()
    return pub, layers, key_rows


def effects(section, pub, layers):
    regions = pub.filter(like="region:").rename(columns=lambda s: s.removeprefix("region:"))
    regions = regions.where(regions.ge(-2e-15) & regions.le(1 + 2e-15))
    present = set(regions.columns)
    regions = regions.reindex(columns=REGIONS)
    interpretations = []
    for state in FOCUS:
        for metric in ("raw", "common_state_fraction", "six_state_fraction"):
            if metric == "six_state_fraction" and state != FOCUS[0]:
                continue
            common = sorted(set.intersection(*(set(x.columns) for x in layers.values())))
            values = pd.DataFrame({name: x[state] for name, x in layers.items()})
            if metric != "raw":
                support = list(SIX) if metric == "six_state_fraction" else common
                denominators = pd.DataFrame({name: x[support].sum(axis=1) for name, x in layers.items()})
                values = values.div(denominators.where(denominators.gt(0)))
            complete = values.notna().all(axis=1)
            for cutoff in (.75, .90):
                targets = regions.ge(cutoff)
                for rule, mask in (("overlap", targets),
                                   ("exclusive", targets & targets.sum(axis=1).eq(1).to_numpy()[:, None])):
                    for region in sorted(set(regions) - {CELLULAR}):
                        eligible_arms = mask[region], mask[CELLULAR]
                        valid_arms = [flag & complete for flag in eligible_arms]
                        arms = [values.loc[flag] for flag in valid_arms]
                        delta = arms[0].mean() - arms[1].mean()
                        means = [arm.mean() for arm in arms]
                        row = dict(section=section, state=state, metric=metric, cutoff=cutoff,
                                   rule=rule, region=region, region_label_present=region in present,
                                   control_label_present=CELLULAR in present, region_selected=int(eligible_arms[0].sum()),
                                   control_selected=int(eligible_arms[1].sum()),
                                   region_common=len(arms[0]), control_common=len(arms[1]),
                                   min_5_each=min(map(len, arms)) >= 5)
                        for name in LABELS:
                            row[name + "_region_mean"] = means[0][name]
                            row[name + "_control_mean"] = means[1][name]
                            row[name + "_delta"] = delta[name]
                        for left, right in combinations(LABELS, 2):
                            row[f"same_direction:{left}:{right}"] = (
                                bool(np.sign(delta[left]) == np.sign(delta[right]))
                                if pd.notna(delta[left]) and pd.notna(delta[right]) else None)
                        interpretations.append(row)
    return interpretations


def maps(out, sections, font):
    if font_manager.ft2font.FT2Font(font).postscript_name != "ArialMT":
        raise ValueError("Review figures require Arial Regular")
    plt.rcParams.update({"pdf.fonttype": 42, "font.size": 8.5, "text.color": "black",
                         "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black"})
    for state in FOCUS:
        vmax = max(a[state].max() for _, layers in sections.values() for a in layers.values())
        fig, axes = plt.subplots(4, 3, figsize=(7.0, 7.0), layout="constrained")
        for i, (section, (pub, layers)) in enumerate(sections.items()):
            for j, (label, ax) in enumerate(zip(LABELS, axes[i], strict=True)):
                field = ax.scatter(pub.x_px, pub.y_px, c=layers[label][state], cmap="viridis",
                                   vmin=0, vmax=vmax, s=1.2, linewidths=0)
                ax.set(xticks=[], yticks=[], aspect="equal")
                ax.invert_yaxis()
                for spine in ax.spines.values():
                    spine.set_visible(False)
                if i == 0:
                    ax.set_title(("Published", "Joint, 3 epochs", "Joint, 35 epochs")[j])
                if j == 0:
                    ax.set_ylabel(section.removeprefix("AT14-BRA-4-"), rotation=0, labelpad=18)
        fig.colorbar(field, ax=axes[:, -1], label="Raw abundance", shrink=.74)
        fig.suptitle(f"AT14 · {state}")
        prop = font_manager.FontProperties(fname=font, size=8.5)
        for label in fig.findobj(Text):
            label.set_fontproperties(prop)
        for ext in ("pdf", "png"):
            fig.savefig(out / f"{state.lower().replace(' ', '-')}.{ext}", dpi=300,
                        metadata={"CreationDate": None} if ext == "pdf" else None)
        plt.close(fig)


def main(root, published, out, font):
    assert (root / "COMPLETE").is_file()
    out.mkdir(parents=True, exist_ok=True)
    available = {}
    key_counts, summaries, comparisons, regional = [], [], [], []
    for section in SECTIONS:
        pub, layers, keys = align(root, published, section)
        available[section] = pub, layers
        key_counts.extend(keys)
        union = sorted(set.union(*(set(x.columns) for x in layers.values())))
        points = pub[["file", *KEYS, "x_px", "y_px"]].copy()
        for label, frame in layers.items():
            points = pd.concat([points, frame.reindex(columns=union).add_prefix(label + ":")], axis=1)
        points.to_csv(out / f"{section}-aligned.tsv.gz", sep="\t", na_rep="NA",
                      compression={"method": "gzip", "mtime": 0})
        for state in union:
            for label, frame in layers.items():
                column = frame.reindex(columns=[state])[state]
                summaries.append((section, state, label, int(column.count()), int(column.gt(0).sum()),
                                  column.mean(), column.median(), column.max()))
            for left, right in combinations(LABELS, 2):
                a = layers[left].reindex(columns=[state])[state]
                b = layers[right].reindex(columns=[state])[state]
                diff = (b - a).dropna()
                rho = spearmanr(a, b).statistic if a.nunique() > 1 and b.nunique() > 1 else np.nan
                comparisons.append((section, state, left, right, len(diff), diff.mean(), diff.abs().mean(),
                                    diff.abs().median(), rho, int(diff.gt(0).sum()),
                                    int(diff.lt(0).sum()), int(diff.eq(0).sum())))
        regional.extend(effects(section, pub, layers))
    assert sum(len(p) for p, _ in available.values()) == 13387
    tables = [
        ("key-counts", key_counts, ["section", "stage", "published_n", "posterior_n", "id_matches",
                                    "published_only", "posterior_only", "geometry_or_metadata_mismatch"]),
        ("state-abundance", summaries, ["section", "state", "layer", "valid", "positive", "mean",
                                        "median", "max"]),
        ("same-spot-difference", comparisons, ["section", "state", "left", "right", "paired_n",
                                               "mean_right_minus_left", "mae", "median_abs", "spearman",
                                               "higher", "lower", "equal"]),
        ("region-effects", regional, None),
    ]
    for name, rows, columns in tables:
        pd.DataFrame(rows, columns=columns).to_csv(out / f"{name}.tsv", sep="\t", index=False, na_rep="NA")
    maps(out, available, font)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "published", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--font", type=Path, default=Path("/System/Library/Fonts/Supplemental/Arial.ttf"))
    main(**vars(parser.parse_args()))
