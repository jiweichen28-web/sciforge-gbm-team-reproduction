"""Render the seven C-owned figures from frozen, reviewed tables."""
import argparse
import os
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, StrMethodFormatter
from matplotlib import font_manager
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
C = HERE.parent
DATA = C / "atlas-prep-v1/plot-data"
COLORS = ("#69A9BA", "#E3A767", "#AD93C5", "#84B88A")
NEUTRAL = "#838383"
MARKS = "os^DvP"
font_manager.fontManager.addfont(os.environ.get(
    "ARIAL_FONT", "/System/Library/Fonts/Supplemental/Arial.ttf"))
mpl.rcParams.update({
    "font.family": "Arial", "font.size": 9, "axes.titlesize": 10,
    "text.color": "black", "axes.labelcolor": "black", "xtick.color": "black",
    "ytick.color": "black", "axes.spines.top": False, "axes.spines.right": False,
    "svg.fonttype": "none", "svg.hashsalt": "4468d2a-C", "pdf.fonttype": 42,
    "legend.frameon": False, "scatter.edgecolors": "#434343",
})


def read(path):
    return pd.read_csv(path, sep="\t")


def grid(height, rows=1, cols=1):
    return plt.subplots(rows, cols, figsize=(183 / 25.4, height), layout="constrained")


def points(ax, x, y, i, **kwargs):
    return ax.scatter(x, y, c=(*COLORS, NEUTRAL)[i % (len(COLORS) + 1)], marker=MARKS[i % len(MARKS)],
                      linewidths=.4, **kwargs)


def zero(ax):
    ax.axhline(0, color=NEUTRAL, linewidth=.7, zorder=0)


def panel(ax, label, title):
    ax.set_title(f"{label}   {title}", loc="left")


def tensor():
    fig, axs = grid(5.5, 2, 2)
    matches = read(DATA / "l05-author-matches.tsv")
    rows = []
    for a, ((axis, mm), ax) in enumerate(zip(matches.groupby("axis", sort=False), axs.flat, strict=True)):
        load = read(DATA / f"l05-axis-{a}-loadings.tsv")
        label = "ABCD"[a]
        assert len(load) == [7, 687, 4, 3][a] and load.key.is_unique
        vmax = 0
        for i, m in enumerate(mm.itertuples()):
            fitted = load[f"C_{m.recomputed_factor}"]
            author = load[f"Author_Factor {m.author_factor}"]
            assert fitted.notna().all() and author.notna().all()
            vmax = max(vmax, fitted.max(), author.max())
            points(ax, author, fitted, i, s=15, alpha=.75, label=f"Factor {m.author_factor}")
            rows.append(pd.DataFrame(dict(panel=label, axis=axis, key=load.key,
                fit_factor=m.recomputed_factor, author_factor=m.author_factor,
                fitted=fitted, published=author, cosine=m.cosine,
                rank_spearman=m.rank_spearman, top5_overlap=m.top5_overlap)))
        ax.plot([0, vmax], [0, vmax], color=NEUTRAL, lw=.7, zorder=0)
        ax.set(xlabel="Author loading", ylabel="Refitted loading")
        ax.set_aspect("equal", adjustable="box")
        panel(ax, label, f"{axis} ({len(load)} keys)")
    fig.legend(*axs[0, 0].get_legend_handles_labels(), ncol=5, loc="outside upper center")
    return fig, pd.concat(rows)


def expression():
    fig, axs = grid(3.05, cols=2)
    raw = read(DATA / "l02-spp1-cd44.tsv")
    assert len(raw) == 28
    target = raw.query("arm == 'target'")
    assert target.groupby("donor")[["umis", "n_cells", "positive_cells"]].nunique().eq(1).all().all()
    d = pd.concat([raw.query("arm == 'source'"), target.drop_duplicates("donor")]).copy()
    d["signal"] = d.gene + " | " + d.state
    d.loc[d.arm.eq("target"), ["edge_id", "source", "edge_call"]] = np.nan
    donors = sorted(d.donor.unique(), key=lambda x: int(x[2:]))
    rows = []
    for label, ax, field, title, ylab in zip("AB", axs, ["umis", "positive_fraction"],
            ["Transcript counts", "Detection frequency"], ["Observed UMI count", "Cells with ≥1 UMI (%)"]):
        for i, (signal, g) in enumerate(d.groupby("signal")):
            gg = g.assign(panel=label, metric=field,
                value=g[field] * (100 if label == "B" else 1),
                donor_x=g.donor.map({v: k for k, v in enumerate(donors)}) + .17 * (i-1))
            points(ax, gg.donor_x, gg.value, i, label=signal, s=28)
            rows.append(gg)
        ax.set(xticks=range(len(donors)), xticklabels=donors, ylabel=ylab)
        panel(ax, label, title)
    assert d.umis.gt(0).all()
    axs[0].set_yscale("log")
    axs[0].yaxis.set_major_locator(FixedLocator([100, 1000, 10000]))
    axs[0].yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    axs[1].set_ylim(-3, 104)
    axs[0].legend(loc="lower center", bbox_to_anchor=(.52, 1.10))
    return fig, pd.concat(rows)


def radial_labels():
    fig, ax = grid(3.0)
    d = read(DATA / "g04-main.tsv")
    states = ["Hypoxic", "Gliosis-like", "Proliferative"]
    d = d[d.state.isin(states)].sort_values(["state", "delta", "specimen"]).copy()
    assert d.groupby("state").size().eq(40).all()
    d["panel"] = "A"
    for i, state in enumerate(states):
        sel = d.state.eq(state)
        d.loc[sel, "plot_x"] = i + np.linspace(-.24, .24, sel.sum())
        points(ax, d.loc[sel, "plot_x"], d.loc[sel, "delta"], i, s=20)
    zero(ax)
    ax.set(xticks=range(3), xticklabels=states, ylabel="Mean radial score difference")
    panel(ax, "A", "State versus other annotated cells")
    return fig, d


def radial_counts():
    from radial_bins import radial_bins

    direct, by_organoid, keyed = radial_bins()
    fig, axs = grid(6.8, 3, 2)
    for label, (gene, data), ax in zip("AB", direct.groupby("gene"), axs[0], strict=True):
        direct.loc[data.index, "panel"] = label
        for i, (day, g) in enumerate(data.groupby("day")):
            ax.plot(g.radial_bin, g.positive_percent, marker=MARKS[i], color=COLORS[i],
                    markeredgecolor="#434343", markeredgewidth=.4,
                    linestyle=["-", "--"][i], label=f"Day {day}")
        ax.set(xticks=range(1, 6), xticklabels=["0–20", "20–40", "40–60", "60–80", "80–100"],
               xlabel="Radial rank (%)  ·  outer to inner", ylabel="Cells with ≥1 UMI (%)")
        panel(ax, label, f"{gene} detection by radial bin")
    axs[0, 0].legend()

    keys = ["specimen", "day", "gene", "hull_ratio", "umi_upper_quantile"]
    raw = read(C / "gbo/G05_marker_radial_all.tsv")
    raw = raw[raw.rho.notna()]
    totals = raw.groupby(keys, as_index=False).agg(
        organoid_n=("organoid", "size"), cells=("cells", "sum"),
        positive_cells=("positive_cells", "sum"), organoid_median_rho=("rho", "median"))
    d = read(DATA / "g05-sensitivity.tsv").query(
        "hull_ratio == .05 and umi_upper_quantile == 1").merge(
        totals, on=keys, validate="one_to_one")
    assert len(d) == 64 and d.n_organoids.eq(d.organoid_n).all()
    np.testing.assert_allclose(d.rho, d.organoid_median_rho)
    d = d.sort_values(["gene", "day", "rho", "specimen"])
    for label, (gene, g), ax in zip("CDEF", d.groupby("gene"), axs[1:].flat, strict=True):
        d.loc[g.index, "panel"] = label
        for i, (day, gg) in enumerate(g.groupby("day")):
            x = i + np.linspace(-.19, .19, len(gg))
            d.loc[gg.index, "plot_x"] = x
            points(ax, x, gg.rho, i, s=23)
        zero(ax)
        ax.set(xticks=[0, 1], xticklabels=["Day 7", "Day 14"], ylabel="Spearman rho",
               xlim=(-.42, 1.42))
        panel(ax, label, gene)
    d["metric"] = "section_median_organoid_spearman"
    direct["metric"] = "pooled_cell_detection_by_day"
    return fig, pd.concat([direct, d]), by_organoid, keyed


def roi():
    fig, ax = grid(3.05)
    d = read(DATA / "k05-roi.tsv").melt(id_vars=["clone", "root", "tip", "n_shared_roi"],
        value_vars=["OPC-NPC-like", "AC-gliosis-hypoxia"], var_name="state", value_name="rho")
    assert len(d) == 28 and d.n_shared_roi.eq(34).all()
    d["panel"] = "A"
    for i, (state, g) in enumerate(d.groupby("state")):
        x = g.clone + (i-.5)*.22
        d.loc[g.index, "plot_x"] = x
        points(ax, x, g.rho, i, label=state, s=33)
    zero(ax)
    ax.set(xticks=sorted(d.clone.unique()), xlabel="Inferred AT3 clone", ylabel="Spearman rho")
    ax.legend(loc="best")
    return fig, d


def clones():
    fig, axs = grid(7.9, 2, 2)
    d = read(DATA / "k01-same-site.tsv")
    d["site_short"] = d.site.str.extract(r"(FO-\d+)$")
    assert d.site_short.nunique() == 4
    states = sorted(d.state.unique())
    d["state_x"] = d.state.map({s: i for i, s in enumerate(states)})
    for label, (site, g), ax in zip("ABCD", d.groupby("site_short"), axs.flat, strict=True):
        d.loc[g.index, "panel"] = label
        ct = g[["clone", "clone_n"]].drop_duplicates().sort_values("clone")
        for i, (clone, gg) in enumerate(g.groupby("clone")):
            yy = np.full(len(gg), i)
            d.loc[gg.index, "clone_y"] = yy
            gg = gg[gg.clone_n.gt(0)]
            ax.scatter(gg.state_x, np.full(len(gg), i), marker=MARKS[i % len(MARKS)], s=12,
                       facecolors="white", edgecolors=NEUTRAL, linewidths=.55)
            yes = gg[gg.supported]
            points(ax, yes.state_x, np.full(len(yes), i), i, s=30)
        ax.set(yticks=range(len(ct)),
               yticklabels=[f"{r.clone} ({r.clone_n:,})" for r in ct.itertuples()],
               xticks=range(len(states)), xticklabels=states,
               ylabel="Clone (n nuclei)", xlim=(-.5, len(states)-.5))
        ax.tick_params(axis="x", labelrotation=55)
        panel(ax, label, site)
    d["fraction"] = d.fraction.where(d.clone_n.gt(0))
    return fig, d


def pseudotime():
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(183/25.4, 4.75),
        gridspec_kw={"height_ratios": [2, 1]}, layout="constrained")
    d = read(DATA / "t01-paired-strata.tsv").sort_values(["patient", "delta"])
    assert len(d) == 90 and (d.delta > 0).sum() == 87
    d["panel"] = "A"
    patients = sorted(d.patient.unique(), key=lambda x: int(x[2:]))
    for i, patient in enumerate(patients):
        g = d[d.patient.eq(patient)]
        x = i + np.linspace(-.27, .27, len(g))
        d.loc[g.index, "plot_x"] = x
        for marker, (hd, gg) in enumerate(g.groupby("high_diversity_within_public_subset")):
            points(ax, d.loc[gg.index, "plot_x"], gg.delta, int(hd), s=23)
    for i, lab in enumerate(["Below diversity threshold", "At or above diversity threshold"]):
        points(ax, [], [], i, label=lab)
    ax.legend(ncol=2)
    ax.set(xticks=range(len(patients)), xticklabels=patients,
           ylabel="Median latent-time difference")
    zero(ax)
    panel(ax, "A", "Paired strata (87 of 90 positive)")
    ex = d[d.delta.lt(0)].copy().assign(panel="B")
    ex["plot_x"] = range(len(ex))
    names = [f"{r.patient} / {r.Patient_Clone} / FO-{r.site_id.split('-BRA-')[-1].split('-FO-')[-1]}\n"
             f"n = {r.n_developmental:,} / {r.n_gliosis_hypoxia:,}" for r in ex.itertuples()]
    points(bx, ex.plot_x, ex.delta, 4, s=29)
    zero(bx)
    bx.set(xticks=ex.plot_x, xticklabels=names, ylabel="Difference")
    panel(bx, "B", "Negative strata")
    return fig, pd.concat([d, ex])


PLOTS = dict(zip(["05", "06", "07", "08", "S03", "S04", "S05"],
                 [tensor, expression, radial_labels, radial_counts, roi, clones, pseudotime]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ids", nargs="*", metavar="FIGURE_ID")
    parser.add_argument("--out", type=Path, default=HERE / "figures")
    args = parser.parse_args()
    idx = read(HERE / "figure-index.tsv").set_index("id")
    args.out.mkdir(parents=True, exist_ok=True)
    for key in args.ids or PLOTS:
        assert idx.loc[key, "owner"] == "C"
        stem = idx.loc[key, "stem"]
        if key == "08":
            fig, data, by_organoid, keyed = radial_counts()
            audit = args.out.parent / "08-radial-audit"
            audit.mkdir(exist_ok=True)
            by_organoid.to_csv(audit / "organoid-bins.tsv", sep="\t", index=False, na_rep="NA",
                               float_format="%.17g")
            keyed.to_csv(audit / "cell-position-keys.tsv.gz", sep="\t", index=False, na_rep="NA",
                         compression={"method": "gzip", "mtime": 0}, float_format="%.17g")
        else:
            fig, data = PLOTS[key]()
        data.to_csv(args.out / f"{stem}.tsv", sep="\t", index=False, na_rep="NA",
                    float_format="%.17g")
        for ext, metadata in {"pdf": {"CreationDate": None}, "svg": {"Date": None}, "png": {}}.items():
            fig.savefig(args.out / f"{stem}.{ext}", dpi=320, facecolor="white", metadata=metadata)
        plt.close(fig)
        print(stem, len(data), flush=True)


if __name__ == "__main__":
    main()
