"""Render the three manuscript-width revisions directly from the accepted frozen TSVs."""
import argparse
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager, ft2font
from matplotlib.text import Text
import numpy as np
import pandas as pd

WIDTH_IN = 183 / 25.4
FONT_PT = 8.5

BLUE = "#176B87"
GENES = ("HILPDA", "BNIP3L", "VEGFA", "AKAP12", "ANXA2", "AQP4", "SLC1A3", "ALDH1L1")
REGIONS = ("pseudopalisade", "necrosis", "perinecrotic")


def main(inputs, out, font):
    assert ft2font.FT2Font(font).postscript_name == "ArialMT"
    out.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"pdf.fonttype": 42, "font.size": FONT_PT, "text.color": "black",
                         "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black",
                         "axes.spines.top": False, "axes.spines.right": False})
    prop = font_manager.FontProperties(fname=font, size=FONT_PT)
    timestamp = datetime(2026, 12, 4, tzinfo=timezone.utc)

    def read(name):
        return pd.read_csv(inputs / (name + ".tsv"), sep="\t")

    def save(fig, name):
        for label in fig.findobj(Text):
            label.set_fontproperties(prop)
            label.set_color("black")
        fig.savefig(out / (name + ".pdf"), metadata={"CreationDate": timestamp, "ModDate": timestamp})
        fig.savefig(out / (name + ".png"), dpi=300)
        plt.close(fig)

    sites = read("S04-site-distance")
    composition = read("S04-site-composition")
    within = read("S04-within-patient")
    patients = sorted(sites.patient.unique(), key=lambda p: int(p[2:]))
    average = within.groupby("patient").other_minus_same.agg(["size", "mean"]).reindex(patients)
    assert len(sites) == 49 and len(within) == 164 and len(average) == 12 and average["mean"].gt(0).all()
    average.rename(columns={"size": "directed_comparisons", "mean": "mean_other_minus_same"}).to_csv(
        out / "S04-plotted-patient-means.tsv", sep="\t", index_label="patient")
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH_IN, 3.5), layout="constrained",
                             gridspec_kw={"width_ratios": [1.15, .92, 1.13]})
    ax, scatter, paired = axes
    for i, patient in enumerate(patients):
        values = sites.loc[sites.patient.eq(patient), "js_distance_base2"]
        ax.scatter([i] * len(values), values, s=14, color=BLUE)
    ax.set(title="Same-site distance", xticks=range(len(patients)), xticklabels=patients,
           ylabel="Jensen–Shannon distance (base 2)", xlabel="Patient", ylim=(0, 1))
    ax.tick_params(axis="x", labelrotation=90)
    limit = max(composition.rna_fraction.max(), composition.visium_fraction.max()) * 1.04
    scatter.scatter(composition.rna_fraction, composition.visium_fraction, s=6, alpha=.35, color=BLUE)
    scatter.plot([0, limit], [0, limit], lw=.7, color=".5")
    scatter.set(title="Same-site composition", xlabel="snRNA fraction", ylabel="Visium abundance fraction",
                xlim=(0, limit), ylim=(0, limit), aspect="equal")
    paired.axvline(0, lw=.7, color=".5")
    paired.hlines(patients, 0, average["mean"], color=BLUE, lw=.7)
    paired.scatter(average["mean"], patients, s=14, color=BLUE)
    paired.invert_yaxis()
    paired.set(title="Within-patient\ncomparison", xlabel="Mean distance difference\n(other site − same site)")
    save(fig, "S04-rna-visium")

    marker = read("S08-patient-marker").dropna(subset=["delta"])
    assert len(marker) == 17 and set(marker[marker.contrast_region.eq("pseudopalisade")].patient) == {"AT15"}
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(WIDTH_IN, 3.55), layout="constrained",
                            gridspec_kw={"width_ratios": [1, 1.55]})
    for ax in axes:
        for i, gene in enumerate(GENES):
            values = marker.loc[marker.gene.eq(gene)].sort_values("patient").delta
            offset = np.linspace(-.27, .27, len(values)) if len(values) > 1 else np.zeros(len(values))
            ax.scatter(values, i + offset, color=BLUE, s=15, zorder=3)
        ax.axvline(0, lw=.65, color=".45")
        ax.axhline(4.5, lw=.65, color=".75")
        ax.set(yticks=range(len(GENES)), yticklabels=GENES)
    axes[0].invert_yaxis()
    axes[0].set(title="Full scale", xlim=(-8, 56))
    axes[1].set(title="Expanded view near zero", xlim=(-7.2, 4.2))
    vegfa = marker.loc[marker.gene.eq("VEGFA"), "delta"].item()
    anxa = marker.loc[marker.gene.eq("ANXA2"), "delta"].item()
    axes[0].annotate(f"{vegfa:+.2f}", (vegfa, 2), xytext=(-5, 6), textcoords="offset points", ha="right")
    axes[1].annotate(f"{anxa:+.3f}", (anxa, 4), xytext=(6, 0), textcoords="offset points", va="center")
    axes[1].text(.98, 2, "VEGFA shown at left", transform=axes[1].get_yaxis_transform(), ha="right", va="center")
    fig.supxlabel("Paired marker rate difference per 10,000 UMI")
    save(fig, "S08-markers")

    l01 = read("L01-paired-regions")
    assert l01.state.nunique() == 12
    l01 = l01.set_index(["state", "patient"])
    labels = sorted(l01.index.get_level_values("state").unique())
    fig, axes = plt.subplots(1, 3, sharex=True, sharey=True, figsize=(WIDTH_IN, 4.55), layout="constrained")
    for ax, region, heading, n in zip(axes, REGIONS, ("Pseudopalisade", "Necrosis", "Perinecrotic"),
                                      (1, 4, 4), strict=True):
        assert l01[region].count() == n * len(labels)
        for i, state in enumerate(labels):
            x = l01.loc[state, region].dropna() * 100
            offset = np.linspace(-.36, .36, len(x)) if len(x) > 1 else np.zeros(len(x))
            ax.scatter(x, i + offset, color=BLUE, s=13)
        ax.axvline(0, lw=.7, color=".5")
        ax.set(title=f"{heading}\n({n} {'patient' if n == 1 else 'patients'})",
               yticks=range(len(labels)), yticklabels=labels)
    axes[0].invert_yaxis()
    fig.suptitle("12-label myeloid fractions\n8-region exclusive ≥0.90 · ≥20 valid spots per arm")
    fig.supxlabel("Paired change from cellular tumor (percentage points)")
    save(fig, "L01-myeloid")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--font", type=Path, default=Path("/System/Library/Fonts/Supplemental/Arial.ttf"))
    main(**vars(p.parse_args()))
