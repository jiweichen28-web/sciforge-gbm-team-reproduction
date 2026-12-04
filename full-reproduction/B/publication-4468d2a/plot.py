"""Render the seven B figures from reviewed tables. Run from B's repository root."""
import argparse
import hashlib
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager, ft2font
from matplotlib.text import Text
import numpy as np
import pandas as pd

B = Path("full-reproduction/B")
PATH = B / "figures-267db5c-v1"
SITE = B / "site-figures-9e84652"
XEN = B / "S11-c5b8a14/inputs"
AT = B / "AT14/compare-300-03e4b0f/validated"
C = Path("../C/full-reproduction/C/atlas-prep-v1/plot-data")
BLUE, GOLD, LILAC, GREEN = "#69A9BA", "#E3A767", "#AD93C5", "#84B88A"
EDGE, REFERENCE, CONNECTOR = "#454545", "#8C8C8C", "#CCCCCC"
SOURCES = {}
TIMESTAMP = datetime(2026, 12, 4, tzinfo=timezone.utc)


def read(path):
    path = Path(path)
    if path not in SOURCES:
        SOURCES[path] = hashlib.sha256(path.read_bytes()).hexdigest()
    frame = pd.read_csv(path, sep="\t")
    frame.insert(0, "source_line", np.arange(2, len(frame) + 2))
    frame.insert(0, "source_path", path.as_posix())
    return frame


def panel(frame, key, **fields):
    return frame.assign(panel=key, **fields)


def figure(height, cols=1, rows=1, **kwargs):
    return plt.subplots(rows, cols, figsize=(183 / 25.4, height / 25.4),
                        layout="constrained", **kwargs)


def points(ax, x, y, color=BLUE, marker="o", **kwargs):
    ax.scatter(x, y, marker=marker, s=29, facecolor=color, edgecolor=EDGE,
               linewidth=.55, zorder=3, **kwargs)


def zero(ax, vertical=False):
    (ax.axvline if vertical else ax.axhline)(0, color=REFERENCE, linewidth=.65, zorder=0)


def primary():
    frame = read("roles/B/peer_review/hypoxic1_sensitivity.tsv")
    return frame.query("threshold == .9 and rule == 'exclusive' and evidence == 'relative' "
                       "and first in ['necrosis', 'perinecrotic', 'pseudopalisade'] "
                       "and second == 'cellular' and scope == 'all_sections' and minimum == 20").copy()


def pathology():
    data = primary()
    labels = {"necrosis": "Necrotic core", "perinecrotic": "Perinecrotic",
              "pseudopalisade": "Pseudopalisade"}
    assert set(data["first"]) == set(labels)
    data = data.set_index("first", drop=False).loc[list(labels)]
    strict = read(PATH / "pseudopalisade.tsv").query("scope == 'same_section'").assign(
        patient="AT15", section="AT15-BRA-4-FO-C3-S33")
    weights = read(PATH / "core_weights.tsv")
    nearest = read(PATH / "core_nearest_250um.tsv")
    assert list(data.n_revised) == [4, 4, 1]
    fig, (a, b) = figure(89, cols=2, gridspec_kw={"width_ratios": [1.12, 1]})
    ticks = np.arange(4)
    points(a, ticks[:3]-.11, 100*data.pooled_revised, GOLD, "s", label="Pooled spots")
    points(a, ticks[:3]+.11, 100*data.equal_revised, BLUE, "D", label="Equal patients")
    points(a, [3], 100*strict.equal, BLUE, "D")
    zero(a)
    a.set(title="A   Pathology and pooling", xticks=ticks, xticklabels=[
        "Core\n4 patients", "Perinecrotic\n4 patients", "Palisade\nAT15", "Same slice\nAT15"],
        ylabel="Hypoxic 1 share difference (pp)")
    a.legend(loc="upper right")
    a.margins(y=.29)
    nearest = nearest.set_index("patient", drop=False).loc[weights.patient]
    assert nearest.patient.tolist() == weights.patient.tolist()
    for i, (_, row) in enumerate(weights.iterrows()):
        b.plot([i-.09, i+.09], [100*row.delta, 100*nearest.iloc[i].difference], color=CONNECTOR, lw=.8)
    x = np.arange(len(weights))
    points(b, x-.09, 100*weights.delta, BLUE, label="All eligible spots")
    points(b, x+.09, 100*nearest.difference, GREEN, "^", label="Controls within 250 µm")
    zero(b)
    b.set(title="B   Necrotic core by patient", xticks=x, xticklabels=weights.patient)
    b.margins(y=.28)
    b.legend(loc="upper left")
    keys = read("roles/B/peer_review/revised/patient_contrasts.tsv.gz").query(
        "threshold == .9 and rule == 'exclusive' and evidence == 'relative' "
        "and metric == 'hypoxic1' and second == 'cellular' and minimum == 20 and eligible")
    keys = keys.loc[keys["first"].isin(labels) &
                    (keys.scope.eq("all_sections") | keys["first"].eq("pseudopalisade"))]
    return fig, [panel(data, "A"), panel(strict, "A"), panel(weights, "B"), panel(nearest, "B"),
                 panel(keys, "A", row_role="patient_denominator")]


def umi():
    genes = ["HILPDA", "BNIP3L", "VEGFA", "AKAP12", "ANXA2"]
    data = read(SITE / "inputs/S08-patient-marker.tsv").query(
        "contrast_region == 'pseudopalisade' and delta.notna()", engine="python")
    assert data.patient.unique().tolist() == ["AT15"] and set(data.gene) == set(genes)
    data = data.set_index("gene", drop=False).loc[genes]
    sections = read(B / "site-validation/S08-section-marker.tsv").query(
        "patient == 'AT15' and region in ['pseudopalisade', 'cellular'] and gene in @genes and valid > 0")
    fig, (a, b) = figure(71, cols=2, sharey=True)
    y = np.arange(len(data))
    for ax, mask, title in [(a, np.ones(len(data), bool), "A   All markers"),
                            (b, data.gene.ne("VEGFA"), "B   Expanded scale")]:
        points(ax, data.delta[mask], y[mask])
        zero(ax, vertical=True)
        ax.set(title=title)
    a.set(yticks=y, yticklabels=genes, ylim=(4.5, -.5))
    fig.supxlabel("Pseudopalisade minus cellular tumour (marker UMI per 10,000 UMI)")
    return fig, [panel(data, "A"), panel(data.loc[data.gene.ne("VEGFA")], "B"),
                 panel(sections, "A/B", row_role="section_denominator")]


def xenium():
    genes = ["HILPDA", "BNIP3L", "VEGFA", "AKAP12", "ANXA2", "AQP4", "SLC1A3", "ALDH1L1"]
    data = read(XEN / "S11-patient-pairs.tsv")
    absent = read(XEN / "S11-exclusions.tsv").query("reason == 'gene_absent_in_panel'")
    specimens = read(XEN / "S11-specimen-pairs.tsv")
    assert data.groupby("panel").patient.nunique().to_dict() == {315: 8, 460: 1}
    assert not data.duplicated(["panel", "gene", "patient"]).any()
    assert len(absent.groupby(["panel", "gene"])) == 7
    fig, axes = figure(89, cols=2, sharex=True, sharey=True)
    audit = []
    for ax, plex, key in zip(axes, [315, 460], "AB"):
        zero(ax, vertical=True)
        for y, gene in enumerate(genes):
            group = data.loc[data.panel.eq(plex) & data.gene.eq(gene)].sort_values("patient")
            if group.empty:
                ax.text(.96, y, "Not on panel", transform=ax.get_yaxis_transform(), ha="right", va="center")
            else:
                offsets = np.linspace(-.17, .17, len(group)) if len(group) > 1 else np.zeros(1)
                points(ax, group.difference, y + offsets, BLUE if y < 5 else GREEN, "o" if y < 5 else "D")
                audit.append(panel(group.rename(columns={"panel": "plex"}), key, plot_y=y+offsets))
        ax.set(yticks=range(8), yticklabels=genes, title=f"{key}   {plex}-plex · " +
               ("8 patients" if plex == 315 else "AT6"))
        for source, role in [(absent, "target_absent"), (specimens, "specimen_denominator")]:
            audit.append(panel(source.loc[source.panel.eq(plex)].rename(columns={"panel": "plex"}),
                               key, row_role=role))
    axes[0].set_ylim(7.5, -.5)
    fig.supxlabel("Paired difference per 10,000 transcripts")
    return fig, audit


def at14():
    main = read(AT / "abundance/hypoxic.tsv")
    auxiliary = read(AT / "auxiliary/hypoxic.tsv")
    data = pd.concat([main.query("left == 'published'"),
                      auxiliary.query("left == 'published' and right == 'checkpoint-40'")])
    universe = read(AT / "abundance/abundance.tsv")
    assert len(universe) == 1068 and universe.state.nunique() == 89
    assert not universe.duplicated(["section", "state", "left", "right"]).any()
    data = data.assign(patient="AT14")
    sections = sorted(data.section.unique())
    assert len(data) == 24 and len(sections) == 4 and data.groupby("section").valid_spots.first().sum() == 13387
    fig, axes = figure(143, cols=2, rows=3, sharex=True)
    schemes = [("joint-35", "35 · alternate reference", GOLD, "s", -.20),
               ("checkpoint-40", "40 · same reference", LILAC, "^", 0),
               ("joint-300", "Exact 300", BLUE, "o", .20)]
    audit = []
    for r, (metric, title) in enumerate([("spearman", "Spearman ρ"), ("signed_difference", "Mean signed bias"),
                                         ("mae", "Mean absolute error")]):
        for c, state in enumerate(["Hypoxic 1", "Hypoxic 2"]):
            ax = axes[r, c]
            key = "ABCDEF"[2*r+c]
            for layer, label, color, marker, offset in schemes:
                subset = data.loc[data.state.eq(state) & data.right.eq(layer)].set_index("section", drop=False).loc[sections]
                x = np.arange(4)+offset
                points(ax, x, subset[metric], color, marker, label=label)
                audit.append(panel(subset, key, metric=metric, plot_x=x, plot_y=subset[metric]))
            if metric == "signed_difference":
                zero(ax)
            ax.set(title=f"{key}   {state}" if r == 0 else key)
            if c == 0:
                ax.set_ylabel(title)
            if r == 2:
                ax.set(xticks=range(4), xticklabels=[s.split("-FO-")[1] for s in sections], xlabel="AT14 FO section")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", ncols=3)
    audit.append(panel(auxiliary.query("left == 'joint-300' and right == 'checkpoint-40'"), "A–F",
                       row_role="direct_same_reference_40_minus_300", patient="AT14"))
    audit.append(panel(main.query("left == 'joint-35' and right == 'joint-300'"), "A–F",
                       row_role="direct_joint_change_300_minus_35", patient="AT14"))
    return fig, audit


def rna_visium():
    site = read(SITE / "inputs/S04-site-distance.tsv")
    directions = read(SITE / "inputs/S04-within-patient.tsv")
    patients = read(SITE / "review/S04-plotted-patient-means.tsv").sort_values("mean_other_minus_same")
    assert len(site) == 49 and len(directions) == 164 and directions.other_minus_same.gt(0).sum() == 109
    assert len(patients) == 12 and patients.mean_other_minus_same.gt(0).all()
    fig, (a, b) = figure(110, cols=2)
    points(a, directions.same_site_js, directions.other_site_js, BLUE)
    bounds = (0, max(directions.same_site_js.max(), directions.other_site_js.max())*1.05)
    a.plot(bounds, bounds, color=REFERENCE, lw=.7)
    a.set(title="A   Directed comparisons (164)", xlabel="Same-site distance",
          ylabel="Off-site distance", xlim=bounds, ylim=bounds, aspect="equal")
    points(b, patients.mean_other_minus_same, range(len(patients)), GREEN, "D")
    zero(b, vertical=True)
    b.set(title="B   Patient means (12)", xlabel="Off-site minus same-site distance",
          yticks=range(len(patients)), yticklabels=patients.patient)
    sections = read(B / "site-validation/S04-section-keys.tsv")
    return fig, [panel(directions, "A"), panel(patients, "B"), panel(site, "A", row_role="site_denominator"),
                 panel(sections, "A", row_role="section_keys")]


def reconciliation():
    data = read(C / "bc-palisade-patient-equal.tsv").query("model in ['B', 'C']").copy()
    sections = read(C / "bc-palisade-sections.tsv").query("patient == 'AT15'")
    s33 = sections.loc[sections.section.eq("AT15-BRA-4-FO-C3-S33")].iloc[0]
    assert (s33.B_n_pseudopalisade, s33.B_n_cellular, s33.C_n_pseudopalisade, s33.C_n_cellular) == (26, 4, 26, 33)
    patients = read(C / "bc-palisade-patients.tsv")
    data = data.rename(columns={"patients": "patient"})
    assert len(data) == 4 and data.patient_n.tolist() == [1, 1, 0, 1]
    assert data.n_cellular.tolist() == [14435, 21522, 0, 33]
    fig, axes = figure(66, cols=2, sharex=True, sharey=True)
    for ax, scope, key, label in zip(axes, ["all_sections", "same_section"], "AB",
                                     ["All AT15 sections", "AT15 · section S33"]):
        for y, model in enumerate("BC"):
            row = data.loc[data.scope.eq(scope) & data.model.eq(model)].iloc[0]
            if row.patient_n:
                value = row.delta_percentage_points
                points(ax, [value], [y], GOLD if model == "B" else BLUE, "s" if model == "B" else "o")
                ax.annotate(f"{value:+.2f} pp · {row.n_pseudopalisade:,}/{row.n_cellular:,} spots",
                            (value, y), xytext=(-7, 0), textcoords="offset points", va="center", ha="right")
            else:
                ax.text(.06, y, "Ineligible · 26/4 spots", transform=ax.get_yaxis_transform(), va="center")
        ax.set(title=f"{key}   {label}", yticks=[0, 1], yticklabels=["B strict mask", "C recomputation"],
               ylim=(1.5, -.5), xlim=(0, 20))
    fig.supxlabel("Hypoxic 1 share difference (percentage points)")
    data["plot_y"] = data.model.map({"B": 0, "C": 1})
    data["section"] = data.scope.map({"same_section": "AT15-BRA-4-FO-C3-S33"})
    return fig, [panel(data.query("scope == 'all_sections'"), "A"), panel(data.query("scope == 'same_section'"), "B"),
                 panel(sections, "A/B", row_role="section_denominator"),
                 panel(patients, "A/B", row_role="patient_eligibility")]


def sensitivity():
    support = read(B / "figures-267db5c-v2/support_input.tsv")
    data = read("roles/B/peer_review/hypoxic1_sensitivity.tsv").query(
        "rule == 'exclusive' and evidence == 'relative' and second == 'cellular' and minimum == 20 "
        "and scope == 'all_sections' and first in ['pseudopalisade', 'necrosis', 'perinecrotic']")
    assert len(support) == 9 and len(data) == 6
    fig, (a, b) = figure(91, cols=2)
    for i, (threshold, scope, label, color, marker) in enumerate([
        (.75, "all_sections", "0.75 · all sections", GOLD, "s"),
        (.90, "all_sections", "0.90 · all sections", BLUE, "o"),
        (.90, "same_section", "0.90 · same section", LILAC, "^")]):
        group = support.loc[support.threshold.eq(threshold) & support.scope.eq(scope)]
        x = group.minimum + (i-1)*.45
        a.plot(x, group.n_patients, color=color, lw=.8, linestyle=("-", "--", ":")[i])
        points(a, x, group.n_patients, color, marker, label=label)
        support.loc[group.index, "plot_x"] = x
    a.set(title="A   Pseudopalisade eligibility", xticks=[5, 10, 20], xlabel="Minimum spots per arm",
          ylabel="Eligible patients (of 12)", yticks=[0, 1, 2, 3], ylim=(0, 4.4))
    a.legend(loc="upper right")
    order = ["pseudopalisade", "perinecrotic", "necrosis"]
    for i, (threshold, color, marker) in enumerate([(.75, GOLD, "s"), (.9, BLUE, "o")]):
        group = data.loc[data.threshold.eq(threshold)].set_index("first", drop=False).loc[order]
        x = np.arange(3) + (i-.5)*.22
        points(b, x, 100*(group.pooled_revised-group.equal_revised), color, marker, label=f"{threshold:.2f} overlap")
    zero(b)
    b.set(title="B   Effect of spot pooling", xticks=range(3), xticklabels=["Palisade", "Perinecrotic", "Core"],
          ylabel="Pooled minus equal-patient estimate (pp)")
    b.legend(loc="lower left")
    b.margins(y=.31)
    return fig, [panel(support, "A"), panel(data, "B", plot_y=100*(data.pooled_revised-data.equal_revised))]


FIGURES = {
    "01-hypoxia-pathology": pathology, "02-pseudopalisade-umi": umi, "03-xenium": xenium,
    "11-at14": at14, "S02-rna-visium": rna_visium, "S06-pseudopalisade": reconciliation,
    "S08-sensitivity": sensitivity,
}


def main(out, font):
    assert ft2font.FT2Font(font).postscript_name == "ArialMT"
    font_manager.fontManager.addfont(font)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 9, "axes.titlesize": 9,
        "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
        "pdf.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "4468d2a",
        "figure.facecolor": "white", "axes.facecolor": "white",
        "text.color": "black", "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black",
    })
    out.mkdir(parents=True, exist_ok=False)
    for stem, make in FIGURES.items():
        fig, tables = make()
        fig.canvas.draw()
        for label in fig.findobj(Text):
            size = label.get_fontsize()
            assert size >= 9, (stem, label.get_text(), size)
            label.set_fontproperties(font_manager.FontProperties(fname=font, size=size))
            label.set_color("black")
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        inactive_ticks = set()
        for ax in fig.axes:
            for axis in (ax.xaxis, ax.yaxis):
                low, high = sorted(axis.get_view_interval())
                for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                    if not low <= tick.get_loc() <= high:
                        inactive_ticks.update((tick.label1, tick.label2))
        for label in fig.findobj(Text):
            if label not in inactive_ticks and label.get_visible() and label.get_text():
                box = label.get_window_extent(renderer)
                assert 0 <= box.x0 < box.x1 <= fig.bbox.width and 0 <= box.y0 < box.y1 <= fig.bbox.height, (stem, label.get_text(), box)
        fig.savefig(out / f"{stem}.pdf", metadata={"CreationDate": TIMESTAMP, "ModDate": TIMESTAMP})
        fig.savefig(out / f"{stem}.svg", metadata={"Date": TIMESTAMP.isoformat()})
        fig.savefig(out / f"{stem}.png", dpi=320)
        plt.close(fig)
        pd.concat(tables, ignore_index=True).to_csv(out / f"{stem}.tsv", sep="\t", index=False, na_rep="NA")
    (out / "sources.sha256").write_text("".join(f"{sha}  {path}\n" for path, sha in sorted(SOURCES.items())))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--font", type=Path, default=Path("/System/Library/Fonts/Supplemental/Arial.ttf"))
    main(**vars(parser.parse_args()))
