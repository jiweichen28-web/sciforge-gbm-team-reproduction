"""Extract frozen analysis rows and render the A expansion figures."""
import argparse
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
A = REPO / "full-reproduction/A"
NUCLEI = REPO / "roles/A/results"
BLUE, ORANGE = "#186491", "#b95321"


def read(path):
    return pd.read_csv(path, sep="\t")


def extracted():
    sites = read(NUCLEI / "site_pairs.tsv").query("level == 'coarse'").copy()
    sites["eligible_100"] = sites[["malignant_a", "malignant_b"]].min(axis=1).ge(100)
    all_comp = read(NUCLEI / "composition.tsv").query("level == 'coarse' and status == 'Malignant'")
    comp = all_comp.query(
        "patient == 'AT13' and level == 'coarse' and status == 'Malignant' and site != '__patient__'"
    )
    paired = read(A / "M01/output/paired_effects.tsv.gz").query(
        "patient != 'pooled' and ((state == 'Hypoxic' and gene == 'HILPDA') "
        "or (state == 'Gliosis-like' and gene == 'AQP4'))"
    )
    composition = read(A / "G03/full-key-check/independent_composition.tsv")
    survival = read(A / "V01/wang-original/km.tsv").query(
        "early == 7 and late == 2 and cohort in ['TCGA-CDR', 'Wang published']"
    )
    ivy = read(A / "S10/output/gene_effects.tsv.gz").query(
        "region == 'CTpan-reference-histology' and gene_symbol in "
        "['HILPDA','BNIP3L','VEGFA','AKAP12','ANXA2']"
    )
    return {
        "site-variation": sites,
        "at13-composition": comp,
        "patient-composition": all_comp.loc[all_comp.site.eq("__patient__")],
        "rna-atac": paired,
        "gbo-predictions": composition,
        "gbo-agreement": read(A / "G03/short-run/agreement.tsv"),
        "survival": survival,
        "ivy": ivy,
    }


def site_variation(ax, d):
    for i, (patient, rows) in enumerate(d.groupby("patient")):
        ax.scatter(rows.tv_pp, np.full(len(rows), i), s=12, c="#c4c4c4", zorder=2)
        eligible = rows.loc[rows.eligible_100]
        ax.scatter(eligible.tv_pp, np.full(len(eligible), i), s=12, c=BLUE, zorder=3)
    ax.set_yticks(range(d.patient.nunique()), sorted(d.patient.unique()))
    ax.invert_yaxis()
    ax.set_xlabel("Coarse-state total variation (percentage points)")
    for color, label in [(BLUE, "Both sites ≥100 malignant nuclei"), ("#c4c4c4", "At least one site <100")]:
        ax.scatter([], [], s=16, c=color, label=label)
    ax.legend(loc="lower left", bbox_to_anchor=(-.015, 1), ncol=2)


def patient_composition(ax, d):
    table = d.pivot(index="patient", columns="state", values="fraction_status")
    colors = [BLUE, ORANGE, "#367d5b", "#825383", "#b68b2c",
              "#72aeca", "#963e51", "#777777", "#bcbcbc"]
    bottom = np.zeros(len(table))
    for state, color in zip(table, colors):
        values = table[state].to_numpy() * 100
        ax.barh(range(len(table)), values, left=bottom, height=.67, color=color, label=state)
        bottom += values
    ax.set_yticks(range(len(table)), table.index)
    ax.invert_yaxis()
    ax.set(xlim=(0, 100), xlabel="Malignant state composition (%)")
    ax.legend(loc="lower left", bbox_to_anchor=(-.015, 1), ncol=3)


def at13(ax, d):
    table = d.pivot(index="site", columns="state", values="fraction_status")
    keys = ["AC-progenitor-like", "Hypoxic"]
    table["Other states"] = 1 - table[keys].sum(axis=1)
    bottom = np.zeros(len(table))
    for key, color in zip(keys + ["Other states"], [BLUE, ORANGE, "#aaaaaa"]):
        part = 100 * table[key].to_numpy()
        ax.barh(range(len(table)), part, left=bottom, color=color, label=key, height=.65)
        bottom += part
    counts = d.groupby("site").n_status.first()
    ax.set_yticks(range(len(table)), [f"{s.split('-')[-2]}-{s.split('-')[-1]}  (n={counts[s]:,})" for s in table.index])
    ax.invert_yaxis()
    ax.set(xlim=(0, 100), xlabel="Malignant state composition (%)")
    ax.legend(loc="lower left", bbox_to_anchor=(-.015, 1), ncol=3)


def paired(axes, d):
    for ax, gene in zip(axes, ["HILPDA", "AQP4"]):
        rows = d.loc[d.gene.eq(gene)].sort_values("patient")
        ax.axvline(0, lw=.7, color="#777777")
        ax.axhline(0, lw=.7, color="#777777")
        ax.scatter(rows.rna_delta, rows.atac_delta, s=17, color=BLUE)
        for row in rows.itertuples():
            if gene == "AQP4" and row.patient in {"AT3", "AT4", "AT7"}:
                ax.annotate(row.patient, (row.rna_delta, row.atac_delta), xytext=(0, 4),
                            textcoords="offset points", ha="center")
        ax.set_title(f"{gene} / {rows.state.iloc[0]}")
        ax.set_xlabel("RNA mean difference")
    axes[0].set_ylabel("ATAC gene-score difference")


def gbo_composition(ax, d):
    order = ["parse_data", "xenium_GFP_data"]
    table = d.pivot_table(index="study", columns="independent_prediction", values="n", aggfunc="sum", fill_value=0).loc[order]
    top = table.sum().nlargest(5).index.tolist()
    total = table.sum(axis=1)
    chart = table[top].copy()
    chart["Other"] = total - chart.sum(axis=1)
    bottom = np.zeros(2)
    for state, color in zip(chart, [BLUE, ORANGE, "#367d5b", "#825383", "#b68b2c", "#bcbcbc"]):
        part = chart[state].to_numpy() / total.to_numpy() * 100
        ax.barh([0, 1], part, left=bottom, color=color, label=state, height=.55)
        bottom += part
    ax.set_yticks([0, 1], ["Parse", "Xenium GFP"])
    ax.invert_yaxis()
    ax.set(xlim=(0, 100), xlabel="Independent short-fit predictions (%)")
    ax.legend(loc="lower left", bbox_to_anchor=(-.015, 1), ncol=3)


def gbo_agreement(ax, d):
    d = d.set_index("study").loc[["GBM-space", "parse_data", "xenium_GFP_data"]]
    values = d.exact_prediction_agreement / d.published_label_rows * 100
    ax.barh(range(3), values, height=.48, color=["#888888", BLUE, BLUE])
    for i, v in enumerate(values):
        ax.text(v + 1, i, f"{v:.1f}%", va="center")
    ax.set_yticks(range(3), ["Atlas (reference)", "Parse (query)", "Xenium GFP (query)"])
    ax.invert_yaxis()
    ax.set(xlim=(0, 100), xlabel="Exact agreement with published labels (%)")


def survival(axes, d):
    xmax = d.days.max() / 365.25
    for ax, cohort in zip(axes, ["TCGA-CDR", "Wang published"]):
        block = d.loc[d.cohort.eq(cohort)]
        for arm, name, color in [("early", "NPC-OPC-like 1", BLUE), ("late", "Gliosis-hypoxia", ORANGE)]:
            rows = block.loc[block.arm.eq(arm)].sort_values("days")
            ax.step(rows.days / 365.25, rows.survival, where="post", label=name, color=color)
            censored = rows.loc[rows.censored.gt(0)]
            ax.plot(censored.days / 365.25, censored.survival, ls="", marker="+", ms=4, color=color)
        ax.set(xlim=(0, xmax), ylim=(0, 1.04), xlabel="Years",
               title=cohort if cohort == "TCGA-CDR" else "CPTAC (Wang)")
    axes[0].set_ylabel("Overall survival")
    axes[0].legend(loc="lower left", bbox_to_anchor=(0, 1.12), ncol=2)


def ivy(ax, d):
    d = d.sort_values("mean")
    ax.barh(d.gene_symbol, d["mean"], height=.55, color=BLUE)
    ax.set_xlabel("Mean paired difference in log1p(FPKM)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    font = font_manager.findfont("Arial", fallback_to_default=False)
    assert "Arial" in Path(font).name
    mpl.rcParams.update({
        "font.family": "Arial", "font.size": 9, "axes.titlesize": 9, "legend.fontsize": 9,
        "text.color": "black", "axes.labelcolor": "black", "axes.titlecolor": "black",
        "xtick.color": "black", "ytick.color": "black", "axes.spines.top": False,
        "axes.spines.right": False, "legend.frameon": False, "svg.fonttype": "none",
        "svg.hashsalt": "gbm-expansion-a", "legend.handlelength": 1.3, "legend.columnspacing": 1.1,
    })
    specs = {
        "site-variation": (site_variation, 155, 92, 1),
        "at13-composition": (at13, 150, 56, 1),
        "patient-composition": (patient_composition, 173, 103, 1),
        "rna-atac": (paired, 162, 73, 2),
        "gbo-predictions": (gbo_composition, 166, 51, 1),
        "gbo-agreement": (gbo_agreement, 125, 52, 1),
        "survival": (survival, 162, 75, 2),
        "ivy": (ivy, 105, 59, 1),
    }
    for name, table in extracted().items():
        draw, w, h, n = specs[name]
        dest = args.out / name
        dest.mkdir(parents=True, exist_ok=True)
        table.to_csv(dest / "input.tsv", sep="\t", index=False)
        fig, axes = plt.subplots(1, n, figsize=(w / 25.4, h / 25.4), layout="constrained")
        draw(axes, table)
        svg = dest / "main.svg"
        fig.savefig(svg, metadata={"Date": None})
        svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
        fig.savefig(dest / "main.png", dpi=300)
        plt.close(fig)


if __name__ == "__main__":
    main()
