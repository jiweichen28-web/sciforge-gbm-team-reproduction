"""Draw pathology panels from the supplied, checked TSV files."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, ft2font
import matplotlib.pyplot as plt
from matplotlib.text import Text

HERE = Path(__file__).resolve().parent
BLUE, ORANGE, GREY = "#0072B2", "#E69F00", "#666666"
DIFFERENCE = "Hypoxic 1 difference (percentage points)"


def read(name):
    with (HERE/name).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def panel(ax, title, xlabel, labels, values, limits, *, colors=None, markers=None, notes=None):
    rows = list(reversed(range(len(labels))))
    ax.set(yticks=rows, yticklabels=labels, xlim=limits, ylim=(-.55, len(rows)-.45), xlabel=xlabel)
    ax.set_title(title, loc="left", pad=6)
    ax.axvline(0, color=GREY, lw=.6, zorder=0)
    colors = colors or [BLUE]*len(rows)
    markers = markers or ["o"]*len(rows)
    for i, (y, x, color, marker) in enumerate(zip(rows, values, colors, markers, strict=True)):
        ax.scatter(x, y, s=27, color=color, marker=marker, linewidths=0, zorder=3)
        if notes and notes[i]:
            offset = -6 if x < 0 else 6
            ax.annotate(notes[i], (x, y), (offset, 0), textcoords="offset points",
                        va="center", ha="right" if offset < 0 else "left")
    ax.spines[["left", "right", "top"]].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=5)
    ax.tick_params(axis="x", length=3, width=.6)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE)
    parser.add_argument("--font", type=Path,
                        default=Path("/System/Library/Fonts/Supplemental/Arial.ttf"))
    args = parser.parse_args()
    if ft2font.FT2Font(args.font).postscript_name != "ArialMT":
        parser.error("Specify Arial Regular (--font)")
    args.out.mkdir(parents=True, exist_ok=True)
    spec = {"font.size": 9, "pdf.fonttype": 42, "text.color": "#000000",
            "axes.labelcolor": "#000000", "xtick.color": "#000000", "ytick.color": "#000000",
            "axes.edgecolor": GREY, "axes.linewidth": .6, "figure.facecolor": "white"}
    with plt.rc_context(spec):
        fig, grid = plt.subplots(2, 2, figsize=(183/25.4, 126/25.4))
        fig.subplots_adjust(left=.17, right=.96, bottom=.12, top=.92, wspace=.62, hspace=.58)
        a, b, c, d = grid.flat
        pseudo = read("pseudopalisade.tsv")
        panel(a, "A  Pseudopalisade", DIFFERENCE, ["All sections", "Same section"],
              [100*float(x["equal"]) for x in pseudo], (-3, 36), colors=[BLUE, ORANGE], markers=["o","D"],
              notes=[f"{100*float(x['equal']):+.2f} ({x['n_patients']}/{x['cohort']})" for x in pseudo])
        core = sorted(read("core_weights.tsv"), key=lambda x: int(x["patient"][2:]))
        agg, = read("core_summary.tsv")
        vals = [100*float(r["delta"]) for r in core] + [100*float(agg[k]) for k in ("pooled","equal")]
        panel(b, "B  Necrotic core: weighting", DIFFERENCE,
              [x["patient"] for x in core]+["Pooled spots","Patient equal"], vals, (-23,70),
              colors=[BLUE]*4+[GREY,ORANGE], markers=["o"]*4+["s","D"],
              notes=[""]*4+[f"{x:+.2f}" for x in vals[-2:]])
        near = sorted(read("core_nearest_250um.tsv"), key=lambda x: int(x["patient"][2:]))
        vals = [100*float(r["difference"]) for r in near]
        panel(c, "C  Necrotic core: matches within 250 microns", DIFFERENCE,
              [r["patient"] for r in near], vals, (-4,44), notes=[f"{x:+.2f}" for x in vals])
        ivy = read("ivy_markers.tsv")
        panel(d, "D  Ivy GAP: CTpan versus cellular tumor", "Difference in log2(FPKM + 1)",
              [r["gene_symbol"] for r in ivy], [float(r["equal_mean"]) for r in ivy],
              (-.3,5.8), notes=[f"{r['positive']}/{r['patients']}" for r in ivy])
        fig.draw_without_rendering()
        for label in fig.findobj(Text):
            label.set_fontproperties(font_manager.FontProperties(fname=args.font, size=9))
        fig.savefig(args.out/"pathology.pdf", metadata={"CreationDate": None, "ModDate": None})
        fig.savefig(args.out/"pathology.png", dpi=300)
        plt.close(fig)


if __name__ == "__main__":
    main()
