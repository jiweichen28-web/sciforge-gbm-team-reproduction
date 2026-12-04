"""从随稿输入绘制乙主图。"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, ft2font
import matplotlib.pyplot as plt
from matplotlib.text import Text

ROOT = Path(__file__).resolve().parent
LABEL = "Hypoxic 1 proportion difference (percentage points)"
DIRECTION = "Pseudopalisade minus cellular tumor"
COLORS = ("#0072B2", "#E69F00")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT)
    parser.add_argument("--font", type=Path, default=Path("/System/Library/Fonts/Supplemental/Arial.ttf"))
    args = parser.parse_args()
    with (ROOT / "plot_input.tsv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    font = ft2font.FT2Font(args.font)
    if font.family_name != "Arial" or font.postscript_name != "ArialMT":
        parser.error("请用 --font 指定 Arial Regular（ArialMT）字体文件")
    style = {
        "font.size": 9, "pdf.fonttype": 42,
        "text.color": "#000000", "axes.labelcolor": "#000000",
        "xtick.color": "#000000", "ytick.color": "#000000",
        "axes.edgecolor": "#666666", "axes.linewidth": 0.55,
        "figure.facecolor": "white", "axes.facecolor": "white",
    }
    args.out.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(style):
        fig, ax = plt.subplots(figsize=(89 / 25.4, 47 / 25.4))
        fig.subplots_adjust(left=.35, right=.96, bottom=.36, top=.9)
        ax.axvline(0, color="#666666", linewidth=.65)
        ax.set(xlim=(-5, 28), ylim=(-.55, 1.55), xticks=[-5, 0, 5, 10, 15, 20])
        for y, row, color, marker in zip((1, 0), rows, COLORS, ("o", "D"), strict=True):
            value = 100 * float(row["effect_proportion"])
            ax.scatter(value, y, color=color, marker=marker, s=27, linewidths=0, zorder=3)
            ax.annotate(f"{value:+.2f}", (value, y), (6, 0), textcoords="offset points", va="center")
        ax.set_yticks([1, 0], [row["label"] for row in rows])
        ax.tick_params(axis="y", length=0, pad=5)
        ax.tick_params(axis="x", length=2.5, width=.55, pad=3)
        ax.spines[["left", "right", "top"]].set_visible(False)
        fig.text(.5, .19, LABEL, ha="center", va="center")
        fig.text(.5, .09, DIRECTION, ha="center", va="center")
        fig.draw_without_rendering()
        for label in fig.findobj(Text):
            label.set_fontproperties(font_manager.FontProperties(fname=args.font, size=9))
        fig.savefig(args.out / "main.pdf", metadata={"CreationDate": None, "ModDate": None})
        fig.savefig(args.out / "main.png", dpi=300)
        plt.close(fig)


if __name__ == "__main__":
    main()
