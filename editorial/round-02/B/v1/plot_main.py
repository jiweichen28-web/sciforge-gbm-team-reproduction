"""从随稿输入绘制乙主图。"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, ft2font
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
LABEL = "Hypoxic 1 比例差（百分点）"
DIRECTION = "假栅栏减细胞性肿瘤"
COLORS = ("#0072B2", "#E69F00")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT)
    parser.add_argument("--font", type=Path, default=Path("/System/Library/Fonts/STHeiti Light.ttc"))
    args = parser.parse_args()
    with (ROOT / "plot_input.tsv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    font = ft2font.FT2Font(args.font)
    needed = LABEL + DIRECTION + "".join(row["label"] for row in rows) + "−+0123456789."
    if any(not font.get_char_index(ord(char)) for char in needed):
        parser.error("字体缺少图中文字，请用 --font 指定含简体中文字形的无衬线字体")
    font_manager.fontManager.addfont(args.font)
    style = {
        "font.family": font.family_name, "font.size": 7, "pdf.fonttype": 42,
        "text.color": "#202124", "axes.labelcolor": "#202124",
        "xtick.color": "#202124", "ytick.color": "#202124",
        "axes.edgecolor": "#666666", "axes.linewidth": 0.55,
        "figure.facecolor": "white", "axes.facecolor": "white",
    }
    args.out.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(style):
        fig, ax = plt.subplots(figsize=(89 / 25.4, 47 / 25.4))
        fig.subplots_adjust(left=.24, right=.96, bottom=.36, top=.9)
        ax.axvline(0, color="#666666", linewidth=.65)
        ax.set(xlim=(-5, 24), ylim=(-.55, 1.55), xticks=[-5, 0, 5, 10, 15, 20])
        for y, row, color, marker in zip((1, 0), rows, COLORS, ("o", "D"), strict=True):
            value = 100 * float(row["effect_proportion"])
            ax.scatter(value, y, color=color, marker=marker, s=27, linewidths=0, zorder=3)
            ax.annotate(f"{value:+.2f}", (value, y), (6, 0), textcoords="offset points", va="center")
        ax.set_yticks([1, 0], [row["label"] for row in rows])
        ax.tick_params(axis="y", length=0, pad=5)
        ax.tick_params(axis="x", length=2.5, width=.55, pad=3)
        ax.spines[["left", "right", "top"]].set_visible(False)
        ax.set_xlabel(LABEL, labelpad=4)
        ax.text(.5, -.51, DIRECTION, transform=ax.transAxes, ha="center", fontsize=6)
        fig.savefig(args.out / "main.pdf", metadata={"CreationDate": None, "ModDate": None})
        fig.savefig(args.out / "main.png", dpi=300)
        plt.close(fig)


if __name__ == "__main__":
    main()
