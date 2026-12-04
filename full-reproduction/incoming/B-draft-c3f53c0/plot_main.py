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
DIRECTION = "Necrotic core minus cellular tumor"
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
        fig, ax = plt.subplots(figsize=(89 / 25.4, 57 / 25.4))
        fig.subplots_adjust(left=.20, right=.96, bottom=.29, top=.94)
        ax.axvline(0, color="#666666", linewidth=.65)
        ax.set(xlim=(-9, 44), ylim=(-.55, 3.55), xticks=[-5, 0, 10, 20, 30, 40])
        rows = sorted(rows, key=lambda row: int(row["patient"].removeprefix("AT")))
        positions = list(reversed(range(len(rows))))
        for y, row in zip(positions, rows, strict=True):
            value = 100 * float(row["mean_delta"])
            color, marker = (COLORS[0], "o") if value >= 0 else (COLORS[1], "D")
            ax.scatter(value, y, color=color, marker=marker, s=26, linewidths=0, zorder=3)
            offset = 6 if value >= 0 else -6
            ax.annotate(f"{value:+.2f}", (value, y), (offset, 0), textcoords="offset points",
                        va="center", ha="left" if offset > 0 else "right")
        ax.set_yticks(positions, [row["patient"] for row in rows])
        ax.tick_params(axis="y", length=0, pad=5)
        ax.tick_params(axis="x", length=2.5, width=.55, pad=3)
        ax.spines[["left", "right", "top"]].set_visible(False)
        fig.text(.5, .154, LABEL, ha="center", va="center")
        fig.text(.5, .072, DIRECTION, ha="center", va="center")
        fig.draw_without_rendering()
        for label in fig.findobj(Text):
            label.set_fontproperties(font_manager.FontProperties(fname=args.font, size=9))
        fig.savefig(args.out / "main.pdf", metadata={"CreationDate": None, "ModDate": None})
        fig.savefig(args.out / "main.png", dpi=300)
        plt.close(fig)


if __name__ == "__main__":
    main()
