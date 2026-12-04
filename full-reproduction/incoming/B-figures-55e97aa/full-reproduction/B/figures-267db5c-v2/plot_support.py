"""Render the patient-count supplement adjacent to pathology panel A."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager, ft2font
from matplotlib.text import Text

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE)
    parser.add_argument("--font", type=Path, default=Path("/System/Library/Fonts/Supplemental/Arial.ttf"))
    args = parser.parse_args()
    if ft2font.FT2Font(args.font).postscript_name != "ArialMT":
        parser.error("Specify Arial Regular")
    with (HERE / "support_input.tsv").open(newline="") as file:
        rows = {(r["scope"], float(r["threshold"]), int(r["minimum"])): r
                for r in csv.DictReader(file, delimiter="\t")}
    style = {"font.size": 9, "text.color": "#000000", "axes.labelcolor": "#000000",
             "xtick.color": "#000000", "ytick.color": "#000000", "axes.edgecolor": "#666666",
             "axes.linewidth": .6, "pdf.fonttype": 42}
    specs = [("all_sections", .75, "#66A9CF", "All sections, 0.75"),
             ("all_sections", .90, "#0072B2", "All sections, 0.90"),
             ("same_section", .90, "#E69F00", "Same section, 0.90")]
    args.out.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(style):
        fig, ax = plt.subplots(figsize=(105/25.4, 71/25.4))
        fig.subplots_adjust(left=.17, right=.98, bottom=.20, top=.68)
        for j, (scope, threshold, color, label) in enumerate(specs):
            take = [rows[scope, threshold, minimum] for minimum in (5, 10, 20)]
            x = [k + (j-1)*.25 for k in range(3)]
            n = [int(r["n_patients"]) for r in take]
            ax.bar(x, n, width=.22, color=color, label=label)
            for pos, count, row in zip(x, n, take, strict=True):
                ax.text(pos, count+.08, f"{count}/{row['cohort_n']}", ha="center", va="bottom")
        ax.set(ylim=(0, 3.55), yticks=[0, 1, 2, 3], xticks=range(3), xticklabels=["5", "10", "20"],
               ylabel="Eligible patients", xlabel="Minimum valid spots per arm")
        ax.spines[["right", "top"]].set_visible(False)
        ax.legend(loc="lower left", bbox_to_anchor=(-.02, 1.01), frameon=False, borderaxespad=0)
        fig.draw_without_rendering()
        font = font_manager.FontProperties(fname=args.font, size=9)
        for label in fig.findobj(Text):
            label.set_fontproperties(font)
        fig.savefig(args.out/"support.pdf", metadata={"CreationDate": None, "ModDate": None})
        fig.savefig(args.out/"support.png", dpi=300)
        plt.close(fig)


if __name__ == "__main__":
    main()
