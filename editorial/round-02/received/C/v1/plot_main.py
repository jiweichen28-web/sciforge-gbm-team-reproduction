"""Draw the four AT10 seed compositions, or extract them from the sealed table."""
import argparse
import csv
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties, findfont
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
SOURCE = Path("roles/C/tables/clone_composition.tsv")
VERSION = "292c83bcddfd7f1fe6b23b77bdc00ef7c57c1cc0"
SITES = ["AT10-BRA-5-FO-1", "AT10-BRA-5-FO-2"]
CLONES = ["1", "2"]
GROUPS = [(site, clone) for site in SITES for clone in CLONES]
PALETTE = [
    ("AC-progenitor-like", "#56B4E9", ""),
    ("AC-gliosis-like", "#F0E442", ".."),
    ("Gliosis-like", "#CC79A7", "xx"),
    ("Hypoxic", "#E69F00", "//"),
    ("OPC-NPC-like", "#009E73", "||"),
    ("OPC-like", "#0072B2", ".."),
    ("OPC-neuronal-like", "#999999", "\\\\"),
    ("NPC-neuronal-like", "#D55E00", "++"),
    ("Proliferative", "#F1F1F1", "----"),
]
FIELDS = ["source_commit", "probability_gt", "site", "selection", "clone", "level", "state",
          "n", "clone_n", "fraction", "supported", "rgb_hex", "hatch"]


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def extract():
    selected = [r for r in read(SOURCE) if r["probability_gt"] == "0.9"
                and r["selection"] == "joint_seed" and r["level"] == "coarse"
                and (r["site"], r["clone"]) in GROUPS]
    indexed = {(r["site"], r["clone"], r["state"]): r for r in selected}
    assert len(indexed) == len(selected) == len(GROUPS) * len(PALETTE)
    with (HERE / "plot_input.tsv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for site, clone in GROUPS:
            for state, rgb, hatch in PALETTE:
                row = indexed[(site, clone, state)]
                exact = Fraction(int(row["n"]), int(row["clone_n"]))
                assert abs(float(exact) - float(row["fraction"])) < 1e-10
                writer.writerow(dict(row, source_commit=VERSION, fraction=format(float(exact), ".17g"),
                                     rgb_hex=rgb, hatch=hatch or 'none'))


def cjk_font():
    candidates = ["Arial Unicode MS", "Noto Sans CJK SC", "Source Han Sans SC", "PingFang SC", "Heiti TC"]
    for family in candidates:
        prop = FontProperties(family=family, size=7)
        try:
            findfont(prop, fallback_to_default=False)
        except ValueError:
            continue
        return prop
    raise RuntimeError("Install Arial Unicode MS or Noto Sans CJK SC for the editable axis label.")


def plot():
    rows = read(HERE / "plot_input.tsv")
    indexed = {(r["site"], r["clone"], r["state"]): r for r in rows}
    assert len(indexed) == len(rows) == len(GROUPS) * len(PALETTE)
    matplotlib.rcParams.update({
        "svg.fonttype": "none", "svg.hashsalt": "gbm-round02-c",
        "font.family": ["DejaVu Sans"], "font.size": 7, "axes.linewidth": .5,
        "axes.labelcolor": "#202020", "text.color": "#202020",
        "xtick.color": "#202020", "ytick.color": "#202020", "hatch.linewidth": .35,
        "figure.facecolor": "white", "savefig.facecolor": "white",
    })
    fig, ax = plt.subplots(figsize=(183 / 25.4, 96 / 25.4))
    fig.subplots_adjust(left=.12, right=.96, top=.90, bottom=.32)
    x = [0, 1, 2.65, 3.65]
    handles = []
    for j, (site, clone) in enumerate(GROUPS):
        group = [indexed[(site, clone, state)] for state, _, _ in PALETTE]
        denominator = int(group[0]["clone_n"])
        assert sum(int(r["n"]) for r in group) == denominator
        base = 0
        for row, (state, rgb, hatch) in zip(group, PALETTE):
            n = int(row["n"])
            assert int(row["clone_n"]) == denominator and row["source_commit"] == VERSION
            assert row["rgb_hex"] == rgb and row["hatch"] == (hatch or "none")
            assert float(row["fraction"]) == n / denominator
            assert (row["supported"] == "True") == (n >= 10 and Fraction(n, denominator) >= Fraction(3, 100))
            ax.bar(x[j], 100 * n / denominator, bottom=100 * base / denominator,
                   width=.65, color=rgb, edgecolor="#343434", linewidth=.30, hatch=hatch)
            base += n
            if j == 0:
                handles.append(Patch(facecolor=rgb, edgecolor="#343434", linewidth=.30,
                                     hatch=hatch, label=state))
    ax.set(xlim=(-.7, 4.35), ylim=(0, 100), yticks=[0, 25, 50, 75, 100])
    ax.set_ylabel("入选核比例（%）", fontproperties=cjk_font(), labelpad=5)
    ax.set_xticks(x, [f"Clone {clone}" for _, clone in GROUPS])
    for pos, label in [(.5, "FO-1"), (3.15, "FO-2")]:
        ax.text(pos, 1.055, label, transform=ax.get_xaxis_transform(), ha="center", va="bottom")
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="both", width=.5, length=2.5)
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.53, .055),
               ncols=3, frameon=False, handlelength=1.65, columnspacing=2.0, labelspacing=.45)
    svg = HERE / "main.svg"
    fig.savefig(svg, metadata={"Date": None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    fig.savefig(HERE / "main.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extract", action="store_true", help="refresh plot_input.tsv from the sealed table")
    if parser.parse_args().extract:
        extract()
    plot()
