from pathlib import Path
import os

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
import pandas as pd

OUT = Path("full-reproduction/publication-v1/figures")
A = Path("full-reproduction/A")
FONT = Path(os.environ.get("ARIAL_FONT", "/System/Library/Fonts/Supplemental/Arial.ttf"))
font_manager.fontManager.addfont(FONT)
mpl.rcParams.update({"font.family": "Arial", "font.size": 9, "svg.fonttype": "none",
                     "pdf.fonttype": 42, "text.color": "#000000", "axes.labelcolor": "#000000",
                     "xtick.color": "#000000", "ytick.color": "#000000",
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})
COLORS = ["#69a9ba", "#e3a767", "#ad93c5", "#84b88a"]


def read(path):
    return pd.read_csv(path, sep="\t")


def figure(height, cols=1):
    return plt.subplots(1, cols, figsize=(183 / 25.4, height), layout="constrained")


def save(fig, stem, data):
    data.to_csv(OUT / f"{stem}.tsv", sep="\t", index=False, na_rep="NA")
    for suffix in ("pdf", "svg", "png"):
        fig.savefig(OUT / f"{stem}.{suffix}", dpi=320, facecolor="white")
    svg = OUT / f"{stem}.svg"
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    plt.close(fig)
