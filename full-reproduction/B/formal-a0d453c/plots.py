"""Journal-width deterministic PDF and PNG exports."""
from datetime import datetime, timezone

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager, ft2font
from matplotlib.text import Text

WIDTH = 183 / 25.4
plt.rcParams.update({"pdf.fonttype": 42, "font.size": 8.5,
                     "axes.spines.top": False, "axes.spines.right": False})


def save(fig, out, name, font):
    assert ft2font.FT2Font(font).postscript_name == "ArialMT"
    props = font_manager.FontProperties(fname=font, size=8.5)
    for text in fig.findobj(Text):
        text.set_fontproperties(props)
        text.set_color("#000000")
    for axis in fig.axes:
        for artist in axis.collections:
            artist.set_rasterized(False)
    timestamp = datetime(2026, 12, 4, tzinfo=timezone.utc)
    fig.savefig(out / (name + ".pdf"), metadata={"CreationDate": timestamp, "ModDate": timestamp})
    fig.savefig(out / (name + ".png"), dpi=300)
    plt.close(fig)


def posterior_maps(sections, out, font):
    for state in ("Hypoxic 1", "Hypoxic 2"):
        vmax = max(frame[state].max() for _, layers in sections.values() for frame in layers.values()
                   if state in frame and frame[state].notna().any())
        fig, axes = plt.subplots(4, 3, figsize=(WIDTH, 7), layout="constrained")
        for i, (section, (pub, layers)) in enumerate(sections.items()):
            for j, (key, title) in enumerate(zip(layers, ("Published", "S05, 35 epochs", "S06, 6,000 epochs"))):
                ax = axes[i, j]
                values = layers[key].reindex(columns=[state])[state]
                ax.scatter(pub.x_px, pub.y_px, s=1, color="#dddddd", linewidths=0)
                artist = ax.scatter(pub.x_px, pub.y_px, c=values, vmin=0, vmax=vmax,
                                    cmap="viridis", s=1.2, linewidths=0)
                ax.set(xticks=[], yticks=[], aspect="equal")
                ax.invert_yaxis()
                for spine in ax.spines.values():
                    spine.set_visible(False)
                if i == 0:
                    ax.set_title(title)
                if j == 0:
                    ax.set_ylabel(section.removeprefix("AT14-BRA-4-"), rotation=0, labelpad=20)
        fig.colorbar(artist, ax=axes[:, -1], label="Raw abundance", shrink=.75)
        fig.suptitle(state)
        save(fig, out, "spatial-" + state.lower().replace(" ", "-"), font)


def rank_plot(table, out, font):
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.3), layout="constrained")
    for label, rows in table.groupby("patient"):
        first, = axes[0].plot(rows["rank"], rows.stability, marker=".", lw=.9, label=label)
        axes[1].plot(rows["rank"], rows.median_error, marker=".", lw=.9, color=first.get_color())
    for ax, ylabel in zip(axes, ("Mean restart max correlation", "Median Frobenius error")):
        ax.set_xlabel("Candidate rank")
        ax.set_ylabel(ylabel)
        ax.axvline(16, lw=.6, color=".5")
    axes[0].legend(ncol=2, frameon=False, fontsize=8.5)
    save(fig, out, "rank-diagnostics", font)


def loading_plot(left, right, patient, out, font):
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 8.5), sharey=True, layout="constrained")
    for ax, frame, title in zip(axes, (left, right), ("Selected rank-16 fit", "Published Fig. 2b")):
        img = ax.pcolormesh(range(16), range(len(frame)), frame.to_numpy(), vmin=0, vmax=1, cmap="viridis", shading="nearest")
        ax.set(title=title, xticks=range(16), xticklabels=range(16))
        ax.set_xlabel("Factor")
    axes[0].set_yticks(range(len(right)), right.index)
    axes[0].invert_yaxis()
    fig.colorbar(img, ax=axes, label="State fraction")
    fig.suptitle(patient)
    save(fig, out, patient + "-rank16", font)
