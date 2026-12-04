"""Render c5b8a14 from accepted S11 tables and verify the missing-target rows."""
import argparse
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager, ft2font
from matplotlib.text import Text
import pandas as pd

GENES = ("HILPDA", "BNIP3L", "VEGFA", "AKAP12", "ANXA2", "AQP4", "SLC1A3", "ALDH1L1")
PATIENTS = {"315": 8, "460": 1}


def main(inputs, out, font):
    assert ft2font.FT2Font(font).postscript_name == "ArialMT"
    out.mkdir(parents=True, exist_ok=True)

    def read(name):
        return pd.read_csv(inputs / f"S11-{name}.tsv", sep="\t", dtype={"panel": str})

    pairs = read("patient-pairs")
    registration = read("registration")
    excluded = read("exclusions")
    loo = read("leave-one-out")
    assert not pairs.duplicated(["panel", "gene", "patient"]).any()
    assert pairs.groupby("panel").patient.nunique().to_dict() == PATIENTS
    assert pairs.loc[pairs.panel.eq("460"), "patient"].unique().tolist() == ["AT6"]
    removed = loo.loc[loo.panel.eq("460") & loo.excluded.eq("AT6")]
    assert len(removed) == 4 and removed.patients.eq(0).all() and removed.mean_difference.isna().all()

    plt.rcParams.update({"pdf.fonttype": 42, "font.size": 9, "axes.spines.top": False,
                         "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(7, 3.55), sharex=True, sharey=True, layout="constrained")
    audit = []
    for ax, (panel, n) in zip(axes, PATIENTS.items(), strict=True):
        source = pairs.loc[pairs.panel.eq(panel)]
        samples = registration.loc[registration.panel.eq(panel), "specimen"]
        for i, gene in enumerate(GENES):
            group = source.loc[source.gene.eq(gene)]
            if group.empty:
                missing = excluded.loc[excluded.panel.eq(panel) & excluded.gene.eq(gene)]
                assert missing.reason.eq("gene_absent_in_panel").all()
                assert set(missing.specimen) == set(samples)
                ax.text(.97, i, "Not on panel", transform=ax.get_yaxis_transform(),
                        ha="right", va="center")
            else:
                assert len(group) == n
                ax.scatter(group.difference, [i] * len(group), s=17, color="#176B87", alpha=.8)
            audit.append((panel, gene, len(group), "target_absent" if group.empty else "plotted"))
        ax.axvline(0, color=".45", lw=.7)
        ax.set(title=f"{panel}-plex ({n} {'patient' if n == 1 else 'patients'})",
               yticks=range(len(GENES)), yticklabels=GENES)
    axes[0].set_ylim(len(GENES)-.5, -.5)
    axes[0].set_xlim(-330, 700)
    fig.supxlabel("Paired rate difference per 10,000 transcripts")
    prop = font_manager.FontProperties(fname=font, size=9)
    for label in fig.findobj(Text):
        label.set_fontproperties(prop)
        label.set_color("#000000")
    timestamp = datetime(2026, 12, 4, tzinfo=timezone.utc)
    fig.savefig(out / "S11-xenium.pdf", metadata={"CreationDate": timestamp, "ModDate": timestamp})
    fig.savefig(out / "S11-xenium.png", dpi=300)
    plt.close(fig)
    pd.DataFrame(audit, columns=["panel", "gene", "patients", "status"]).to_csv(
        out / "plotted-rows.tsv", sep="\t", index=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--font", type=Path, default=Path("/System/Library/Fonts/Supplemental/Arial.ttf"))
    main(**vars(p.parse_args()))
