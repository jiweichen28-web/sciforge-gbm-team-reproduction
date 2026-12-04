"""Derive review panels and paired regional summaries from the audit tables."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from scipy.spatial.distance import jensenshannon

GENES = ["HILPDA", "BNIP3L", "VEGFA", "AKAP12", "ANXA2", "AQP4", "SLC1A3", "ALDH1L1"]


def main(out, only_xenium):
    def read(name, **kwargs):
        return pd.read_csv(out / name, sep="\t", **kwargs)

    def save(frame, name):
        frame.to_csv(out / name, sep="\t", index=False, na_rep="NA")

    def export(fig, name):
        for ext in ("pdf", "png"):
            fig.savefig(out / f"{name}.{ext}", dpi=300)
        plt.close(fig)

    plt.rcParams.update({"pdf.fonttype": 42, "font.size": 9, "axes.spines.top": False,
                         "axes.spines.right": False})
    x = read("S11-patient-pairs.tsv", dtype={"panel": str})
    fig, axes = plt.subplots(1, 2, figsize=(7, 3.3), layout="constrained", sharey=True)
    for ax, (panel, group) in zip(axes, x.groupby("panel"), strict=True):
        for i, gene in enumerate(GENES):
            subset = group[group.gene.eq(gene)]
            ax.scatter(subset.difference, [i] * len(subset), s=13, color="#176B87", alpha=.7)
        ax.axvline(0, color="0.5", lw=.7)
        ax.set(title=f"{panel}-plex", yticks=range(len(GENES)), yticklabels=GENES,
                 xlabel="Paired rate difference per 10,000 transcripts")
    axes[0].invert_yaxis()
    export(fig, "S11-xenium")
    if only_xenium:
        return

    site = read("S04-site-distance.tsv")
    fig, (ax, composition_ax) = plt.subplots(1, 2, figsize=(8.5, 3.5), layout="constrained")
    for i, (patient, rows) in enumerate(site.groupby("patient")):
        ax.scatter([i] * len(rows), rows.js_distance_base2, s=16, alpha=.75, color="#176B87")
    ax.set(xticks=range(site.patient.nunique()), xticklabels=sorted(site.patient.unique()),
           ylabel="Jensen–Shannon distance (base 2)", xlabel="Patient", ylim=(0, 1))
    ax.tick_params(axis="x", labelrotation=45)
    composition = read("S04-site-composition.tsv")
    comparisons = []
    for patient, rows in composition.groupby("patient"):
        by_site = {key: group.set_index("state") for key, group in rows.groupby("site")}
        for site_key, matched in by_site.items():
            for control_key, control in by_site.items():
                if site_key == control_key:
                    continue
                states = matched.index.intersection(control.index)
                rna = matched.loc[states, "rna_n"]
                same = matched.loc[states, "visium_sum"]
                other = control.loc[states, "visium_sum"]
                if min(rna.sum(), same.sum(), other.sum()) > 0:
                    same_d = jensenshannon(rna, same, base=2)
                    other_d = jensenshannon(rna, other, base=2)
                    comparisons.append((patient, site_key, control_key, len(states), same_d, other_d,
                                        other_d - same_d))
    save(pd.DataFrame(comparisons, columns=["patient", "rna_site", "other_visium_site", "common_states",
                                           "same_site_js", "other_site_js", "other_minus_same"]),
         "S04-within-patient.tsv")
    composition_ax.scatter(composition.rna_fraction, composition.visium_fraction, s=7,
                           alpha=.32, color="#176B87")
    limits = (0, max(composition.rna_fraction.max(), composition.visium_fraction.max()) * 1.04)
    composition_ax.plot(limits, limits, color="0.5", lw=.7)
    composition_ax.set(xlabel="snRNA fraction", ylabel="Visium abundance fraction",
                       xlim=limits, ylim=limits, aspect="equal")
    export(fig, "S04-rna-visium")

    spots = read("S08-L01-spots.tsv.gz", usecols=["patient", "section", "spot_id", "umi", "six_state_status",
                                                 "overlap_cellular", "overlap_necrosis",
                                                 "overlap_pseudopalisade", "overlap_perinecrotic",
                                                 "overlap_leading_grey", "overlap_infiltrating_grey",
                                                 "overlap_leading_white", "overlap_infiltrating_white", *GENES])
    assert not spots.duplicated(["section", "spot_id"]).any()
    covered = spots.filter(like="overlap_").ge(.90)
    summaries = []
    for region in ("cellular", "necrosis", "pseudopalisade", "perinecrotic"):
        take = spots.loc[covered["overlap_" + region] & covered.sum(axis=1).eq(1)]
        for (patient, section), subset in take.groupby(["patient", "section"]):
            for gene in GENES:
                valid = subset[subset.umi.gt(0) & subset[gene].notna()]
                summaries.append(dict(patient=patient, section=section, region=region, gene=gene,
                                      spots=len(subset), valid=len(valid), positive=int(valid[gene].gt(0).sum()),
                                      count=valid[gene].sum(min_count=1), umi=valid.umi.sum(),
                                      median_umi=subset.umi.median(), missing_marker=int(subset[gene].isna().sum()),
                                      zero_umi=int(subset.umi.eq(0).sum()),
                                      zero_six=int(subset.six_state_status.eq("zero").sum()),
                                      missing_six=int(subset.six_state_status.eq("missing").sum())))
    s08 = pd.DataFrame(summaries)
    save(s08, "S08-section-marker.tsv")
    regional = s08.groupby(["patient", "region", "gene"])[["valid", "count", "umi"]].sum(min_count=1).reset_index()
    regional["rate"] = (10000 * regional["count"] / regional.umi).where(regional.valid.ge(20))
    rates = regional.pivot(index=["gene", "patient"], columns="region", values="rate")
    rates["contrast_region"] = rates.index.get_level_values("gene").map(
        {gene: "pseudopalisade" if gene in GENES[:5] else "perinecrotic" for gene in GENES})
    rates["delta"] = rates.pseudopalisade.where(rates.contrast_region.eq("pseudopalisade"),
                                               rates.perinecrotic) - rates.cellular
    save(rates.reset_index(), "S08-patient-marker.tsv")
    fig, ax = plt.subplots(figsize=(5, 3.5), layout="constrained")
    for i, gene in enumerate(GENES):
        values = rates.loc[gene, "delta"].dropna()
        ax.scatter(values, [i] * len(values), color="#176B87", s=16, alpha=.75)
    ax.set(yticks=range(len(GENES)), yticklabels=GENES, xlabel="Paired rate difference per 10,000 UMI")
    ax.axvline(0, color="0.5", lw=.7)
    ax.invert_yaxis()
    export(fig, "S08-markers")

    my = read("L01-patient-regions.tsv").query("cutoff == 0.90 and rule == 'exclusive'")
    means = my.pivot(index=["state", "patient"], columns="region", values="mean_fraction")
    deltas = means[["pseudopalisade", "necrosis", "perinecrotic"]].subtract(means.cellular, axis=0)
    save(deltas.reset_index(), "L01-paired-regions.tsv")
    fig, axes = plt.subplots(1, 3, figsize=(9, 4), layout="constrained", sharex=True, sharey=True)
    labels = sorted(my.state.unique())
    for ax, region in zip(axes, deltas, strict=True):
        for i, state in enumerate(labels):
            values = 100 * deltas.loc[state, region].dropna()
            ax.scatter(values, [i] * len(values), s=12, color="#176B87", alpha=.75)
        ax.axvline(0, color="0.5", lw=.7)
        ax.set(title=region.capitalize(), yticks=range(len(labels)), yticklabels=labels)
    axes[0].invert_yaxis()
    fig.supxlabel("Paired change from cellular tumor (percentage points)")
    export(fig, "L01-myeloid")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--only-xenium", action="store_true")
    args = parser.parse_args()
    main(args.out, args.only_xenium)
