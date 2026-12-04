"""Recompute the AT10 nucleus, chr17 and paired metacell results."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

OUT = Path("roles/C/tables")
FIG = Path("roles/C/figures")
CACHE = Path("data/cache")
CONFIG = yaml.safe_load(Path("config/analysis.yaml").read_text())
DICTIONARY = Path("roles/C/inputs/A-state-dictionary-v1.tsv")


def read(path, **kwargs):
    return pd.read_csv(path, sep="\t", **kwargs)


def save(frame, name):
    frame.to_csv(OUT / f"{name}.tsv", sep="\t", index=False, float_format="%.10g")


def clone_analysis(dictionary):
    cfg = CONFIG["clone"]
    patient = cfg["patient"]
    clone = read(CACHE / "prepared/clone_obs.tsv.gz", dtype={"predicted": str, "joint_clone": str})
    rna = read(CACHE / "prepared/rna_obs.tsv.gz")
    audit = []
    for name, frame in [("clone", clone), ("rna_full", rna)]:
        library, barcode = frame.cell_id.str.split("#", n=1, expand=True).T.to_numpy()
        fields = dict(source=name, rows=len(frame), missing_key=frame.cell_id.isna().sum(),
                      duplicate_key_rows=frame.cell_id.duplicated(keep=False).sum(),
                      library_key_disagreement=(library != frame["sample"]).sum())
        if name == "rna_full":
            fields["barcode_key_disagreement"] = (barcode != frame.barcode).sum()
        audit.append(fields)
    save(pd.DataFrame(audit), "clone_key_audit")
    assert all(row["missing_key"] == row["duplicate_key_rows"] == row["library_key_disagreement"] == 0
               for row in audit)
    assert audit[1]["barcode_key_disagreement"] == 0
    clone["donor_id"] = clone.site_id.str.split("-").str[0]
    assert clone.donor_id.eq(patient).all()
    joined = clone.merge(rna, on="cell_id", how="outer", validate="one_to_one",
                         suffixes=("_clone", "_rna"), indicator=True)
    joined = joined.loc[joined.donor_id_clone.eq(patient) | joined.donor_id_rna.eq(patient)].copy()
    both = joined._merge.eq("both")
    for key in ["donor_id", "site_id", "sample"]:
        joined[f"{key}_mismatch"] = both & joined[f"{key}_clone"].ne(joined[f"{key}_rna"])
        joined[key] = joined[f"{key}_clone"].combine_first(joined[f"{key}_rna"])
    mismatch = [f"{key}_mismatch" for key in ["donor_id", "site_id", "sample"]]
    audit_keys = ["donor_id", "site_id", "sample", "_merge", *mismatch]
    save(joined.groupby(audit_keys, observed=True, dropna=False).size().rename("n").reset_index(),
         "clone_join_audit")
    assert not joined[mismatch].any().any()
    authoritative = dictionary[["cell_status", "fine", "coarse"]].drop_duplicates()
    joined = joined.merge(authoritative, left_on=["cell_status", "annotation_granular", "annotation_coarse"],
                          right_on=["cell_status", "fine", "coarse"], how="left", validate="many_to_one")
    joined["dictionary_match"] = joined.fine.notna()
    is_both = joined._merge.eq("both")
    malignant = joined.cell_status.eq("Malignant")
    assert joined.loc[is_both & malignant, "dictionary_match"].all()
    save(joined.loc[joined._merge.ne("both"), ["cell_id", "donor_id", "site_id", "sample", "_merge"]],
         "clone_unpaired_keys")
    assert clone.predicted_probability.between(0, 1).all()
    save(joined.groupby(["predicted", "_merge", "cell_status", "dictionary_match"], dropna=False,
                        observed=True).size().rename("n").reset_index(), "clone_eligibility")
    eligible = joined.loc[is_both & malignant].copy()
    states = sorted(eligible.coarse.unique())
    sites = sorted(clone.site_id.unique())
    primary = cfg["primary_probability_strictly_above"]
    thresholds = sorted({primary, *cfg["probability_sensitivity"]})
    counts = []
    for threshold in thresholds:
        for site in ["all", *sites]:
            population = eligible if site == "all" else eligible.loc[eligible.site_id.eq(site)]
            high = population.loc[population.predicted_probability.gt(threshold)]
            for selection, subset in [("all_high", high),
                                      ("joint_seed", high.loc[high.predicted.eq(high.joint_clone)]),
                                      ("high_nonseed", high.loc[high.predicted.ne(high.joint_clone)])]:
                for label in sorted(clone.predicted.unique()):
                    group = subset.loc[subset.predicted.eq(label)]
                    by_state = group.coarse.value_counts()
                    fine_counts = group.fine.value_counts()
                    for level, universe, census in [
                        ("coarse", states, by_state), ("fine", sorted(eligible.fine.unique()), fine_counts)
                    ]:
                        for state in universe:
                            n = int(census.get(state, 0))
                            fraction = n / len(group) if len(group) else np.nan
                            counts.append((threshold, site, selection, label, level, state, n, len(group),
                                           len(subset), fraction, n >= cfg["support_minimum_nuclei"]
                                           and fraction >= cfg["support_minimum_fraction"]))
    summary = pd.DataFrame(counts, columns=["probability_gt", "site", "selection", "clone", "level",
                                            "state", "n", "clone_n", "selection_n", "fraction", "supported"])
    save(summary, "clone_composition")
    plot = summary.query("probability_gt == @primary and site == 'all' and selection == 'all_high' and level == 'coarse'")
    wide = plot.pivot(index="clone", columns="state", values="fraction")
    ax = wide.plot.bar(stacked=True, figsize=(10, 4), width=.8, colormap="tab20")
    ax.set_ylabel("Fraction of matched malignant nuclei")
    ax.set_xlabel("Predicted clone")
    ax.legend(bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=7)
    ax.figure.savefig(FIG / "clone_composition.png", dpi=160, bbox_inches="tight")
    plt.close(ax.figure)


def baf_analysis():
    source = pd.read_csv(CACHE / "Fig4d_BAF_L0_L1.csv").query("chr == 'chr17'")
    keys = ["chr", "pos", "regionID"]
    assert source.BAF.between(0, 1).all()
    assert not source.duplicated(["group", *keys]).any()
    pair = source.query("group == 'L0'").merge(source.query("group == 'L1'"), on=keys,
              how="outer", validate="one_to_one", suffixes=("_L0", "_L1"), indicator=True)
    pair["same_phase"] = pair.phasingAssign_L0.eq(pair.phasingAssign_L1)
    pair["raw_L1_minus_L0"] = pair.BAF_L1 - pair.BAF_L0
    for group in ["L0", "L1"]:
        pair[f"folded_{group}"] = np.minimum(pair[f"BAF_{group}"], 1 - pair[f"BAF_{group}"])
    pair["folded_L1_minus_L0"] = pair.folded_L1 - pair.folded_L0
    bands = pd.read_csv(CACHE / "hg38_cytoBand.txt.gz", sep="\t", header=None,
                        names=["chr", "start", "end", "band", "stain"]).query("chr == 'chr17'")
    pair["arm"] = pd.NA
    for band in bands.itertuples():
        pair.loc[pair.pos.gt(band.start) & pair.pos.le(band.end), "arm"] = band.band[0]
    assert pair.arm.notna().all()
    save(pair.sort_values(keys), "baf_loci")
    census = []
    for arm in ["all", "p", "q"]:
        subset = pair if arm == "all" else pair.loc[pair.arm.eq(arm)]
        for cohort, metric in [("shared", "folded"), ("shared_same_phase", "raw")]:
            common = subset.loc[subset._merge.eq("both")]
            if cohort == "shared_same_phase":
                common = common.loc[common.same_phase]
            delta = common[f"{metric}_L1_minus_L0"]
            census.append((arm, cohort, metric, len(delta), subset.BAF_L0.count(), subset.BAF_L1.count(),
                           common.same_phase.sum(), delta.mean(), delta.median(),
                           (delta > 0).sum(), (delta < 0).sum(), (delta == 0).sum()))
    save(pd.DataFrame(census, columns=["arm", "cohort", "metric", "paired_loci", "L0_loci", "L1_loci",
                                       "same_phase_n", "mean_delta", "median_delta", "positive", "negative",
                                       "ties"]), "baf_summary")
    fig, ax = plt.subplots(figsize=(8, 3))
    common = pair.loc[pair._merge.eq("both")]
    ax.scatter(common.pos / 1e6, common.folded_L1_minus_L0, s=4, alpha=.35)
    ax.axhline(0, color="black", linewidth=.7)
    ax.set(xlabel="chr17 position (Mb)", ylabel="Folded BAF L1 − L0")
    fig.savefig(FIG / "chr17_baf.png", dpi=160, bbox_inches="tight")
    plt.close(fig)


def marker_analysis(dictionary):
    genes = CONFIG["spatial"]["marker_genes"]
    rna = read(CACHE / "prepared/metacell_rna_markers.tsv.gz")
    atac = read(CACHE / "prepared/metacell_atac_markers.tsv.gz")
    for frame in [rna, atac]:
        assert frame.metacell.notna().all() and frame.metacell.is_unique
        assert frame[genes].notna().all().all()
    merged = rna.merge(atac, on="metacell", how="outer", validate="one_to_one",
                       suffixes=("_rna", "_atac"), indicator=True)
    merged[["cluster", "state", "library", "patient"]] = merged.metacell.str.split("|", expand=True, regex=False)
    save(merged.groupby(["patient", "library", "state", "_merge"], observed=True).size()
         .rename("n").reset_index(), "metacell_join_audit")
    m = merged.loc[merged._merge.eq("both")].copy()
    malignant = dictionary.loc[dictionary.cell_status.eq("Malignant"), "coarse"].unique()
    m = m.loc[m.state.isin(malignant)]
    rows = []
    for patient, group in [("pooled", m), *list(m.groupby("patient"))]:
        for gene in genes:
            rna_col, atac_col = f"{gene}_rna", f"{gene}_atac"
            target = "Hypoxic" if gene in {"HILPDA", "BNIP3L", "VEGFA", "AKAP12"} else "Gliosis-like"
            for reference in ["other_malignant", "AC-progenitor-like" if target == "Gliosis-like" else "Gliosis-like"]:
                pos = group.loc[group.state.eq(target)]
                neg = group.loc[group.state.ne(target) if reference == "other_malignant" else group.state.eq(reference)]
                stats = [pos[c].mean() - neg[c].mean() for c in [rna_col, atac_col]]
                concordant = np.sign(stats[0]) == np.sign(stats[1]) if np.isfinite(stats).all() else pd.NA
                rho = group[[rna_col, atac_col]].rank().corr().iloc[0, 1]
                rows.append((patient, gene, target, reference, len(pos), len(neg), *stats, concordant, rho))
    effects = pd.DataFrame(rows, columns=["patient", "gene", "target", "reference", "target_n", "reference_n",
                                         "rna_delta", "atac_delta", "sign_match", "spearman_all_malignant"])
    save(effects, "marker_effects")
    pooled = effects.query("patient == 'pooled' and reference == 'other_malignant'").set_index("gene").loc[genes]
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.7), sharey=True)
    for ax, col, label in zip(axes, ["rna_delta", "atac_delta"], ["RNA expression", "ATAC gene score"]):
        ax.barh(pooled.index, pooled[col], color=np.where(pooled[col] >= 0, "#217b83", "#b65e44"))
        ax.axvline(0, color="black", linewidth=.7)
        ax.set_xlabel(label + " difference")
    axes[0].invert_yaxis()
    fig.tight_layout()
    fig.savefig(FIG / "marker_directions.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    dictionary = read(DICTIONARY)
    assert set(dictionary.version) == {"v1"}
    clone_analysis(dictionary)
    baf_analysis()
    marker_analysis(dictionary)
