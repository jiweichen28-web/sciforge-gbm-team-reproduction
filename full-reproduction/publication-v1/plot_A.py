"""Render the five lead-author figures from reviewed evidence, from the repo root."""
from plot_common import *

source = read(A / "figures-v2/rna-atac/input.tsv")
selected = source[((source.state == "Hypoxic") & (source.gene == "HILPDA")) |
                  ((source.state == "Gliosis-like") & (source.gene == "AQP4"))].copy()
fig, axes = figure(3.05, 2)
for ax, (gene, rows) in zip(axes, selected.groupby("gene", sort=False)):
    for label, name, symbol, color in zip(("RNA", "ATAC"), ("rna_delta", "atac_delta"), ("o", "s"), COLORS):
        ax.scatter(rows.patient, rows[name], label=label, s=22, marker=symbol, color=color, edgecolor="black", linewidth=.3)
    ax.axhline(0, color="0.6", lw=.7)
    ax.tick_params(axis="x", rotation=65)
    ax.set(title=f"{gene} | {rows.state.iloc[0]}", ylabel="Contrast in native assay units")
axes[0].legend()
save(fig, "04-rna-atac", selected)

data = read(A / "endpoint-extension/fig5d_composition_comparison.tsv")
fig, ax = figure(3.1)
ax.plot([0, 55], [0, 55], color="0.6", lw=.8)
for (group, rows), color, symbol in zip(data.groupby("sample_name"), COLORS * 3, "os^Dv<>pP"):
    ax.scatter(100 * rows.author_fraction, 100 * rows.raw_flagged_state_fraction,
               label=group, color=color, marker=symbol, s=28, facecolors="none")
assert data.sample_name.nunique() <= 9
ax.set(xlabel="Published state fraction (%)", ylabel="Recomputed state fraction (%)")
ax.legend(loc="center left", bbox_to_anchor=(1, .5))
save(fig, "09-organoid-proportions", data)

items = [
    ("Regional composition", "Public nucleus labels", "12 patients", "Recounted"),
    ("Clonal coexistence", "Public clone assignments", "AT10", "Recounted"),
    ("Pathology association", "Published Visium abundance", "Four perinecrotic comparisons", "Model output"),
    ("Hypoxic marker direction", "Xenium transcript counts", "Eight patients", "Direct counts"),
    ("Organoid radial pattern", "Organoid transcript counts", "16 E25 sections", "Direct counts"),
    ("Trajectory direction", "Published latent time", "90 matched strata", "Model output"),
]
data = pd.DataFrame(items, columns=["claim", "modality", "scope", "evidence"])
fig, ax = figure(2.7)
ax.axis("off")
table = ax.table(cellText=items, colLabels=["Claim", "Measurement", "Scope", "Evidence"],
                 colWidths=[.25, .30, .27, .18], cellLoc="left", loc="center")
table.auto_set_font_size(False)
table.set_fontsize(9)
table.scale(1, 1.65)
for (i, j), cell in table.get_celld().items():
    cell.set_edgecolor("white")
    cell.set_facecolor("#ebf2f5" if i == 0 else ("#f4f8fa" if i % 2 else "white"))
save(fig, "10-evidence", data)

pairs = read("roles/A/results/site_pairs.tsv")
sites = read("roles/A/results/denominators.tsv")
sites = sites[sites.site != "__patient__"]
fig, axes = figure(3.2, 2)
for i, (level, group) in enumerate(pairs.groupby("level")):
    tv = group.groupby("patient").tv_pp.median()
    axes[0].scatter(tv.index, tv.values, label=level.capitalize(), marker="os"[i], color=COLORS[i])
for patient, group in sites.groupby("patient"):
    axes[1].scatter([patient] * len(group), group.n_malignant, s=16, alpha=.65, color=COLORS[2])
for ax in axes:
    ax.tick_params(axis="x", rotation=65)
axes[0].set_ylabel("Median site-pair total variation (pp)")
axes[0].legend()
axes[1].set(yscale="log", ylabel="Malignant nuclei per site")
save(fig, "S01-composition", pd.concat([pairs.assign(panel="site pair"), sites.assign(panel="site depth")], ignore_index=True))

cases = read(A / "figures-v2/survival/cases.tsv")
summary = read(A / "figures-v2/survival/summary.tsv")
fig, axes = figure(2.9, 2)
rows = []
for ax, (cohort, group) in zip(axes, cases.groupby("cohort", sort=False)):
    stats = summary.set_index("cohort").loc[cohort]
    for i, (arm, label) in enumerate([("module_7", "NPC–OPC-like 1"), ("module_2", "Gliosis–hypoxia")]):
        subset = group[group.os_eligible & (group.group == arm)]
        assert len(subset) == stats[arm]
        steps = [(cohort, arm, 0, len(subset), 0, 0, 1., stats.p)]
        survival = 1.
        for time, tied in subset.groupby("days"):
            at_risk = (subset.days >= time).sum()
            deaths = tied.event.sum()
            survival *= 1 - deaths / at_risk
            steps.append((cohort, arm, time, at_risk, deaths, len(tied) - deaths, survival, stats.p))
        rows.extend(steps)
        ax.step([r[2] for r in steps], [r[6] for r in steps], where="post", label=label,
                color=COLORS[i], ls=["-", "--"][i])
    ax.set(xlabel="Follow-up (days)", ylabel="Overall survival", ylim=(0, 1.03), title=f"{cohort}  P={stats.p:.3f}")
axes[0].legend(fontsize=8)
save(fig, "S07-survival", pd.DataFrame(rows, columns=["cohort", "arm", "days", "at_risk", "deaths", "censored", "survival", "logrank_p"]))
