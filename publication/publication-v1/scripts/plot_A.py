"""Render the five lead-author figures from reviewed evidence, from the repo root."""
from plot_common import *

source = read(A / "figures-v2/rna-atac/input.tsv")
selected = source[((source.state == "Hypoxic") & (source.gene == "HILPDA")) |
                  ((source.state == "Gliosis-like") & (source.gene == "AQP4"))].copy()
fig, axes = plt.subplots(2, 2, figsize=(183/25.4, 4.5), layout="constrained", sharex=True)
for row, (gene, rows) in zip(axes, selected.groupby("gene", sort=False)):
    for ax, name, label, symbol, color in zip(row, ("rna_delta", "atac_delta"),
            ("RNA expression", "ATAC gene score"), ("o", "s"), COLORS):
        ax.scatter(rows.patient, rows[name], s=24, marker=symbol, color=color, edgecolor="black", linewidth=.3)
        ax.axhline(0, color="0.6", lw=.7)
        ax.set(title=f"{gene} | {rows.state.iloc[0]}", ylabel=f"{label} difference")
for ax in axes[-1]:
    ax.tick_params(axis="x", rotation=65)
save(fig, "04-rna-atac", selected)

data = read(A / "endpoint-extension/fig5d_composition_comparison.tsv")
baseline = data[~data.sample_name.str.contains(": Day ", regex=False)]
data = data[data.sample_name.str.contains(": Day ", regex=False)]
assert len(data) == 45 and len(baseline) == 18
baseline[["sample_name", "state", "author_fraction"]].to_csv(OUT.parent / "fig5d-day0.tsv", sep="\t", index=False)
fig, ax = figure(3.1)
ax.plot([0, 55], [0, 55], color="0.6", lw=.8)
for (group, rows), color, symbol in zip(data.groupby("sample_name"), COLORS * 2, "os^Dv"):
    ax.scatter(100 * rows.author_fraction, 100 * rows.raw_flagged_state_fraction,
               label=group, edgecolors=color, marker=symbol, s=32, facecolors="none")
ax.set(xlabel="Published state fraction (%)", ylabel="Recomputed state fraction (%)")
ax.legend(loc="center left", bbox_to_anchor=(1, .5))
save(fig, "09-organoid-proportions", data)

strong = "Strongly reproduced"
sensitive = "Sensitive to weighting or cohort"
inferred = "Model-based inference"
items = [
    ("Regional composition", "Nucleus labels", "A · 12 patients", strong),
    ("Within-clone coexistence", "Inferred clone labels", "C · AT10", strong),
    ("Hypoxic marker direction", "Xenium counts", "B · eight patients", strong),
    ("Organoid radial pattern", "Direct transcript counts", "C · 16 E25 sections", strong),
    ("Necrotic core sign reversal", "Visium abundance", "B · pooled / equal weights", sensitive),
    ("Survival difference", "Clinical endpoints", "A · TCGA / Wang CPTAC", sensitive),
    ("Trajectory direction", "Published latent time", "C · 90 matched strata", inferred),
    ("Intercellular signalling", "Donor tensor and UMI", "C · seven donors", inferred),
]
data = pd.DataFrame(items, columns=["claim", "measurement", "source_scope", "judgment"])
fig, ax = figure(3.1)
ax.axis("off")
table = ax.table(cellText=items, colLabels=["Claim", "Measurement", "Source and scope", "Judgment"],
                 colWidths=[.245, .20, .245, .31], cellLoc="left", loc="center")
table.auto_set_font_size(False)
table.set_fontsize(9)
table.scale(1, 1.7)
fills = {strong: "#e6f2f5", sensitive: "#f9ead8", inferred: "#eee7f5"}
for (i, j), cell in table.get_celld().items():
    cell.PAD = .05
    cell.set_edgecolor("white")
    cell.set_facecolor("#ebf2f5" if i == 0 else (fills[items[i-1][3]] if j == 3 else "#f7f9fa"))
save(fig, "10-evidence", data)

pairs = read("roles/A/results/site_pairs.tsv")
sites = read("roles/A/results/denominators.tsv")
sites = sites[sites.site != "__patient__"].copy()
patients = sorted(sites.patient.unique(), key=lambda value: int(value[2:]))
tv = pairs.groupby(["patient", "level"], as_index=False).tv_pp.median()
switch = []
for (patient, level), group in pairs.groupby(["patient", "level"]):
    for threshold in (0, 100):
        eligible = group[group[["malignant_a","malignant_b"]].min(axis=1).ge(threshold)]
        switch.append((patient, level, threshold, len(eligible), int(eligible.switch.sum()),
                       bool(eligible.switch.any())))
switch = pd.DataFrame(switch, columns=["patient","level","minimum_nuclei","eligible_pairs","switched_pairs","any_switch"])
at13 = switch.query("patient == 'AT13' and level == 'coarse'").sort_values("minimum_nuclei")
assert at13.any_switch.tolist() == [True, False]
fig, axes = plt.subplots(3, 1, figsize=(183/25.4, 6.05), layout="constrained", sharex=True,
                         gridspec_kw={"height_ratios": [1.2, 1.3, 1.15]})
for i, (level, group) in enumerate(tv.groupby("level")):
    axes[0].scatter(np.arange(len(patients))+(i-.5)*.14, group.set_index("patient").loc[patients,"tv_pp"],
                    label=level.capitalize(), marker="os"[i], color=COLORS[i])
for i, patient in enumerate(patients):
    group = sites[sites.patient.eq(patient)]
    axes[1].scatter(i+np.linspace(-.12,.12,len(group)), group.n_malignant, s=18, color=COLORS[2], alpha=.8)
    exception = group[(group.patient == "AT13") & (group.n_malignant == 16)]
    if not exception.empty:
        axes[1].annotate("AT13 · 16 nuclei", (i,16), xytext=(i-.18,28), ha="right",
                         arrowprops={"arrowstyle":"-","color":"black"})
axes[0].set_ylabel("Median site-pair TV (pp)")
axes[0].legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2)
axes[1].set(yscale="log", ylabel="Malignant nuclei per site")
axes[1].set_yticks([10,100,1000,10000], ["10","100","1,000","10,000"])
axes[1].axhline(100, color="0.45", linestyle="--", linewidth=.8)
for i, (level, threshold) in enumerate([("coarse",0),("coarse",100),("fine",0),("fine",100)]):
    rows = switch[(switch.level == level) & (switch.minimum_nuclei == threshold)].set_index("patient").loc[patients]
    for value, symbol in [(True,"o"),(False,"x")]:
        indices = np.flatnonzero(rows.any_switch.eq(value))
        axes[2].scatter(indices, [i]*len(indices), marker=symbol, s=28, color=COLORS[i%2] if value else "0.4",
                        label=("Switch" if value else "No switch") if i == 0 else None)
axes[2].set_yticks(range(4), ["Coarse | all", "Coarse | ≥100", "Fine | all", "Fine | ≥100"])
axes[2].set_ylim(3.55,-.55)
axes[2].set_xticks(range(len(patients)), patients)
axes[2].legend(loc="upper right", bbox_to_anchor=(1,1.23), ncol=2)
save(fig, "S01-composition", pd.concat([tv.assign(panel="patient median"), sites.assign(panel="site depth"),
                                        switch.assign(panel="switch")], ignore_index=True))

if os.environ.get("KEEP_S07") == "1":
    raise SystemExit(0)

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
