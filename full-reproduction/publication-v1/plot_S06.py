"""Plot the independent B/C pseudopalisade reconciliation."""
from plot_common import *

source = Path("full-reproduction/incoming/C-publication-00e5afc/full-reproduction/C/publication-4468d2a/S06-independent")
data = read(source / "patient-equal.tsv")
assert len(data) == 12
data = data.assign(observed_target_spots=data.spot_n_pseudopalisade,
                   observed_reference_spots=data.spot_n_cellular)
section = read(source / "section-contrasts.tsv")
b_s33 = section[section.section.str.endswith("-S33") & section.model.eq("B_strict") &
                section.patient.eq("AT15")].iloc[0]
unfiltered = data.scope.eq("same_section") & data.model.eq("B_strict") & ~data.exclude_AT15
data.loc[unfiltered, ["observed_target_spots", "observed_reference_spots"]] = [
    b_s33.spot_n_pseudopalisade, b_s33.spot_n_cellular]
assert list(data.loc[unfiltered, ["observed_target_spots", "observed_reference_spots"]].iloc[0]) == [26, 4]
fig, axes = figure(3.45, 2)
fig.suptitle("AT15 pseudopalisades | B vs C", fontsize=12)
fig.supxlabel("Exclusive overlap ≥0.90 · ≥20 valid spots per arm · target / reference counts", fontsize=9)
models = ["B_strict", "C_finite", "tolerant"]
labels = ["B strict", "C finite", "Harmonized"]
for ax, (scope, title) in zip(axes, [("all_sections", "Across sections"), ("same_section", "Within S33")]):
    rows = data[(data.scope == scope) & ~data.exclude_AT15].set_index("model")
    for i, model in enumerate(models):
        y = rows.loc[model, "patient_equal_delta_pp"]
        if pd.isna(y):
            ax.text(i, 9, "Ineligible", ha="center", va="center")
        else:
            ax.scatter(i, y, marker="os^"[i], color=COLORS[i], s=65)
    ticks = [
        f"{label}\n{rows.loc[model, 'observed_target_spots']:,} / {rows.loc[model, 'observed_reference_spots']:,}"
        for model, label in zip(models, labels)
    ]
    ax.set_xticks(range(3), ticks)
    ax.set(xlim=(-.5,2.5), ylim=(0,22), title=title, ylabel="Hypoxic 1 difference (pp)")
save(fig, "S06-pseudopalisade", data)
