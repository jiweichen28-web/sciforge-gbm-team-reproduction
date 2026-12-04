"""Plot the independent B/C pseudopalisade reconciliation."""
from plot_common import *

source = Path("full-reproduction/incoming/C-publication-00e5afc/full-reproduction/C/publication-4468d2a/S06-independent")
data = read(source / "patient-equal.tsv")
assert len(data) == 12
fig, axes = figure(2.85, 2)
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
    ax.set_xticks(range(3), labels)
    ax.set(xlim=(-.5,2.5), ylim=(0,22), title=title, ylabel="Hypoxic 1 difference (pp)")
save(fig, "S06-pseudopalisade", data)
