"""Compare the landed composition to the author Fig. 4b summary."""
import pandas as pd

from analyze import CACHE, CONFIG, OUT, read, save

summary = read(OUT / "clone_composition.tsv", dtype={"clone": str})
threshold = CONFIG["clone"]["primary_probability_strictly_above"]
own = summary.query("probability_gt == @threshold and site == 'all' and selection == 'all_high' "
                    "and level == 'coarse' and clone != 'diploid'").copy()
categories = {
    "AC-gliosis-like": "AC-gliosis-hypoxia", "AC-progenitor-like": "AC-gliosis-hypoxia",
    "Gliosis-like": "AC-gliosis-hypoxia", "Hypoxic": "AC-gliosis-hypoxia",
    "NPC-neuronal-like": "Neuron-like", "OPC-like": "OPC-NPC-like",
    "OPC-NPC-like": "OPC-NPC-like", "OPC-neuronal-like": "OPC-NPC-like",
    "Proliferative": "Proliferative",
}
own["category"] = own.state.map(categories)
assert own.category.notna().all()
own["clone"] = CONFIG["clone"]["patient"] + "_" + own.clone
recomputed = own.groupby(["clone", "clone_n", "category"], as_index=False).n.sum()
recomputed["recomputed"] = recomputed.n / recomputed.clone_n
author = pd.read_csv(CACHE / "author_code/data/Fig4/Fig4b_AT10_clone_composition.csv")
author = author.melt(id_vars="clone", var_name="category", value_name="author")
comparison = recomputed.merge(author, on=["clone", "category"], how="outer", validate="one_to_one")
comparison["difference"] = comparison.recomputed - comparison.author
save(comparison, "author_fig4b_comparison")
