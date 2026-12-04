"""Check sealed results using their exported sufficient statistics."""
from pathlib import Path

from PIL import Image
import numpy as np
import pandas as pd

ROOT = Path("roles/C")


def read(name):
    return pd.read_csv(ROOT / "tables" / f"{name}.tsv", sep="\t")


clones = read("clone_composition")
group_keys = ["probability_gt", "site", "selection", "clone", "level"]
totals = clones.groupby(group_keys).agg(n=("n", "sum"), clone_n=("clone_n", "first"))
assert totals.n.eq(totals.clone_n).all()
assert clones.supported.eq(clones.n.ge(10) & clones.fraction.ge(.03)).all()
assert read("clone_join_audit").groupby("_merge").n.sum().to_dict() == {"both": 26791, "right_only": 59192}
assert read("author_fig4b_comparison").difference.eq(0).sum() == 20

baf = read("baf_loci")
shared = baf.loc[baf._merge.eq("both")]
assert len(shared) == 2558
p_arm = shared.loc[shared.arm.eq("p")]
assert len(p_arm) == 485 and np.isclose(p_arm.folded_L1_minus_L0.mean(), .3614824721)

metacells = read("metacell_join_audit")
assert metacells.n.sum() == 16761 and metacells._merge.eq("both").all()
assert metacells.patient.nunique() == 12
markers = read("marker_effects").query("patient == 'pooled' and reference == 'other_malignant'")
assert len(markers) == 8 and markers.sign_match.sum() == 6

keys = ["overlap", "rule", "minimum", "scope"]
patients = read("spatial_patient_effects")
summaries = read("spatial_summary").set_index(keys)
leave_out = read("spatial_leave_one_out").set_index([*keys, "excluded_patient"])
for key, group in patients.groupby(keys):
    good = group.loc[group.eligible]
    summary = summaries.loc[key]
    assert len(good) == summary.patient_n
    assert good.n_pseudo.sum() == summary.n_pseudo and good.n_cellular.sum() == summary.n_cellular
    delta = good.ratio_sum_pseudo / good.n_pseudo - good.ratio_sum_cellular / good.n_cellular
    assert np.isclose(delta.mean(), summary.ratio_patient_equal, equal_nan=True)
    for patient in good.patient:
        recomputed = delta.loc[good.patient.ne(patient)].mean()
        assert np.isclose(recomputed, leave_out.loc[(*key, patient), "ratio_delta"], equal_nan=True)
primary = summaries.loc[(.9, "exclusive", 20, "all_sections")]
assert (primary.patient_n, primary.n_pseudo, primary.n_cellular) == (1, 26, 21522)
assert np.isclose(primary.ratio_patient_equal, .174100, atol=1e-6)

for name in ["chr17_baf", "clone_composition", "marker_directions", "spatial_hypoxic1"]:
    with Image.open(ROOT / "figures" / f"{name}.png") as image:
        assert image.width > 500 and image.height > 300
        image.verify()

print("Verified clone strata, BAF loci, metacell pairs, all spatial summaries and leave-one-out rows, and PNG integrity.")
