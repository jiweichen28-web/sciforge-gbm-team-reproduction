"""Reduce duplicate published latent-time observations to one value per frozen nuclear key."""
from pathlib import Path

import pandas as pd

D = Path(__file__).resolve().parent
K = D.parent / "special"
index = ["patient", "Patient_Clone", "site_id", "high_diversity_within_public_subset"]
rows = pd.read_csv(K / "T01_portal_key_audit.tsv.gz", sep="\t")
assert rows["_merge"].eq("both").all()
assert rows.obs_names.eq(rows.cell_id).all() and rows.patient.eq(rows.donor_id).all()
keys = ["patient", "cell_id"]
assert rows.groupby(keys)[index[1:] + ["state"]].nunique().le(1).all().all()
assert not rows[index + ["state", "time"]].isna().any().any()
unique = rows.groupby(index + ["state", "cell_id"], as_index=False).time.median()
site = unique.groupby(index + ["state"]).time.agg(n="size", median="median").reset_index()
assert (len(rows), len(unique), len(site)) == (95014, 88495, 187)
pairs = site.pivot(index=index, columns="state", values="median").dropna()
assert len(pairs) == 90 and (pairs.gliosis_hypoxia > pairs.developmental).sum() == 87
site.to_csv(D / "t01_unique_nuclear_site.tsv", sep="\t", index=False)
