"""Compare publisher snRNA annotation metadata to the frozen portal projection."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

FIELDS = ["donor_id", "site_id", "sample", "cell_status", "annotation_granular", "annotation_coarse"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("h5ad", type=Path)
    p.add_argument("projection", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    with h5py.File(a.h5ad) as h:
        obs = h["obs"]
        ids = pd.Index(obs["cell_id"].asstr()[:])
        assert ids.is_unique and not ids.hasnans
        expected = pd.read_csv(a.projection, sep="\t", usecols=["cell_id", *FIELDS]).set_index("cell_id")
        assert expected.index.is_unique
        joined = ids.isin(expected.index)
        ref = expected.reindex(ids)
        mismatch = []
        first = pd.DataFrame(index=ids)
        different = ~joined
        for field in FIELDS:
            node = obs[field]
            direct = (pd.Categorical.from_codes(node["codes"][:], node["categories"].asstr()[:])
                      if isinstance(node, h5py.Group) else node.asstr()[:])
            unequal = joined & (np.asarray(direct) != ref[field].to_numpy())
            mismatch.append((field, int(unequal.sum())))
            different |= unequal
            first[f"publisher_{field}"] = direct
            first[f"frozen_{field}"] = ref[field].to_numpy()
        first.loc[different].to_csv(a.out / "publisher_differences.tsv", sep="\t",
                                    index_label="cell_id", na_rep="NA")
    pd.DataFrame(mismatch, columns=["field", "matched_key_mismatches"]).to_csv(
        a.out / "field_audit.tsv", sep="\t", index=False)
    audit = {"publisher_rows": len(ids), "frozen_rows": len(expected), "matched": int(joined.sum()),
             "publisher_only": int((~joined).sum()), "frozen_only": int((~expected.index.isin(ids)).sum()),
             "matched_rows_with_conflict": int(different.sum() - (~joined).sum())}
    (a.out / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit))


if __name__ == "__main__":
    main()
