"""Summarize published GFP-selected states by line, time, condition and sample."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("sample_states", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    data = pd.read_csv(a.sample_states, sep="\t").query("study == 'xenium_GFP_data'").copy()
    fields = data.sample_name.str.extract(
        r"^(?P<line>E(?:25|30)): Day (?P<day>\d+) \((?P<condition>[^)]+)\)$"
    )
    assert fields.notna().all().all()
    fields["day"] = fields.day.astype(int)
    data = data.join(fields)
    keys = ["line", "day", "condition"]
    sample_keys = keys + ["batch_category"]
    assert not data.duplicated(sample_keys + ["predictions"]).any()
    by_state = data.pivot(index=sample_keys, columns="predictions", values="n").fillna(0)
    by_state = by_state.astype("int64")
    denom = by_state.sum(axis=1)
    assert denom.sum() == data.n.sum()
    source = data.groupby(sample_keys).denominator.first().reindex(denom.index)
    assert np.array_equal(denom, source)
    fraction = by_state.div(denom, axis=0)
    groups = by_state.groupby(level=keys)
    pooled = groups.sum().stack().rename("state_rows")
    fractions = fraction.groupby(level=keys).mean().stack().rename("sample_mean_fraction")
    sample_n = groups.size().rename("sample_n")
    all_n = denom.groupby(level=keys).sum().rename("denominator")
    out = pooled.to_frame().join(fractions).join(all_n).join(sample_n)
    out["pooled_fraction"] = out.state_rows / out.denominator
    assert np.allclose(out.groupby(level=keys).pooled_fraction.sum(), 1)
    assert np.allclose(out.groupby(level=keys).sample_mean_fraction.sum(), 1)
    out.to_csv(a.out/"gfp_time_state.tsv", sep="\t")
    denom.rename("gfp_selected_rows").to_csv(a.out/"gfp_samples.tsv", sep="\t")
    print(f"{len(denom)} sample keys, {len(all_n)} line/day/condition groups, {denom.sum()} GFP-selected rows")


if __name__ == "__main__":
    main()
