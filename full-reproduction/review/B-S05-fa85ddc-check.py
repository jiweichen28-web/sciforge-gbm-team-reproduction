"""Independently audit AT14 publication H5AD and sealed short-fit exports."""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

bundle, source = map(Path, sys.argv[1:])
expected = pd.read_csv(bundle / "same-spot-difference.tsv", sep="\t").set_index(
    ["section", "state", "left", "right"]
)
regions = pd.read_csv(bundle / "region-effects.tsv", sep="\t")
assert len(regions) == 560
assert regions.filter(regex="_(present)$|^min_5_each$").eq(False).all().all()
assert regions.filter(regex="_(selected|common)$").eq(0).all().all()
assert regions.filter(regex="_(mean|delta)$|^same_direction:").isna().all().all()
total = 0
print("section\tstate\tn\trho3\trho35\tmean_error3\tmean_error35\tMAE3\tMAE35")
for site, count in zip(("2_1", "2_2", "4_1", "4_2"), (3534, 3192, 2746, 3915)):
    section = f"AT14-BRA-4-FO-{site}"
    obj = ad.read_h5ad(source / f"{section}.h5ad", backed="r")
    mask = obj.obs.in_tissue.eq(1)
    obs = obj.obs.loc[mask]
    assert len(obs) == count and obs.index.is_unique and obs.sample_name.eq(section).all()
    total += count
    kinds = obj.var.feature_types
    assert not kinds.eq("Histopath annotation overlap").any()
    assert len(regions.loc[regions.section.eq(section)]) == 140
    cols = np.flatnonzero(kinds.eq("Cell state abundances"))
    names = obj.var_names[cols].str.replace(r"^(Hypoxic [12]) \(cell state\)$", r"\1", regex=True)
    assert len(names) == 89 and names.is_unique
    values = pd.DataFrame(obj.X.to_memory()[mask.to_numpy()][:, cols].toarray(), index=obs.index, columns=names)
    obj.file.close()
    fits = {}
    for epochs in (3, 35):
        folder = bundle / "short-run" / f"joint-{epochs}" / section
        keys = pd.read_csv(folder / "keys.tsv", sep="\t", index_col=0)
        post = pd.read_csv(folder / "posterior_q05.tsv.gz", sep="\t", index_col=0)
        assert keys.index.is_unique and keys.index.equals(post.index)
        assert set(keys.index) == set(obs.index)
        assert keys.portal_section.eq(section).all()
        for field in ("sample", "array_row", "array_col"):
            assert keys.loc[obs.index, field].eq(obs[field]).all()
        post.columns = post.columns.str.removeprefix("q05cell_abundance_w_sf_")
        assert post.columns.is_unique and set(post.columns) == set(names)
        fits[epochs] = post.loc[obs.index, names]
    for frame in (values, *fits.values()):
        assert np.isfinite(frame).all().all() and frame.ge(0).all().all()
    for state in ("Hypoxic 1", "Hypoxic 2"):
        results = []
        for epochs in (3, 35):
            delta = fits[epochs][state] - values[state]
            result = [spearmanr(values[state], fits[epochs][state]).statistic,
                      delta.mean(), delta.abs().mean()]
            row = expected.loc[(section, state, "published", f"joint-{epochs}")]
            assert row.paired_n == count
            np.testing.assert_allclose(result, row[["spearman", "mean_right_minus_left", "mae"]].astype(float))
            results.append(result)
        assert results[1][0] > results[0][0] > 0
        print(section, state, count, *(f"{item:.8f}" for item in np.array(results).T.ravel()), sep="\t")
assert total == 13387
clock = pd.read_csv(bundle / "short-run/joint-35/epoch_wallclock.tsv", sep="\t")
assert clock.epoch.tolist() == list(range(1, 36))
seconds = clock.wall_seconds.sum()
scenario = clock.loc[clock.epoch.ge(5), "wall_seconds"].median() * 6000 / 3600
print(f"# 35 epochs {seconds:.6f} s, 6000-epoch linear scenario {scenario:.6f} h")
