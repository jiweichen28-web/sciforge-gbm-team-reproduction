"""Audit completed independent NMF folders, then match fixed seed-0 rank-16 fits."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "NMF"), str(HERE.parent / "NMF/colocated-95c22c2")]
from search import RANKS, stability
from match import fractions, similarity
from plots import rank_plot, loading_plot


def read_rank(folder, rank, n_states, n_spots, matrix=None):
    h, err = [], []
    for seed in range(10):
        path = folder / f"rank{rank:02}-seed{seed:02}.npz"
        with np.load(path) as f:
            assert f["W"].shape == (n_spots, rank) and f["H"].shape == (rank, n_states)
            assert np.isfinite(f["W"]).all() and np.isfinite(f["H"]).all()
            assert f["W"].min() >= 0 and f["H"].min() >= 0
            if matrix is not None:
                np.testing.assert_allclose(np.linalg.norm(matrix - f["W"] @ f["H"]),
                                           float(f["error"]), rtol=1e-8, atol=1e-10)
            h.append(f["H"])
            err.append((rank, seed, int(f["iterations"]), float(f["error"]), bool(f["converged"])))
    value, n = stability(h)
    return h[0], (rank, value, n, float(np.median([x[3] for x in err]))), err


def main(run, author, out, font, spatial=None, published=None):
    paper = pd.read_csv(author, index_col=0)
    patients = sorted({c.rsplit("_", 1)[0] for c in paper})
    mode = "S06" if spatial else "S03"
    if mode == "S06":
        from hashlib import file_digest
        seal = json.loads((spatial / "s06-audit.json").read_text())
        assert (spatial / "COMPLETE").is_file() and seal["reference_draws"] == 32
        for path, sha in seal["sha256"].items():
            with open(path, "rb") as f:
                assert file_digest(f, "sha256").hexdigest() == sha
        stages = {"AT14": run}
    else:
        assert len(patients) == 12
        stages = {patient: run / patient for patient in patients}
    if mode == "S03":
        assert all((folder / "COMPLETE").is_file() for folder in stages.values())
    rank_rows, raw_rows, pairs, missing, summaries, coverage, top = [], [], [], [], [], [], []
    out.mkdir(parents=True)
    for patient, folder in stages.items():
        state = pd.read_csv(folder / "state_keys.tsv", sep="\t").state
        spot = pd.read_csv(folder / "spot_keys.tsv", sep="\t")
        assert state.is_unique and not spot.duplicated().any()
        by_section = spot.groupby("section").size()
        if mode == "S03":
            from publisher import SOURCE, published as read_portal
            references = {p.stem: read_portal(p) for p in sorted(SOURCE.glob(f"{patient}-*.h5ad"))}
            frames = pd.concat(references, names=["section", "spot_id"], join="inner")
            pd.testing.assert_frame_equal(frames.index.to_frame(index=False), spot)
            assert frames.columns.tolist() == state.tolist()
            source = pd.read_csv(folder / "input_coverage.tsv", sep="\t").set_index("section")
            pd.testing.assert_series_equal(source.spots.sort_index(), by_section, check_names=False)
            assert source.shared_states.eq(len(state)).all()
        else:
            material = spatial if seal["route"] == "new" else spatial.parent
            from search import stage_input
            frames = stage_input(sorted(material.glob("*/posterior_q05.tsv.gz")), lambda path: path.parent.name)
            pd.testing.assert_frame_equal(frames.index.to_frame(index=False), spot)
            assert frames.columns.tolist() == state.tolist() and len(spot) == 13387 and len(state) == 89
        coverage.extend((patient, section, n, len(state)) for section, n in by_section.items())
        matrix = frames.to_numpy(dtype=float)
        logged = pd.read_json(folder / "rank_stability.jsonl", lines=True)
        logged = logged.drop_duplicates("rank", keep="last").set_index("rank")
        assert set(logged.index) == set(RANKS)
        for rank in RANKS:
            first, metrics, rows = read_rank(folder, rank, len(state), len(spot), matrix)
            np.testing.assert_allclose(metrics[1], logged.loc[rank, "average_max_correlation"])
            assert metrics[2] == logged.loc[rank, "restart_pairs"]
            rank_rows.append((patient, *metrics))
            raw_rows.extend((patient, *r) for r in rows)
            if rank == 16:
                h = pd.DataFrame(first.T, index=state, columns=[f"fact_{i}" for i in range(16)])
        # Fixed seed 0 is predeclared independent of the paper match and error.
        author_factors = paper[[f"{patient}_{i}" for i in range(16)]]
        fit = fractions(h)
        comparisons = [(mode + ":" + patient + ":paper", fit, author_factors)]
        if published:
            control = published / patient
            assert (control / "COMPLETE").is_file()
            keys = pd.read_csv(control / "state_keys.tsv", sep="\t").state
            with np.load(control / "rank16-seed00.npz") as f:
                pub = pd.DataFrame(f["H"].T, index=keys, columns=h.columns)
            comparisons.extend([(mode + ":" + patient + ":published-fraction", fit, fractions(pub)),
                                (mode + ":" + patient + ":published-raw", h, pub)])
        for label, left, right in comparisons:
            start = len(pairs)
            similarity(left, right, label, pairs, missing, summaries)
            common = left.dropna().index.intersection(right.dropna().index)
            for row in pairs[start:]:
                l, r = row[1:3]
                a, b = (list(x.loc[common, k].nlargest(3).index) for x, k in ((left,l),(right,r)))
                top.append((label,l,r," | ".join(a)," | ".join(b),len(set(a)&set(b))))
        matched = {row[2]: row[1] for row in pairs if row[0] == mode + ":" + patient + ":paper"}
        shown = fit.reindex(index=author_factors.index).reindex(columns=[matched.get(c) for c in author_factors])
        loading_plot(shown, author_factors, patient, out, font)
    if mode == "S03":
        assert len(coverage) == 97 and sum(r[2] for r in coverage) == 343799
    ranks = pd.DataFrame(rank_rows, columns=["patient","rank","stability","finite_restart_pairs","median_error"])
    ranks["stability_order"] = ranks.groupby("patient").stability.rank(ascending=False, method="min")
    ranks["largest_over_0_8"] = ranks.groupby("patient")["rank"].transform(
        lambda values: values[ranks.loc[values.index, "stability"].gt(.8)].max()).eq(ranks["rank"])
    ranks.to_csv(out / "rank-summary.tsv", sep="\t", index=False, na_rep="NA")
    rank_plot(ranks, out, font)
    for name, values, cols in [
        ("fit-diagnostics",raw_rows,["patient","rank","seed","iterations","error","converged"]),
        ("input-coverage",coverage,["patient","section","spots","states"]),
        ("matches",pairs,["comparison","left","right","states","native_cosine","aligned_cosine","pearson",
                          "scale_left_to_right","residual_l2","low_cosine"]),
        ("unmatched",missing,["comparison","side","type","key"]),
        ("match-summary",summaries,["comparison","states","pairs","mean_cosine","median_cosine","min_cosine","low_n"]),
        ("top-states",top,["comparison","left","right","top3_left","top3_right","overlap"]),
    ]:
        pd.DataFrame(values, columns=cols).to_csv(out / f"{name}.tsv", sep="\t", index=False, na_rep="NA")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("run","author","out"):
        p.add_argument(name,type=Path)
    p.add_argument("--spatial", type=Path)
    p.add_argument("--published", type=Path)
    p.add_argument("--font", type=Path, default=Path("/System/Library/Fonts/Supplemental/Arial.ttf"))
    from threadpoolctl import threadpool_limits
    with threadpool_limits(limits=1):
        main(**vars(p.parse_args()))
