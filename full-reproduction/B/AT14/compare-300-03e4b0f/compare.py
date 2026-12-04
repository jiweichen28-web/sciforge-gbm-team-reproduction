"""Frozen pairwise and fixed-rank comparison for the authorized AT14 experiment."""
import argparse
import hashlib
from itertools import combinations
import json
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from threadpoolctl import threadpool_limits

B = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(B / folder) for folder in ("S05-267db5c", "AT14", "NMF",
                                             "NMF/colocated-95c22c2", "formal-a0d453c")]
import audit as s05
from s06_reference import digest, epoch_numbers
from search import search
from match import fractions, similarity
from plots import WIDTH, plt, save


def verify_hashes(root, manifest):
    for line in manifest.read_text().splitlines():
        expected, path = line.split("  ", 1)
        if digest(root / path) != expected:
            raise ValueError(f"Digest mismatch: {path}")


def read_layers(short, formal):
    verify_hashes(short, short / "bundle-inputs.sha256")
    if formal:
        assert (formal / "S06_300_VERIFIED").is_file()
        assert epoch_numbers(formal / "epoch.tsv") == list(range(1, 301))
        launch = json.loads((formal / "launch.json").read_text())
        frozen = json.loads((short / "short-run/joint-35/provenance.json").read_text())
        assert launch["from_scratch"] and launch["seed"] == 0 and launch["spatial_epochs"] == 300
        assert launch["reference_draws"] == 32 and launch["reference_sha256"] != frozen["reference_sha256"]
        verify_hashes(formal, formal / "output.sha256")
        state_order = pd.read_csv(formal / "input-state-keys.tsv", sep="\t").state.tolist()
    else:
        state_order = None
    sections = {}
    for name in s05.SECTIONS:
        pub, a, _ = s05.align(short / "short-run", short / "published", name)
        layers = {"published": a["published"], "joint-35": a["joint-35"]}
        if state_order is None:
            state_order = layers["joint-35"].columns.tolist()
        if formal:
            folder = formal / name
            keys = pd.read_csv(folder / "keys.tsv", sep="\t", index_col=0)
            post = pd.read_csv(folder / "posterior_q05.tsv.gz", sep="\t", index_col=0)
            keys = keys.rename_axis("spot_id")
            post = post.rename_axis("spot_id")
            published_keys = pub[s05.KEYS].rename_axis("spot_id")
            assert keys.index.is_unique and post.index.equals(keys.index)
            assert published_keys.index.is_unique and set(keys.index) == set(published_keys.index)
            pd.testing.assert_frame_equal(keys.loc[published_keys.index, s05.KEYS], published_keys,
                                          check_dtype=False)
            prefix = "q05cell_abundance_w_sf_"
            assert post.columns.is_unique and post.columns.str.startswith(prefix).all()
            post.columns = post.columns.str.removeprefix(prefix)
            assert post.columns.tolist() == state_order
            layers["joint-300"] = post.loc[pub.index]
        for label, frame in layers.items():
            assert len(frame.columns) == 89 and set(frame) == set(state_order)
            frame = frame.loc[:, state_order].astype("float64")
            assert np.isfinite(frame).all().all() and frame.ge(0).all().all()
            layers[label] = frame
        sections[name] = pub, layers
    return sections


def pair_stats(sections, umi_file, out):
    wanted = ["section", "spot_id", "umi"]
    umi = pd.concat([chunk[chunk.section.isin(sections)] for chunk in pd.read_csv(
        umi_file, sep="\t", usecols=wanted, chunksize=40000)])
    assert not umi.duplicated(["section", "spot_id"]).any()
    rows, coverage = [], []
    for name, (pub, layers) in sections.items():
        u = umi[umi.section.eq(name)].set_index("spot_id").umi
        assert set(u.index) == set(pub.index)
        regions = [field for field in pub if field.startswith("region:")]
        assert not regions
        coverage.append((name, len(pub), int(u.notna().sum()), int(u.gt(0).sum()), int(u.eq(0).sum()),
                         int(u.sum()), u.median(), len(regions), "NA"))
        for left, right in combinations(layers, 2):
            for state in layers[left]:
                a, b = layers[left][state], layers[right][state]
                delta = b - a
                rho = spearmanr(a, b).statistic if a.nunique() > 1 and b.nunique() > 1 else np.nan
                rows.append((name, state, left, right, len(delta), a.mean(), b.mean(), a.median(), b.median(),
                             delta.mean(), delta.abs().mean(), rho))
    fit = pd.DataFrame(rows, columns=["section","state","left","right","valid_spots","left_mean","right_mean",
                                      "left_median","right_median","signed_difference","mae","spearman"])
    fit.to_csv(out / "abundance.tsv", sep="\t", index=False, na_rep="NA")
    focus = fit[fit.state.isin(s05.FOCUS)]
    focus.to_csv(out / "hypoxic.tsv", sep="\t", index=False, na_rep="NA")
    if "joint-300" in fit.right.unique():
        wide = focus[focus.left.eq("published")].pivot(index=["section","state"], columns="right",
                                                        values=["spearman","mae","signed_difference"])
        changes = pd.DataFrame({
            "spearman_change_300_minus_35": wide["spearman"]["joint-300"] - wide["spearman"]["joint-35"],
            "mae_change_300_minus_35": wide["mae"]["joint-300"] - wide["mae"]["joint-35"],
            "signed_bias_35": wide["signed_difference"]["joint-35"],
            "signed_bias_300": wide["signed_difference"]["joint-300"],
        })
        changes.to_csv(out / "hypoxic-300-vs-35.tsv", sep="\t", na_rep="NA")
    pd.DataFrame(coverage, columns=["section","tissue_spots","umi_available","umi_positive","umi_zero",
                                    "umi_total","umi_median","pathology_columns","pathology_effect"]).to_csv(
        out / "coverage.tsv", sep="\t", index=False)
    return fit


def plot_hypoxia(sections, out, font):
    labels = list(next(iter(sections.values()))[1])
    titles = {"published": "Published", "joint-35": "35 epochs, q05", "joint-300": "300 epochs, q05"}
    for state in s05.FOCUS:
        vmax = max(frame[state].max() for _, layers in sections.values() for frame in layers.values())
        fig, axes = plt.subplots(4, len(labels), figsize=(WIDTH, 7), layout="constrained")
        for i, (section, (pub, layers)) in enumerate(sections.items()):
            for j, label in enumerate(labels):
                ax = axes[i, j]
                field = ax.scatter(pub.x_px, pub.y_px, c=layers[label][state], s=1.2, linewidths=0,
                                   vmin=0, vmax=vmax, cmap="viridis")
                ax.set(xticks=[], yticks=[], aspect="equal")
                ax.invert_yaxis()
                for spine in ax.spines.values():
                    spine.set_visible(False)
                if i == 0:
                    ax.set_title(titles[label])
                if j == 0:
                    ax.set_ylabel(section.removeprefix("AT14-BRA-4-"), rotation=0, labelpad=20)
        fig.colorbar(field, ax=axes[:, -1], label="Raw abundance", shrink=.75)
        fig.suptitle(state)
        save(fig, out, state.lower().replace(" ", "-"), font)


def fit_layers(sections, out, store, author):
    layers = list(next(iter(sections.values()))[1])
    models, zero = {}, []
    store.mkdir(parents=True, exist_ok=True)
    for layer in layers:
        frame = pd.concat({s: layers[layer] for s, (_, layers) in sections.items()}, names=["section","spot_id"])
        same = np.ascontiguousarray(frame.to_numpy(dtype="<f8"))
        key = hashlib.sha256(same.tobytes()).hexdigest()
        folder = store / layer
        if not folder.exists():
            folder.mkdir()
            (folder / "matrix.sha256").write_text(key+"\n")
        else:
            assert (folder / "matrix.sha256").read_text().strip() == key
        if not (folder / "COMPLETE").exists():
            memory_gate()
            with threadpool_limits(limits=1):
                search(frame, folder, (16,))
            assert len(pd.read_csv(folder / "fit_diagnostics.tsv", sep="\t")) == 10
            seal = {p.name: digest(p) for p in sorted(folder.iterdir()) if p.is_file()}
            (folder / "checksums.json").write_text(json.dumps(seal, indent=2) + "\n")
            (folder / "COMPLETE").touch()
        for name, expected in json.loads((folder / "checksums.json").read_text()).items():
            assert digest(folder / name) == expected
        pd.testing.assert_frame_equal(pd.read_csv(folder / "spot_keys.tsv", sep="\t"),
                                      frame.index.to_frame(index=False), check_dtype=False)
        assert pd.read_csv(folder / "state_keys.tsv", sep="\t").state.tolist() == frame.columns.tolist()
        for seed in range(10):
            with np.load(folder / f"rank16-seed{seed:02}.npz", allow_pickle=False) as fit:
                w, h = fit["W"], fit["H"]
                assert w.shape == (len(frame), 16) and h.shape == (16, frame.shape[1])
                zero.extend((layer, seed, f"fact_{i}", not w[:,i].any(), not h[i].any()) for i in range(16))
                if seed == 0:
                    models[layer] = pd.DataFrame(h.T, index=frame.columns, columns=[f"fact_{i}" for i in range(16)])
    paper = pd.read_csv(author, index_col=0)[[f"AT14_{i}" for i in range(16)]]
    paper.index = paper.index.str.replace(r"^(Hypoxic [12]) \(cell state\)$", r"\1", regex=True)
    assert paper.shape == (37, 16) and paper.index.is_unique
    pairs, missing, summary, tops = [], [], [], []
    comparisons = [(f"{a} vs {b}", fractions(models[a]), fractions(models[b])) for a, b in combinations(layers, 2)]
    comparisons += [(f"{k} vs Fig. 2b", fractions(frame), paper) for k, frame in models.items()]
    for name, left, right in comparisons:
        prev = len(pairs)
        similarity(left, right, name, pairs, missing, summary)
        common = left.dropna().index.intersection(right.dropna().index)
        for row in pairs[prev:]:
            a,b = row[1:3]
            top_a,top_b=(frame.loc[common, col].nlargest(3).index.tolist() for frame,col in ((left,a),(right,b)))
            tops.append((name,a,b," | ".join(top_a)," | ".join(top_b),len(set(top_a)&set(top_b))))
    for name, data, columns in (
        ("zero-factors",zero,["layer","seed","factor","zero_W","zero_H"]),
        ("loading-match",pairs,["comparison","left","right","states","native_cosine","aligned_cosine","pearson","scale","residual","cosine_below_0_5"]),
        ("unmatched",missing,["comparison","side","type","key"]),
        ("match-summary",summary,["comparison","states","pairs","mean_cosine","median_cosine","min_cosine","low_n"]),
        ("top-states",tops,["comparison","left","right","left_top_3","right_top_3","shared_top_count"])):
        pd.DataFrame(data,columns=columns).to_csv(out / (name+".tsv"),sep="\t",index=False,na_rep="NA")


def memory_gate():
    import re
    import subprocess
    while True:
        free = subprocess.check_output(["memory_pressure","-Q"],text=True)
        swap = subprocess.check_output(["sysctl","-n","vm.swapusage"],text=True)
        percent = int(re.search(r"free percentage: (\d+)%",free)[1])
        remaining = float(re.search(r"free = ([\d.]+)M",swap)[1])
        if percent >= 30 and remaining >= 512:
            return
        print(f"NMF waits for headroom: {percent}% free, {remaining} MiB swap free",flush=True)
        time.sleep(30)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("short","umi","author","out"):
        p.add_argument(arg,type=Path)
    p.add_argument("--formal",type=Path)
    p.add_argument("--nmf-store",type=Path)
    p.add_argument("--font",type=Path,default=Path("/System/Library/Fonts/Supplemental/Arial.ttf"))
    args=p.parse_args()
    args.out.mkdir(parents=True)
    sections=read_layers(args.short,args.formal)
    pair_stats(sections,args.umi,args.out)
    plot_hypoxia(sections,args.out,args.font)
    if args.nmf_store:
        fit_layers(sections,args.out,args.nmf_store,args.author)
    inputs = [args.short / "bundle-inputs.sha256", args.umi, args.author, Path(__file__)]
    if args.formal:
        inputs.append(args.formal / "output.sha256")
    (args.out / "sources.sha256").write_text("".join(f"{digest(p)}  {p.resolve()}\n" for p in inputs))
    (args.out / "files.sha256").write_text("".join(f"{digest(p)}  {p.name}\n" for p in sorted(args.out.iterdir())
                                                   if p.name != "files.sha256"))
    (args.out / "COMPLETE").touch()


if __name__ == "__main__":
    main()
