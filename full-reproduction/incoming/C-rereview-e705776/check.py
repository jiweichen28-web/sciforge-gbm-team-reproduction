"""Review A's registered-label export against public source metadata and frozen results."""
import argparse
from hashlib import file_digest
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

p = argparse.ArgumentParser()
p.add_argument("transfer", type=Path)
p.add_argument("rendered", type=Path)
args = p.parse_args()
a = args.transfer / "full-reproduction/A"
v1, v2 = a / "figures", a / "figures-v2"
g = a / "G03"
run = g / "short-run"
cache = Path("data/cache/public_sources")
fields = ["study", "batch_category", "cell_id", "publisher_row"]
read = lambda path, **kw: pd.read_csv(path, sep="\t", **kw)


def sha(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


lines = [line.split(None, 1) for line in (v2 / "review-evidence.sha256").read_text().splitlines()]
assert len(lines) == 18 and all(sha(args.transfer / path) == value for value, path in lines)
print("v2 evidence SHA-256", len(lines), sha(v2 / "review-evidence.sha256"))

inputs = read(run / "inputs.tsv")
shards = cache / "GBO_published_counts_sample"
assert len(inputs) == 73 and inputs.file.is_unique and set(inputs.file) == {x.name for x in shards.glob("*.h5ad")}
parts = []
for row in inputs.itertuples(index=False):
    path = shards / row.file
    assert sha(path) == row.sha256
    with h5py.File(path) as h:
        cols = {}
        for name in fields + ["sample_name", "predictions"]:
            x = h[f"obs/{name}"]
            if isinstance(x, h5py.Group):
                codes = x["codes"][:]
                assert (codes >= 0).all()
                cols[name] = x["categories"].asstr()[:][codes]
            else:
                cols[name] = x[:] if name == "publisher_row" else x.asstr()[:]
        part = pd.DataFrame(cols)
        assert part.study.eq(row.study).all() and part.batch_category.eq(row.batch).all()
        parts.append(part)
public = pd.concat(parts, ignore_index=True).set_index(fields).sort_index()
registered = read(v2 / "registered-prediction-keys.tsv.gz").set_index(fields).sort_index()
assert public.index.is_unique and registered.index.is_unique and len(registered) == 9115
assert registered.reset_index().publisher_row.is_unique
pd.testing.assert_index_equal(registered.index, public.index)
assert registered.publisher_prediction.eq(public.predictions).all()

reference = cache / "unpacked/snrna/GBM_space_snRNA.h5ad"
source = read(args.transfer / "full-reproduction/public-input-sources.tsv", header=None)
declared, = source.loc[source.iloc[:,2].eq("unpacked/snrna/GBM_space_snRNA.h5ad")].itertuples(index=False,name=None)
assert reference.stat().st_size == int(declared[3])
with h5py.File(reference) as h:
    keys = pd.Index(h["obs/cell_id"].asstr()[:])
    assert keys.is_unique
    atlas = registered.xs("GBM-space", level="study").reset_index()
    indices = keys.get_indexer(atlas.cell_id)
    assert len(atlas) == 1819 and (indices >= 0).all()
    for col, expect in [("annotation_coarse", "registered_label"), ("sample", "batch_category")]:
        codes = h[f"obs/{col}/codes"][:][indices]
        assert (codes >= 0).all()
        assert atlas[expect].eq(h[f"obs/{col}/categories"].asstr()[:][codes]).all()
    assert atlas.label_source.eq("independent_snRNA_annotation_coarse").all()

joined = registered.join(public[["sample_name"]], validate="one_to_one").reset_index()
query = joined.loc[joined.study.ne("GBM-space")]
assert len(query) == 7296 and query.registered_label.eq("Unknown").all() and query.label_source.eq("query_mask").all()
assert set(atlas.registered_label).isdisjoint({"Unknown"})
print("public shards", len(inputs), "registry labels", len(atlas), "atlas; masked query by study",
      query.groupby("study").size().to_dict())
for path, label in [(run / "predictions.tsv", "label"), (g / "full-key-check/model_public_join.tsv.gz", "label")]:
    saved = read(path).set_index(fields).sort_index()
    pd.testing.assert_index_equal(registered.index, saved.index)
    for name in ["registered_label", "independent_prediction", "publisher_prediction"]:
        assert registered[name].eq(saved[label if name == "registered_label" else name]).all()
    if "predictions" in saved:
        assert saved.predictions.eq(public.predictions).all()
        assert saved.sample_name.eq(public.sample_name).all()
        for k in ["study", "batch_category", "cell_id"]:
            assert np.array_equal(saved[k + "_public"].to_numpy(), saved.index.get_level_values(k))

agreement = joined.independent_prediction.eq(joined.publisher_prediction)
assert agreement.eq(joined.exact_agreement).all()
val = joined.assign(matches=agreement).groupby("study").matches.agg(["size", "sum"])
frozen = read(run / "agreement.tsv").set_index("study").sort_index()
assert val["size"].eq(frozen.rows).all() and val["sum"].eq(frozen.exact_prediction_agreement).all()
assert val["size"].eq(frozen.published_label_rows).all()
print("exact agreement", val.to_dict("index"))
grp = ["study", "sample_name", "independent_prediction"]
comp = query.groupby(grp).size().rename("n").reset_index()
comp["denominator"] = comp.groupby(grp[:2]).n.transform("sum")
expected = read(g / "full-key-check/independent_composition.tsv")
pd.testing.assert_frame_equal(comp, expected.sort_values(grp).reset_index(drop=True))
print("query composition exact", len(comp), "rows")
for name in ("scvi", "scanvi"):
    history = read(run / f"{name}_history.tsv", header=[0,1], index_col=0)
    assert list(history.index) == [0,1,2] and np.isfinite(history.to_numpy()).all()
    print(name, "finite epochs", len(history))
for name in ("input.tsv", "main.svg", "main.png"):
    assert sha(v2 / "rna-atac" / name) == sha(args.rendered / name)
assert sha(v1 / "rna-atac/input.tsv") == sha(v2 / "rna-atac/input.tsv")
print("revised RNA–ATAC input/SVG/PNG reproduced byte for byte; v1 input retained")
