"""Independently audit the three panels assigned to C at A commit 67b315d."""
import argparse
from collections import Counter
from hashlib import file_digest
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET

import h5py
import numpy as np
import pandas as pd
from PIL import Image

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("transfer", type=Path)
p.add_argument("replay", type=Path)
args = p.parse_args()
a = args.transfer / "full-reproduction/A"
f = a / "figures"
cache = Path("data/cache/public_sources")
ns = "{http://www.w3.org/2000/svg}"


def tsv(path):
    return pd.read_csv(path, sep="\t")


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


for name in ("sources.sha256", "output.sha256"):
    entries = [line.split(None, 1) for line in (f / name).read_text().splitlines()]
    assert all(digest(args.transfer / path) == sha for sha, path in entries)
    print(name, len(entries), "verified")

for name, mm in {"rna-atac": (162, 73), "gbo-predictions": (166, 51),
                 "gbo-agreement": (125, 52)}.items():
    for item in ["input.tsv", "main.svg", "main.png"]:
        assert digest(f / name / item) == digest(args.replay / name / item)
    svg = ET.parse(args.replay / name / "main.svg").getroot()
    assert not list(svg.iter(ns + "image"))
    assert all(abs(float(svg.get(k)[:-2]) / 72 * 25.4 - v) < 1e-5
               for k, v in zip(["width", "height"], mm))
    texts = list(svg.iter(ns + "text"))
    assert texts and all("font-size: 9px; font-family: 'Arial'" in x.get("style", "") for x in texts)
    assert not any(re.search(r"\bfill:\s*(?!#000000\b|black\b)\S+", x.get("style", ""))
                   for x in texts)
    assert all(not re.search(r"[\u3400-\u9fff]", "".join(x.itertext())) for x in texts)
    with Image.open(args.replay / name / "main.png") as im:
        assert all(abs(dpi - 300) < .01 for dpi in im.info["dpi"])
        assert all(abs(pixels - value * 300 / 25.4) < 1 for pixels, value in zip(im.size, mm))
        print(name, mm, len(texts), "editable Arial 9 pt, 0 rasters", im.size, im.info["dpi"])
        im.verify()

markers = {"HILPDA": "Hypoxic", "AQP4": "Gliosis-like"}
frames, ids = {}, {}
for modality, stem in {"rna": "rna", "atac": "genescore"}.items():
    path = cache / f"{stem}_metacell_scdori_11_03_24.h5ad"
    print("M01 source", path.name, digest(path))
    with h5py.File(path) as h:
        keys = pd.Index(h["obs/_index"].asstr()[:], name="metacell")
        ids[modality] = pd.Index(h["var/_index"].asstr()[:])
        assert keys.is_unique and ids[modality].is_unique
        frames[modality] = pd.DataFrame(
            {gene: h["X"][:, ids[modality].get_loc(gene)].astype("float64") for gene in markers},
            index=keys,
        )
assert set(frames["rna"].index) == set(frames["atac"].index)
assert (len(ids["rna"]), len(ids["atac"]), len(ids["rna"].intersection(ids["atac"]))) == (3192, 24919, 3160)
joint = frames["rna"].merge(frames["atac"], left_index=True, right_index=True,
                            suffixes=("_rna", "_atac"), validate="one_to_one")
assert len(joint) == 16761
key_fields = joint.index.str.split("|")
assert all(len(k) == 4 and all(k) for k in key_fields)
joint["state"] = [k[1] for k in key_fields]
joint["patient"] = [k[3] for k in key_fields]
dictionary = tsv(Path("roles/C/inputs/A-state-dictionary-v1.tsv"))
joint = joint[joint.state.isin(dictionary.loc[dictionary.cell_status.eq("Malignant"), "coarse"])]
assert len(joint) == 9464 and joint.patient.nunique() == 12
rows = []
for patient, group in joint.groupby("patient"):
    for gene, state in markers.items():
        target = group.state.eq(state)
        cols = [gene + "_rna", gene + "_atac"]
        delta = group.loc[target, cols].mean() - group.loc[~target, cols].mean()
        rows.append((patient, state, gene, target.sum(), (~target).sum(), *delta))
sealed = tsv(f / "rna-atac/input.tsv").sort_values(["patient", "gene"]).reset_index(drop=True)
actual = pd.DataFrame(rows, columns=sealed.columns).sort_values(["patient", "gene"]).reset_index(drop=True)
pd.testing.assert_frame_equal(actual, sealed, check_exact=False, rtol=1e-6, atol=1e-7)
print("M01 max absolute delta deviation", (actual[["rna_delta", "atac_delta"]] -
      sealed[["rna_delta", "atac_delta"]]).abs().max().to_dict())
for gene, group in actual.groupby("gene"):
    print(gene, [(r.patient, ("+" if r.rna_delta > 0 else "-") + ("+" if r.atac_delta > 0 else "-"))
                 for r in group.itertuples()])
print("RNA–ATAC raw dimensions and exact intersection verified", len(joint), joint.patient.nunique())

shards = cache / "GBO_published_counts_sample"
studies, samples = Counter(), Counter()
keys, publisher_rows = set(), set()
features = None
total_umi = 0
for path in sorted(shards.glob("*.h5ad")):
    meta = json.loads(path.with_suffix(".json").read_text())
    study, batch = meta["study"], meta["batch"]
    assert meta["source_layer"] == "layers/counts" and digest(path) == meta["sha256"]
    with h5py.File(path) as h:
        obs = h["obs"]
        def strings(name):
            col = obs[name]
            return (col.asstr()[:] if isinstance(col, h5py.Dataset)
                    else col["categories"].asstr()[:][col["codes"][:]])

        cert_rows = obs["publisher_row"][:].tolist()
        assert len(set(cert_rows)) == len(cert_rows) and not publisher_rows.intersection(cert_rows)
        assert cert_rows == meta["publisher_rows"]
        publisher_rows.update(cert_rows)
        assert set(strings("study")) == {study} and set(strings("batch_category")) == {batch}
        local = {(study, batch, k) for k in strings("cell_id")}
        assert len(local) == len(cert_rows) and not keys.intersection(local)
        keys.update(local)
        assert all(strings("predictions"))
        var = h["var/_index"].asstr()[:].tolist()
        assert len(set(var)) == 5100 and (features is None or features == var)
        features = var
        x = h["X"]
        assert tuple(x.attrs["shape"]) == tuple(meta["matrix_shape"]) == (len(local), 5100)
        values = x["data"][:]
        assert len(values) == meta["nonzero"]
        assert np.isfinite(values).all() and (values >= 0).all() and np.equal(values, np.floor(values)).all()
        total_umi += int(values.sum(dtype=np.int64))
        studies[study] += 1
        samples.update((study, s) for s in strings("sample_name"))
audit = json.loads((a / "G03/short-run/audit.json").read_text())
assert len(keys) == audit["cells"] == 9115 and len(features) == audit["features"]
assert dict(studies) == audit["observed_batches"] and total_umi == audit["counts_umi"]
print("G03 public input", dict(studies), "unique rows", len(keys), "UMI", total_umi)

comp = tsv(f / "gbo-predictions/input.tsv")
assert not comp.duplicated(["study", "sample_name", "independent_prediction"]).any()
for key, g in comp.groupby(["study", "sample_name"]):
    assert g.denominator.nunique() == 1 and g.n.sum() == g.denominator.iloc[0] == samples[key]
query = {k: v for k, v in samples.items() if k[0] != "GBM-space"}
assert set(query) == set(comp.groupby(["study", "sample_name"]).groups)
tab = comp.pivot_table(index="study", columns="independent_prediction", values="n", aggfunc="sum", fill_value=0)
top = tab.sum().nlargest(5).index.tolist()
print("G03 predictions", "top five", top)
for study, row in tab.iterrows():
    print(study, "n", row.sum(), "leading", row.idxmax(), int(row.max()),
          "displayed", row[top].to_dict(), "Other", row.sum() - row[top].sum())
agreement = tsv(f / "gbo-agreement/input.tsv")
for r in agreement.itertuples():
    assert r.rows == r.published_label_rows == sum(v for (s, _), v in samples.items() if s == r.study)
    assert 0 <= r.exact_prediction_agreement <= r.published_label_rows
    print(r.study, r.exact_prediction_agreement, "/", r.published_label_rows,
          f"{100*r.exact_prediction_agreement/r.published_label_rows:.6f}%")
coverage = tsv(a / "G03/full-key-check/public_key_coverage.tsv")
assert coverage.rows.eq(coverage.distinct_cells).all() and coverage.rows.sum() == 2346252
