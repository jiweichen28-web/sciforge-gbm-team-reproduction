"""Audit the Visium feature projection and the regenerated scVI integer input."""
import hashlib
import json
from pathlib import Path
import re

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
source = HERE.parent/"special/public-selected/anndata_selected/AT10-BRA-5-FO-1_2.h5ad"
target = HERE/"public_counts.h5ad"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


log = (HERE/"error.log").read_text()
old = [match.group(0) for match in re.finditer(
    r'Traceback \(most recent call last\):(?:(?!Traceback)[\s\S])*?AssertionError',log)
       if 'spots=ad.AnnData(blocks(source["X"],np.arange(len(obs)))' in match.group(0)]
assert old, "No matching pre-fix failure in the original run log"
with h5py.File(source) as h:
    tag = h["var/feature_types"]
    names = tag["categories"].asstr()[:]
    gene = names[tag["codes"][:]] == "Gene Expression"
    x = h["X"]
    counts = dict(gene_nonzero=0, other_nonzero=0, gene_fractional=0, other_fractional=0)
    for start in range(0, len(x["data"]), 1_000_000):
        end = start + 1_000_000
        val = x["data"][start:end]
        choose = gene[x["indices"][start:end]]
        fraction = val != np.floor(val)
        counts["gene_nonzero"] += int(choose.sum())
        counts["other_nonzero"] += int((~choose).sum())
        counts["gene_fractional"] += int((choose & fraction).sum())
        counts["other_fractional"] += int((~choose & fraction).sum())
        assert np.isfinite(val[choose]).all() and (val[choose]>=0).all()
    assert counts["gene_fractional"] == 0 < counts["other_fractional"]
    original = set(h["obs/_index"].asstr()[:])
with h5py.File(target) as h:
    obs = h["obs"]
    index = obs[obs.attrs["_index"]]
    if isinstance(index, h5py.Group):
        assert not index["mask"][:].any()
        index = index["values"]
    keys = index.asstr()[:]
    tag = obs["source"]
    sources = tag["categories"].asstr()[:][tag["codes"][:]]
    spots = keys[sources=="visium"]
    assert len(set(keys)) == len(keys) and set(spots) <= original
    x = h["X"]
    for start in range(0, len(x["data"]), 1_000_000):
        val = x["data"][start:start+1_000_000]
        assert np.isfinite(val).all() and (val>=0).all() and (val==np.floor(val)).all()
    shape = list(map(int,x.attrs["shape"]))
    n_rna = int((sources=="scRNA").sum())
assert (len(spots),n_rna,shape) == (3885,3638,[7523,21623])
before = dict(outcome="failed", reason="mixed-feature integer check", log_sha256=sha(HERE/"error.log"),
              traceback=old[-1], source_sha256=sha(source), **counts)
after = dict(outcome="passed", rule="project Gene Expression then validate sparse data",
             source_sha256=before["source_sha256"], rebuilt_sha256=sha(target),
             source_spot_keys=len(original), matched_retained_spot_keys=len(spots),
             retained_nuclei=n_rna, shape=shape)
for name, row in [("K04-before.json",before),("K04-after.json",after)]:
    (HERE/name).write_text(json.dumps(row,indent=2)+"\n")
print(json.dumps({"before":counts, "after":after},indent=2))
