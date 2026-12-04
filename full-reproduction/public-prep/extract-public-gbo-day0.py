"""Read the published Parse baseline cell keys and observation fields."""
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import runpy

import h5py
import numpy as np

shared = runpy.run_path(str(Path(__file__).with_name("extract-public-gbo-obs.py")))
root = shared["ROOT"]
fields = ("study", "batch_category", "sample_name", "predictions", "cell_id")
out = root / "GBO_published_Parse_day0.obs.tsv.gz"
part = out.with_suffix(".tmp")

remote = shared["RangeSource"](shared["URL"], shared["LENGTH"], root / "gbo-ranges")
with remote, h5py.File(remote, "r") as h5:
    obs = h5["obs"]
    study = obs["study"]["categories"].asstr()[:]
    samples = obs["sample_name"]["categories"].asstr()[:]
    mask = np.isin(obs["study/codes"][:], np.flatnonzero(study == "parse_data"))
    allowed = np.flatnonzero([any(word in s.lower() for word in ("baseline", "baseine")) for s in samples])
    mask &= np.isin(obs["sample_name/codes"][:], allowed)
    rows = np.flatnonzero(mask)
    if len(rows) == 0:
        raise ValueError("No public Parse baseline rows found.")
    left, right = int(rows[0]), int(rows[-1])+1
    print(f"Reading {len(rows)} baseline rows over the interval [{left}, {right})", flush=True)
    with gzip.GzipFile(filename=part, mode="wb", mtime=0) as binary:
        with io.TextIOWrapper(binary, encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream,delimiter="\t",lineterminator="\n")
            writer.writerow(["publisher_row", *fields])
            for start in range(left, right, 8000):
                stop = min(start+8000, right)
                selected = rows[(rows >= start) & (rows < stop)]
                if not len(selected):
                    continue
                columns = [shared["read_values"](obs[field], start, stop)[selected-start] for field in fields]
                writer.writerows(zip(selected, *columns))
part.replace(out)
with out.open("rb") as file:
    sha = hashlib.file_digest(file, "sha256").hexdigest()
(root / "GBO_published_Parse_day0.provenance.json").write_text(json.dumps({
    "url": shared["URL"], "remote_bytes": shared["LENGTH"], "count": len(rows),
    "selection": "published study=parse_data; sample_name baseline or source spelling baseine",
    "fields": fields, "sha256": sha,
}, indent=2) + "\n")
print(sha, flush=True)
