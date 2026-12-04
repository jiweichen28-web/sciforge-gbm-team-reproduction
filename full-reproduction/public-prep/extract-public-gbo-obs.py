"""Export published GBO observation fields as a neutral input table."""
import csv
from hashlib import file_digest
import gzip
import io
import json
import os
from pathlib import Path
import runpy

import h5py
import numpy as np

RangeSource = runpy.run_path(str(Path(__file__).with_name("h5-remote-source.py")))["RangeSource"]
ROOT = Path(os.environ.get("GBM_PUBLIC_CACHE", "data/cache/public_sources"))
URL = "https://www.gbmspace.org/download/supplementary/EDFig9b_atlas_GBO_integrated.h5ad"
LENGTH = 40_815_560_940


def read_values(item, start, stop):
    if isinstance(item, h5py.Group):
        categories = item["categories"].asstr()[:]
        codes = item["codes"][start:stop]
        return np.where(codes < 0, "", categories[np.maximum(0, codes)])
    if h5py.check_string_dtype(item.dtype):
        return item.asstr()[start:stop]
    return item[start:stop]


def main():
    output = ROOT / "GBO_published_obs.tsv.gz"
    temporary = output.with_suffix(".tmp")
    with RangeSource(URL, LENGTH, ROOT / "gbo-ranges") as remote, h5py.File(remote, "r") as h5:
        group = h5["obs"]
        fields = ["batch_category", "cell_id", "predictions", "sample_name", "study"]
        id_field = group["cell_id"]
        nrows = len(id_field["codes"] if isinstance(id_field, h5py.Group) else id_field)
        categorical = {}
        for field in fields:
            item = group[field]
            if isinstance(item, h5py.Group):
                categorical[field] = item["categories"].asstr()[:]
            print(field, type(item).__name__, flush=True)
        print("rows", nrows, flush=True)
        with gzip.GzipFile(filename=temporary, mode="wb", mtime=0) as binary:
            with io.TextIOWrapper(binary, encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
                writer.writerow(fields)
                for start in range(0, nrows, 20000):
                    stop = min(nrows, start + 20000)
                    values = []
                    for field in fields:
                        item = group[field]
                        if field in categorical:
                            codes = item["codes"][start:stop]
                            values.append(np.where(codes < 0, "", categorical[field][np.maximum(0, codes)]))
                        else:
                            values.append(read_values(item, start, stop))
                    writer.writerows(zip(*values))
                    if start % 200000 == 0:
                        print("read rows", stop, flush=True)
    temporary.replace(output)
    with output.open("rb") as stream:
        digest = file_digest(stream, "sha256").hexdigest()
    (ROOT / "GBO_published_obs.provenance.json").write_text(json.dumps({
        "url": URL, "remote_bytes": LENGTH, "n_rows": nrows, "fields": fields,
        "output_sha256": digest, "transform": "categorical decode, retain publisher row order",
    }, indent=2) + "\n")
    print(digest, output, flush=True)


if __name__ == "__main__":
    main()
