"""Freeze publisher-defined categorical codes without touching the count matrix."""
import hashlib
import json
import os
from pathlib import Path
import runpy
from zipfile import ZipFile, ZIP_DEFLATED

import h5py
import numpy as np

RangeSource = runpy.run_path(str(Path(__file__).with_name("h5-remote-source.py")))["RangeSource"]
root = Path(os.environ.get("GBM_PUBLIC_CACHE", "data/cache/public_sources"))
url = "https://www.gbmspace.org/download/supplementary/EDFig9b_atlas_GBO_integrated.h5ad"
size = 40_815_560_940
out = root / "GBO_publisher_obs_codes.zip"
tmp = out.with_suffix(".tmp")
with RangeSource(url, size, root / "gbo-ranges") as source, h5py.File(source, "r") as h5:
    with ZipFile(tmp, mode="w", compression=ZIP_DEFLATED) as archive:
        for field in ("study", "batch_category", "sample_name", "predictions"):
            node = h5["obs"][field]
            cats = node["categories"].asstr()[:].tolist()
            codes = node["codes"][:]
            archive.writestr(field+".categories.json", json.dumps(cats, ensure_ascii=False))
            with archive.open(field+".codes.npy", mode="w", force_zip64=True) as stream:
                np.save(stream, codes, allow_pickle=False)
            print(field, len(codes), len(cats), flush=True)
        archive.writestr("provenance.json", json.dumps({
            "url": url, "bytes": size, "representation": "publisher categories and integer codes, unchanged row order",
        }, indent=2))
tmp.replace(out)
with out.open("rb") as f:
    print("sha256",hashlib.file_digest(f,"sha256").hexdigest(),flush=True)
