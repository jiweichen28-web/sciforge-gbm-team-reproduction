"""Analyze landed ZIPs only after matching their publisher transfer receipts."""
import json
import sys
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import zarr
from anndata.io import read_elem, sparse_dataset

from run_gbo import HERE, GENES, digest, files, geometry, summarize

INPUT = Path("data/cache/public_sources/xenium-gbo-tables")
catalog = {r["Specimen"].upper(): r for r in files()}

for receipt in sorted(INPUT.glob("*.json")):
    archive = receipt.with_suffix(".zip")
    if not archive.is_file():
        continue
    meta = json.loads(receipt.read_text())
    section = meta["specimen"].upper()
    if section not in catalog:
        raise ValueError(f"Unknown specimen {section}")
    record = catalog[section]
    assert meta["source_url"].endswith(record["path"])
    assert int(meta["source_bytes"]) == int(record["Size"])
    expected = meta["transport_sha256"]
    assert digest(archive) == expected
    stage = HERE / "verified-sections" / section
    stage.mkdir(parents=True, exist_ok=True)
    done = stage / "done.json"
    result = stage / "cells.tsv.gz"
    if done.exists() and result.exists():
        prior = json.loads(done.read_text())
        if prior["zip_sha"] == expected and prior["cells_sha"] == digest(result):
            print("Verified resume", section, flush=True)
            continue
    with ZipFile(archive) as check:
        got = {(x.filename, f"{x.CRC:08x}", x.file_size) for x in check.infolist() if not x.is_dir()}
        assert got == {tuple(row) for row in meta["member_path_crc32_bytes"]}
        assert check.testzip() is None
    counts = meta["scope"] == "counts-and-geometry"
    with zarr.storage.ZipStore(archive, mode="r") as store:
        table = zarr.open_group(store=store, mode="r")
        frame = read_elem(table["obs"])
        assert frame.cell_id.is_unique
        if counts:
            var = read_elem(table["var"])
            cols = np.array([var.index.get_loc(g) for g in GENES])
            order = np.argsort(cols)
            x = sparse_dataset(table["X"])[:,cols[order]].toarray()
            assert np.all(np.isfinite(x) & (x>=0) & (x==np.floor(x)))
            for i,j in enumerate(order):
                frame[GENES[j]] = x[:,i]
    frame = geometry(frame)
    summarize(frame, stage, counts)
    columns = ["cell_id","ID","engrafted","predictions","x_centroid","y_centroid",
         *[c for c in frame if c.startswith(("distance_","radial_rank_","scaled_"))],*(GENES if counts else [])]
    frame[columns].to_csv(result,sep="\t",index=False)
    temp = done.with_suffix(".tmp")
    temp.write_text(json.dumps(dict(specimen=section, archive=archive.name, source_url=meta["source_url"],
        zip_sha=expected, crc_members=len(got), cells=len(frame), cells_sha=digest(result), e25=counts),indent=2)+"\n")
    temp.replace(done)
    print("Completed",section,counts,len(frame),flush=True)

# Expected denominator includes all 40 catalogued specimens, including absent ZIPs.
import csv
with (HERE/"verified-roster.tmp").open("w") as stream:
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(["specimen","expected_counts","status","zip_sha256","cells"])
    for specimen, record in sorted(catalog.items()):
        expected_counts = "E25" in record["Biosample"]
        md_path = HERE/"verified-sections"/specimen/"done.json"
        if md_path.is_file():
            md = json.loads(md_path.read_text())
            writer.writerow([specimen,expected_counts,"verified",md["zip_sha"],md["cells"]])
        else:
            writer.writerow([specimen,expected_counts,"pending","NA","NA"])
(HERE/"verified-roster.tmp").replace(HERE/"verified-roster.tsv")
