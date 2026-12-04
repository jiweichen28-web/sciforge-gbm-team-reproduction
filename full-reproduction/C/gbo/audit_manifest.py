"""Bind completed per-section outputs to the final public table manifest."""
import hashlib
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
PUBLIC = Path("data/cache/public_sources/xenium-gbo-tables")
MANIFEST = PUBLIC / "manifest.tsv"


def sha(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


manifest = pd.read_csv(MANIFEST, sep="\t", dtype={"day": str})
assert len(manifest) == 40 and manifest.specimen.is_unique
assert manifest.scope.eq("counts-and-geometry").sum() == 16
rows, markers = [], []
for row in manifest.itertuples(index=False):
    archive = PUBLIC / row.file
    meta = json.loads(archive.with_suffix(".json").read_text())
    out = HERE / "verified-sections" / row.specimen.upper()
    receipt = json.loads((out / "done.json").read_text())
    assert row.sha256 == meta["transport_sha256"] == receipt["zip_sha"] == sha(archive)
    assert row.source_table == meta["source_table"] and row.source_url == meta["source_url"] == receipt["source_url"]
    assert row.members == receipt["crc_members"] == len(meta["member_path_crc32_bytes"])
    assert sha(out / "cells.tsv.gz") == receipt["cells_sha"]
    geometry_path = out / "composition_and_radial.tsv"
    geometry = pd.read_csv(geometry_path, sep="\t")
    assert geometry.cells.sum() == receipt["cells"]
    n_radial = int(geometry.n_distance.sum())
    assert 0 < n_radial <= receipt["cells"]
    marker_sha = "NA"
    if row.scope == "counts-and-geometry":
        assert receipt["e25"]
        marker_path = out / "marker_radial.tsv"
        values = pd.read_csv(marker_path, sep="\t")
        assert set(values.gene) == {"OLIG1", "AQP4", "HILPDA", "SERPINE1"}
        assert values.positive_cells.le(values.cells).all()
        markers.append(values.assign(specimen=row.specimen, day=row.day))
        marker_sha = sha(marker_path)
    else:
        assert not receipt["e25"]
    rows.append((row.specimen, row.biosample, row.day, row.scope, receipt["cells"], n_radial,
                 row.sha256, row.members, receipt["cells_sha"], sha(geometry_path), marker_sha))
audit = pd.DataFrame(rows, columns=["specimen","biosample","day","scope","cells","radial_cells","zip_sha256",
                                   "members","cell_output_sha256","geometry_summary_sha256","marker_summary_sha256"])
audit.to_csv(HERE/"G04_G05_manifest_verification.tsv", sep="\t", index=False)
pd.concat(markers, ignore_index=True).to_csv(HERE/"G05_marker_radial_all.tsv", sep="\t", index=False, na_rep="NA")
(HERE/"manifest.sha256").write_text(f"{sha(MANIFEST)}  {MANIFEST}\n")
print(audit.groupby(["scope","biosample","day"]).agg(sections=("specimen","size"),
        cells=("cells","sum"), radial_cells=("radial_cells","sum")).to_string())
print("Total cells and geometry denominators",audit.cells.sum(),audit.radial_cells.sum())
