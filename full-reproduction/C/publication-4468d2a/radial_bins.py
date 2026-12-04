"""Read verified E25 cell extracts and aggregate raw UMI detection by radial bin."""
from hashlib import file_digest
from pathlib import Path

import numpy as np
import pandas as pd

GBO = Path(__file__).resolve().parent.parent / "gbo"
GENES = ["HILPDA", "OLIG1"]
RANK = "radial_rank_0.05"
KEYS = ["specimen", "day", "organoid"]


def radial_bins():
    manifest = pd.read_csv(GBO / "G04_G05_manifest_verification.tsv", sep="\t")
    roster = manifest.query("scope == 'counts-and-geometry' and biosample == 'AT410-E25'")
    assert roster.specimen.is_unique and roster.groupby("day").size().to_dict() == {7: 8, 14: 8}
    cells = []
    for row in roster.itertuples():
        src = GBO / "verified-sections" / row.specimen / "cells.tsv.gz"
        with src.open("rb") as handle:
            assert file_digest(handle, "sha256").hexdigest() == row.cell_output_sha256, src
        fields = ["cell_id", "ID", "engrafted", "x_centroid", "y_centroid", "distance_0.05", RANK, *GENES]
        raw = pd.read_csv(src, sep="\t", usecols=fields, dtype={"engrafted": "boolean"})
        assert len(raw) == row.cells and raw.cell_id.is_unique and raw.cell_id.notna().all()
        d = raw.loc[raw.engrafted.eq(True) & raw[RANK].notna()].copy()
        assert d.ID.notna().all() and d[RANK].gt(0).all() and d[RANK].le(1).all()
        assert np.isfinite(d[GENES]).all().all() and d[GENES].ge(0).all().all()
        assert d[GENES].eq(d[GENES].round()).all().all()
        d[GENES] = d[GENES].astype(int)
        # Fixed-width rank intervals (0, .2], (.2, .4], ..., (.8, 1].
        d["radial_bin"] = np.searchsorted([.2, .4, .6, .8, 1.], d[RANK], side="left") + 1
        cells.append(d.rename(columns={"ID": "organoid"}).assign(specimen=row.specimen, day=row.day))
    keyed = pd.concat(cells, ignore_index=True).sort_values(["specimen", "organoid", "cell_id"])
    long = keyed.melt(id_vars=[*KEYS, "radial_bin"], value_vars=GENES,
                      var_name="gene", value_name="umi").assign(detected=lambda x: x.umi.gt(0))

    def aggregate(keys):
        return long.groupby(keys, as_index=False).agg(
            n_cells=("umi", "size"), positive_cells=("detected", "sum"), total_umi=("umi", "sum"))

    anchor = pd.read_csv(GBO / "G05_marker_radial_all.tsv", sep="\t").query(
        "hull_ratio == .05 and umi_upper_quantile == 1 and gene in @GENES and cells > 0")
    group_keys = [*KEYS, "gene"]
    check = aggregate(group_keys).merge(anchor, on=group_keys, how="outer",
                                        validate="one_to_one", indicator=True)
    assert check["_merge"].eq("both").all()
    assert check.n_cells.eq(check.cells).all() and check.positive_cells_x.eq(check.positive_cells_y).all()
    group_keys += ["radial_bin"]
    # Include empty organoid bins explicitly so a zero denominator remains distinguishable.
    grid = long[KEYS + ["gene"]].drop_duplicates().merge(
        pd.DataFrame({"radial_bin": range(1, 6)}), how="cross")
    by_organoid = grid.merge(aggregate(group_keys), on=group_keys, how="left", validate="one_to_one")
    for col in ["n_cells", "positive_cells", "total_umi"]:
        by_organoid[col] = by_organoid[col].fillna(0).astype(int)
    pooled = aggregate(["day", "gene", "radial_bin"])
    assert len(pooled) == 20
    support = long.groupby(["day", "gene", "radial_bin"]).specimen.nunique()
    pooled = pooled.join(support.rename("n_sections"), on=["day", "gene", "radial_bin"])
    for frame in (pooled, by_organoid):
        frame["rank_lower_exclusive"] = (frame.radial_bin - 1) / 5
        frame["rank_upper_inclusive"] = frame.radial_bin / 5
        n = frame.n_cells.where(frame.n_cells.gt(0))
        frame["positive_percent"] = 100 * frame.positive_cells / n
        frame["umi_per_cell"] = frame.total_umi / n
    assert pooled.n_cells.sum() == by_organoid.n_cells.sum() == 2 * len(keyed)
    return pooled, by_organoid.sort_values(group_keys), keyed
