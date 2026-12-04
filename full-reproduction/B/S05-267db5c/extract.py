"""Extract published estimates and geometry directly from the four portal H5AD files."""
import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

SECTIONS = tuple(f"AT14-BRA-4-FO-{site}_{rep}" for site in (2, 4) for rep in (1, 2))


def main(source, out):
    out.mkdir(parents=True, exist_ok=True)
    for section in SECTIONS:
        obj = ad.read_h5ad(source / f"{section}.h5ad", backed="r")
        try:
            obs = obj.obs.loc[obj.obs.in_tissue.eq(1)]
            assert obs.sample_name.eq(section).all() and obs.index.is_unique
            spatial_key, = obj.uns["spatial"]
            assert spatial_key == section
            xy = obj.obsm["spatial"][obj.obs.in_tissue.eq(1).to_numpy()]
            assert np.isfinite(xy).all()
            fields = obs[["sample", "array_row", "array_col"]].copy().rename_axis("spot_id")
            fields.insert(0, "portal_section", section)
            fields.insert(0, "file", section + ".h5ad")
            fields[["x_px", "y_px"]] = xy
            fields["spot_diameter_px"] = obj.uns["spatial"][section]["scalefactors"]["spot_diameter_fullres"]
            assert fields.spot_diameter_px.gt(0).all()
            matrix = obj.X.to_memory()[obj.obs.in_tissue.eq(1).to_numpy()]
            for kind, prefix in (("Cell state abundances", "state:"), ("Histopath annotation overlap", "region:")):
                cols = obj.var.feature_types.eq(kind).to_numpy()
                names = obj.var_names[cols]
                assert names.is_unique
                values = matrix[:, cols]
                frame = pd.DataFrame(values.toarray(), index=fields.index, columns=[prefix+n for n in names])
                fields = pd.concat([fields, frame], axis=1)
            fields.reset_index().to_csv(out / f"{section}.tsv.gz", sep="\t", index=False,
                                       compression={"method": "gzip", "mtime": 0}, na_rep="NA")
        finally:
            obj.file.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    main(**vars(parser.parse_args()))
