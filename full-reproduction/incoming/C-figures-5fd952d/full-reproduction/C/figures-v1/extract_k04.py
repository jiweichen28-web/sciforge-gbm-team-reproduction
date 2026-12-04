"""Read coordinates for the exact 3,885 predicted spot keys, with no coordinate inference."""
from pathlib import Path
import h5py
import pandas as pd

D=Path(__file__).resolve().parent
path=D.parent/"special/public-selected/anndata_selected/AT10-BRA-5-FO-1_2.h5ad"
with h5py.File(path) as h:
    coords=pd.DataFrame(dict(spot_id=h["obs/_index"].asstr()[:], array_row=h["obs/array_row"][:],
                             array_col=h["obs/array_col"][:]))
scores=pd.read_csv(D.parent/"spacetree/spot_predictions.tsv",sep="\t")
m=scores[["spot_id"]].merge(coords,on="spot_id",how="left",validate="one_to_one")
assert len(m)==3885 and m.notna().all().all()
m.to_csv(D/"k04_coordinates.tsv",sep="\t",index=False)
