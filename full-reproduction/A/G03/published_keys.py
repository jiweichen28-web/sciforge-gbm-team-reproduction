"""Audit publisher full obs and visualize independent short-training predictions."""
import argparse
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
import numpy as np
import pandas as pd


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("predictions", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    src = a.source/"GBO_published_obs.tsv.gz"
    provenance = json.loads((a.source/"GBO_published_obs.provenance.json").read_text())
    with src.open("rb") as f:
        assert hashlib.file_digest(f,"sha256").hexdigest() == provenance["output_sha256"]
    codes = {}
    with ZipFile(a.source/"GBO_publisher_obs_codes.zip") as z:
        for col in ("batch_category","predictions","sample_name","study"):
            codes[col] = pd.Categorical.from_codes(np.load(io.BytesIO(z.read(f"{col}.codes.npy")),
                allow_pickle=False),json.loads(z.read(f"{col}.categories.json")))
    expected = pd.DataFrame(codes)
    published = pd.read_csv(src,sep="\t",keep_default_na=False)
    assert len(published) == len(expected) == provenance["n_rows"]
    for col in expected:
        assert expected[col].astype("str").eq(published[col]).all(),col
    keys = ["study","batch_category","cell_id"]
    assert published.cell_id.ne("").all() and not published.duplicated(keys).any()
    study = published.groupby("study").agg(rows=("cell_id","size"),
                                            distinct_cells=("cell_id","nunique"))
    study.to_csv(a.out/"public_key_coverage.tsv",sep="\t")
    pred = pd.read_csv(a.predictions,sep="\t",index_col=0)
    assert len(pred) == 9115 and pred.publisher_row.is_unique
    joined = pred.join(published.iloc[pred.publisher_row].set_axis(pred.index),rsuffix="_public")
    for col in keys:
        assert joined[col].eq(joined[f"{col}_public"]).all(),col
    assert joined.publisher_prediction.eq(joined.predictions).all()
    joined.to_csv(a.out/"model_public_join.tsv.gz",sep="\t",index=False,
                  compression={"method":"gzip","mtime":0})
    # Only short-run predictions enter the plotted composition.
    groups = ["parse_data","xenium_GFP_data"]
    model = joined[joined.study.isin(groups)]
    detail = model.groupby(["study","sample_name","independent_prediction"]).size().rename("n").reset_index()
    detail["denominator"] = detail.groupby(["study","sample_name"]).n.transform("sum")
    detail.to_csv(a.out/"independent_composition.tsv",sep="\t",index=False)
    counts = pd.crosstab(model.study,model.independent_prediction).reindex(groups)
    shown = counts.sum().sort_values(ascending=False,kind="stable").head(6).index
    reduced = counts[shown].copy()
    reduced["Other"] = counts.sum(axis=1)-reduced.sum(axis=1)
    share = reduced.div(counts.sum(axis=1),axis=0)*100
    assert np.allclose(share.sum(axis=1),100)
    share.to_csv(a.out/"plot_input.tsv",sep="\t")
    arial = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
    font_manager.fontManager.addfont(arial)
    plt.rcParams.update({"font.family":"Arial","font.size":9,"pdf.fonttype":42,
                         "text.color":"#000000","axes.labelcolor":"#000000",
                         "xtick.color":"#000000","ytick.color":"#000000"})
    fig,ax=plt.subplots(figsize=(178/25.4,65/25.4),layout="constrained")
    palette=["#0072B2","#E69F00","#009E73","#CC79A7","#56B4E9","#D55E00","#D4D4D4"]
    base = np.zeros(len(groups))
    for label,color in zip(share.columns,palette,strict=True):
        weights = share[label].to_numpy()
        ax.barh(["Parse","Xenium GFP"],weights,left=base,color=color,label=label,height=.53)
        base+=weights
    ax.set(xlim=(0,100),xlabel="Short-run cell predictions (%)")
    ax.spines[["right","top","left"]].set_visible(False)
    ax.legend(loc="upper center",bbox_to_anchor=(.5,-.28),ncols=3,frameon=False)
    fig.savefig(a.out/"main.pdf",metadata={"CreationDate":None,"ModDate":None})
    fig.savefig(a.out/"main.png",dpi=300)
    plt.close(fig)
    print(f"Verified {len(published)} publisher keys and {len(pred)} short-run rows")


if __name__ == "__main__":
    main()
