"""Build seven-donor coverage and draw a compact Gliosis LIANA dot matrix."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.font_manager import findfont
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "liana-gliosis"
DONORS = ["AT4","AT5","AT6","AT10","AT12","AT14","AT15"]
EDGE = ["source","target","ligand_complex","receptor_complex"]


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def extract():
    receipt = json.loads((BASE/"done.json").read_text())
    assert receipt["donors"] == DONORS and receipt["config_sha"] == sha(BASE/"config.json")
    edges, valid_pair, all_pairs = [], {}, {}
    for donor in DONORS:
        stage = BASE/donor
        done = stage/"done.json"
        assert sha(done) == receipt["receipts"][donor]
        path = stage/"edges.tsv.gz"
        entry = json.loads(done.read_text())
        assert sha(path) == entry["edges_sha"]
        scores = pd.read_csv(path, sep="\t")
        assert scores.donor_id.eq(donor).all() and len(scores)==entry["n_edges"]
        assert scores.magnitude_rank.between(0, 1).all()
        edges.append(scores[[*EDGE,"donor_id","magnitude_rank"]])
        pairs = pd.read_csv(stage/"pairs.tsv", sep="\t")
        all_pairs[donor] = {(r.source,r.target):(r.source_n,r.target_n) for r in pairs.itertuples()}
        pairs = pairs.query("eligible")
        valid_pair[donor] = {(r.source,r.target):(r.source_n,r.target_n) for r in pairs.itertuples()}
    found = pd.concat(edges, ignore_index=True)
    assert not found.duplicated([*EDGE,"donor_id"]).any()
    support = found.groupby(EDGE).magnitude_rank.agg(supported="size", median_rank="median").reset_index()
    support["pair_eligible"] = [sum((r.source,r.target) in valid_pair[d] for d in DONORS) for r in support.itertuples()]
    assert support.supported.le(support.pair_eligible).all()
    support = support.sort_values(["median_rank",*EDGE])
    selection = []
    conditions = [
        ("all_seven",support.supported.eq(7),2),
        ("eligible_missing",support.pair_eligible.eq(7)&support.supported.between(4,6),1),
        ("pair_ineligible",support.pair_eligible.between(4,6)&support.supported.eq(support.pair_eligible),1),
    ]
    for label, cond, size in conditions:
        chosen = support.loc[cond].head(size).copy()
        assert len(chosen)==size, label
        selection.append(chosen.assign(selection=label))
    chosen = pd.concat(selection,ignore_index=True)
    chosen["edge_id"] = np.arange(1,len(chosen)+1)
    expanded = chosen.merge(pd.DataFrame({"donor_id":DONORS}),how="cross")
    merged = expanded.merge(found,on=[*EDGE,"donor_id"],how="left",validate="one_to_one")
    counts = [all_pairs[r.donor_id].get((r.source,r.target)) for r in merged.itertuples()]
    merged["source_cells"] = [x[0] if x else pd.NA for x in counts]
    merged["target_cells"] = [x[1] if x else pd.NA for x in counts]
    merged["call"] = np.where(merged.magnitude_rank.notna(),"emitted",
                              np.where(merged.source_cells.ge(5)&merged.target_cells.ge(5),"eligible_no_edge","pair_ineligible"))
    merged.to_csv(HERE/"plot_input.tsv",sep="\t",index=False)
    support.to_csv(HERE/"cross_donor_support.tsv.gz",sep="\t",index=False,
                   compression={"method":"gzip","mtime":0})
    inputs=[BASE/"done.json",BASE/"config.json",BASE/"resource.tsv",
            *[BASE/d/name for d in DONORS for name in ["done.json","edges.tsv.gz","pairs.tsv"]]]
    (HERE/"sources.sha256").write_text("".join(f"{sha(p)}  {p.relative_to(HERE.parents[2])}\n" for p in inputs))


def plot():
    data = pd.read_csv(HERE/"plot_input.tsv",sep="\t")
    assert len(data)==28 and set(data.donor_id)==set(DONORS)
    print("Arial:",findfont("Arial",fallback_to_default=False))
    plt.rcParams.update({"font.family":["Arial"],"font.size":8.5,"text.color":"black",
                         "axes.labelcolor":"black","xtick.color":"black","ytick.color":"black",
                         "axes.linewidth":.55,"svg.fonttype":"none","svg.hashsalt":"GBM-C-CCC-draft"})
    fig, ax = plt.subplots(figsize=(183/25.4,94/25.4))
    fig.subplots_adjust(left=.34,right=.88,top=.92,bottom=.29)
    x=data.donor_id.map(dict(zip(DONORS,range(7))))
    show=data.call.eq("emitted")
    # Log transform of rank score aids visibility. Exact rank zero is a separate symbol.
    pos=show & data.magnitude_rank.gt(0)
    z=-np.log10(data.loc[pos,"magnitude_rank"])
    hi=max(1,np.ceil(z.max()))
    m=ax.scatter(x[pos],data.loc[pos,"edge_id"],c=z,s=39,cmap="viridis",vmin=0,vmax=hi,
                 linewidth=.4,edgecolor="#222222")
    for condition, marker, color in [("eligible_no_edge","x","#666666"),("pair_ineligible","_","#666666")]:
        sel=data.call.eq(condition)
        ax.scatter(x[sel],data.loc[sel,"edge_id"],s=27,marker=marker,color=color,linewidth=.9)
    zero=show & data.magnitude_rank.eq(0)
    ax.scatter(x[zero],data.loc[zero,"edge_id"],s=35,marker="D",color="#000000")
    carriers=data.drop_duplicates("edge_id")
    labels=[f"{r.ligand_complex} : {r.receptor_complex}\n{r.source} > {r.target}" for r in carriers.itertuples()]
    ax.set_xticks(range(7), DONORS)
    ax.set_yticks(carriers.edge_id,labels)
    ax.set_xlim(-.5,6.5)
    ax.set_ylim(4.45,.55)
    ax.set_xlabel("Donor")
    ax.spines[["top","right","left"]].set_visible(False)
    ax.tick_params(axis="y",length=0,pad=8)
    ax.tick_params(axis="x",length=2,width=.5)
    color=fig.colorbar(m,ax=ax,fraction=.07,pad=.09)
    color.solids.set_rasterized(False)
    color.set_label("-log10(magnitude rank)")
    handles=[Line2D([],[],marker=k,linestyle="",color=c,label=label,markersize=5) for k,c,label in
             [("x","#666666","Eligible pair, edge absent"),("_","#666666","Cell pair ineligible")]]
    if zero.any():
        handles.append(Line2D([],[],marker="D",linestyle="",color="black",label="Exact rank zero",markersize=5))
    fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.59,.07),ncols=len(handles),frameon=False)
    svg=HERE/"main.svg"
    fig.savefig(svg,metadata={"Date":None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines())+"\n")
    fig.savefig(HERE/"main.png",dpi=300)
    plt.close(fig)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extract",action="store_true")
    if parser.parse_args().extract:
        extract()
    plot()
