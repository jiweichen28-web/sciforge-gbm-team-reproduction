"""Draw only the revised T01/T02 plate and emit the T01 lookup tables."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd

D = Path(__file__).resolve().parent
V1 = D.parent / "figures-v1"
sys.path.insert(0,str(V1))
import plot as base
from plot import K, PALE, Line2D, colorbar, plt, read, save

def temporal():
    site=read(V1/"t01_unique_nuclear_site.tsv")
    paired=site.pivot(index=["patient","Patient_Clone","site_id","high_diversity_within_public_subset"],
                 columns="state",values="median").dropna().reset_index()
    paired["delta"]=paired.gliosis_hypoxia-paired.developmental
    published=read(K/"T01_portal_key_audit.tsv.gz")
    counts=pd.crosstab(published.Patient_Clone,published.cell_class_no_prolif)
    freq=counts.div(counts.sum(axis=1),axis=0)
    entropy=-(freq*np.log(freq.where(freq.gt(0)))).sum(axis=1)
    high=entropy.gt(entropy.median())
    assert published.Patient_Clone.map(high).eq(published.high_diversity_within_public_subset).all()
    nuclear_counts=site.pivot(index=["patient","Patient_Clone","site_id","high_diversity_within_public_subset"],
                              columns="state",values="n").add_suffix("_n").reset_index()
    paired=paired.merge(nuclear_counts,validate="one_to_one")
    paired=paired.astype({"developmental_n":int,"gliosis_hypoxia_n":int})
    paired["shannon_nats"]=paired.Patient_Clone.map(entropy)
    paired["shannon_median_nats"]=entropy.median()
    negatives=paired.loc[paired.delta.lt(0)].sort_values(["patient","site_id"])
    assert len(paired)==90 and paired.delta.gt(0).sum()==87 and len(negatives)==3
    support=paired.assign(later=paired.delta.gt(0)).groupby("high_diversity_within_public_subset").later
    assert support.agg(["sum","size"]).values.tolist()==[[59,61],[28,29]]
    negatives.to_csv(base.OUTPUT/"t01-exception-keys.tsv",sep="\t",index=False)
    pd.DataFrame({"published_rows":counts.sum(axis=1),"shannon_nats":entropy,
                  "threshold_nats":entropy.median(),"high_diversity":high}).to_csv(
        base.OUTPUT/"t01-clone-diversity.tsv",sep="\t")
    q=read(K/"T02_pathology.tsv")
    assert q.section.unique().tolist()==["AT15-BRA-4-FO-C2-S27"] and q.valid_points.max()==4244
    short={"Pseudopalisading cells around necrosis":"Pseudopalisade",
           "Infiltrating tumor (grey matter)":"Grey matter infiltrating",
           "Leading edge (grey matter)":"Grey matter edge"}
    image=q.pivot(index="region",columns="module",values="spearman")
    image=image[[f"Module {i}" for i in range(17)]]
    fig,(a,ax)=plt.subplots(2,1,figsize=(183/25.4,124/25.4),layout="constrained",gridspec_kw={"height_ratios":[.9,1.2]})
    annotations={
        ("at15_3","AT15-BRA-4-FO-D2"):(.53,-.105),
        ("at5_2","AT5-BRA-5-FO-1"):(2.13,-.151),
        ("at5_2","AT5-BRA-5-FO-4"):(2.28,-.057),
    }
    assert set(annotations)==set(zip(negatives.Patient_Clone,negatives.site_id))
    for i,(patient,g) in enumerate(paired.groupby("patient")):
        jitter=np.linspace(-.26,.26,len(g))
        g=g.sort_values("delta")
        a.scatter(i+jitter,g.delta,s=12,c=np.where(g.high_diversity_within_public_subset,PALE,"#999999"),linewidth=0)
        for x,row in zip(i+jitter,g.itertuples(index=False)):
            if row.delta<0:
                label=f"{row.Patient_Clone} / FO-{row.site_id.split('-FO-')[1]}"
                a.annotate(label,(x,row.delta),xytext=annotations[(row.Patient_Clone,row.site_id)],
                           arrowprops={"arrowstyle":"-","color":"#555555","lw":.55},
                           ha="left",va="center")
    a.set_ylim(bottom=-.19)
    a.axhline(0,c="#666666",lw=.55)
    a.set(title="Matched clone and sampling site",xticks=range(paired.patient.nunique()),
          xticklabels=sorted(paired.patient.unique()),ylabel="Median latent-time difference")
    a.legend([Line2D([],[],marker="o",linestyle="",color=c) for c in [PALE,"#999999"]],
             ["High diversity in this subset","Other"],frameon=False,loc="upper right")
    a.spines[["right","top"]].set_visible(False)
    im=ax.pcolormesh(image.to_numpy(),vmin=-.5,vmax=.5,cmap="RdBu_r")
    ax.invert_yaxis()
    ax.set(title="AT15 C2-S27 published modules",xlabel="Module",xticks=np.arange(17)+.5,
       xticklabels=range(17),yticks=np.arange(len(image))+.5,yticklabels=[short.get(i,i) for i in image.index])
    colorbar(fig,im,ax,"Spearman rho")
    save(fig,"latent-time")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=D)
    base.OUTPUT=parser.parse_args().output
    base.OUTPUT.mkdir(parents=True, exist_ok=True)
    print(base.findfont("Arial",fallback_to_default=False))
    plt.rcParams.update({"font.family":"Arial","font.size":8.5,"axes.titlesize":8.5,"text.color":"black",
                         "axes.labelcolor":"black","xtick.color":"black","ytick.color":"black",
                         "axes.linewidth":.55,"pdf.fonttype":42,"svg.fonttype":"none","svg.hashsalt":"GBM-C-figures-v1"})
    temporal()
