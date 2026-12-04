"""Draw the G04–G05, K03–K05 and T01–T02 figure set from frozen outputs."""
from pathlib import Path
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import findfont
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

D = Path(__file__).resolve().parent
C = D.parent
K = C/"special"
COLORS = dict(zip(["0","1","2","3","4","5","6","diploid"],
                  ["#0072B2","#E69F00","#009E73","#CC79A7","#D55E00","#56B4E9","#A18B35","#777777"]))
PALE, DARK = "#0072B2", "#D55E00"


def read(path):
    return pd.read_csv(path, sep="\t")


def save(fig,name):
    svg=OUTPUT/f"{name}.svg"
    fig.savefig(svg,metadata={"Date":None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines())+"\n")
    fig.savefig(OUTPUT/f"{name}.pdf",metadata={"CreationDate":None})
    fig.savefig(OUTPUT/f"{name}.png",dpi=300)
    plt.close(fig)


def colorbar(fig, artist, ax, label):
    bar=fig.colorbar(artist,ax=ax,label=label,shrink=.85)
    bar.solids.set_rasterized(False)


def outlines():
    a=read(D/"gbo_outline_input.tsv.gz")
    assert a.specimen.nunique()==40
    fig, axes=plt.subplots(8,5,figsize=(183/25.4,198/25.4),layout="constrained")
    for ax,(name,frame) in zip(axes.flat,a.groupby("specimen")):
        for (_,ratio),r in frame.groupby(["organoid","ratio"]):
            ax.plot(r.x,r.y,lw=.55,color=PALE if ratio==.05 else DARK,alpha=.8)
        ax.set_title(name.split("-ORG-")[1].rsplit("-",1)[0],pad=1.5)
        ax.set_aspect("equal"); ax.set_axis_off()
    fig.legend([Line2D([],[],color=PALE),Line2D([],[],color=DARK)],["Hull ratio 0.05","Hull ratio 0.15"],
               loc="outside lower center",frameon=False,ncols=2)
    save(fig,"gbo-outlines")


def section_points(ax,frame,label,value,keys,split=None):
    for i,key in enumerate(keys):
        subset=frame.loc[frame[label].eq(key)].sort_values("specimen")
        for j,row in enumerate(subset.itertuples(index=False)):
            v=getattr(row,value)
            day=getattr(row,"day",0)
            ax.scatter(v,i+(((j*7)%17)-8)*.027,s=14,c=PALE if day==7 or not split else DARK,
                       marker="o" if day==7 or not split else "^",linewidths=0,alpha=.8)
        if len(subset):
            ax.plot(subset[value].median(),i,marker="|",ms=13,color="black",mew=1.2)
    ax.axvline(0,c="#666666",lw=.55)
    ax.set(yticks=range(len(keys)),yticklabels=keys)
    ax.invert_yaxis()
    ax.spines[["right","top"]].set_visible(False)


def gbo_effects():
    state=read(D/"gbo_state_input.tsv").query("gfp=='All' and ratio==.05").dropna(subset=["delta"])
    chosen=(state.groupby("state").delta.median().abs().nlargest(6)).index.tolist()
    gate=state.loc[state.state.isin(chosen)].copy()
    mark=read(D/"gbo_marker_input.tsv").query("hull_ratio==.05 and umi_upper_quantile==1")
    fig,ax=plt.subplots(1,2,figsize=(183/25.4,82/25.4),layout="constrained",gridspec_kw={"width_ratios":[1.18,1]})
    section_points(ax[0],gate,"state","delta",chosen)
    section_points(ax[1],mark,"gene","rho",["OLIG1","AQP4","HILPDA","SERPINE1"],split=True)
    ax[0].set(title="Published state annotations",xlabel="Mean radial rank difference")
    ax[1].set(title="E25 GFP+ cells",xlabel="Spearman rho: UMI vs radial rank")
    ax[1].legend([Line2D([],[],marker="o",color=PALE,linestyle=""),Line2D([],[],marker="^",color=DARK,linestyle="")],
                 ["Day 7","Day 14"],frameon=False,loc="lower right")
    save(fig,"gbo-radial")


def maps():
    f=plt.figure(figsize=(183/25.4,129/25.4),layout="constrained")
    grid=f.add_gridspec(3,3,height_ratios=[1.1,1,1])
    maps=[]
    for col,section in enumerate(["AT10-BRA-5-FO-1_2","AT15-BRA-4-FO-C2-S27"]):
        pos=read(K/f"K03_{section}.tsv.gz").dropna(subset=["top_normalized_score"])
        pos.top_label=pos.top_label.astype(str)
        ax=f.add_subplot(grid[0,col])
        for label,g in pos.groupby("top_label"):
            ax.scatter(g.array_col_portal,g.array_row_portal,s=1.4,color=COLORS[label],linewidth=0)
        ax.set(title=f"{section.split('-')[0]} published")
        maps.append(ax)
    key=f.add_subplot(grid[0,2]);key.axis("off")
    key.legend([Line2D([],[],marker="o",linestyle="",color=c) for c in COLORS.values()],COLORS,
               title="Top clone",loc="center",frameon=False,ncols=2)
    pred=read(C/"spacetree/spot_predictions.tsv")
    # One prediction lacks a published map key. Join all coordinates directly to the original portal slice.
    coord=read(D/"k04_coordinates.tsv")
    pred=pred.merge(coord,on="spot_id",validate="one_to_one")
    assert len(pred)==3885
    axes=[]
    for i,label in enumerate(["0","1","2","3","4","diploid"]):
        ax=f.add_subplot(grid[1+i//3,i%3])
        m=ax.scatter(pred.array_col,pred.array_row,c=pred[label],vmin=0,vmax=1,cmap="viridis",s=2,linewidth=0)
        ax.set_title(f"AT10 short fit: {label}")
        axes.append(ax)
    colorbar(f,m,axes,"Class probability")
    for ax in maps+axes:
        ax.set_aspect("equal");ax.invert_yaxis();ax.set_axis_off()
    save(f,"clone-space")


def roi():
    tree=read(K/"K05_parent_vector.tsv")
    corr=read(K/"K05_roi_correlations.tsv").set_index("clone")[["OPC-NPC-like","AC-gliosis-hypoxia"]]
    children={i:tree.loc[tree.parent_index.eq(i),"child_index"].tolist() for i in range(14)}
    places={}
    def descend(i,depth):
        ys=[descend(j,depth+1) for j in children[i]]
        y=np.mean(ys) if ys else sum(not children[j] for j in places)
        places[i]=(depth,y)
        return y
    descend(0,0)
    assert len(places)==14
    fig,axes=plt.subplots(1,2,figsize=(183/25.4,83/25.4),layout="constrained",gridspec_kw={"width_ratios":[1,1.05]})
    ax=axes[0]
    for i,parent in tree[["child_index","parent_index"]].itertuples(index=False,name=None):
        px,py=places[parent]; x,y=places[i]
        ax.plot([px,px,x],[py,y,y],color="#555555",lw=.6)
    for i,(x,y) in places.items():
        ax.scatter(x,y,s=50,c="#FFFFFF",edgecolor=PALE,linewidth=.75,zorder=2)
        ax.annotate(str(i),(x,y),xytext=(4,4),textcoords="offset points")
    ax.margins(.15);ax.axis("off");ax.set_title("Published AT3 clone tree")
    ax=axes[1]; im=ax.pcolormesh(corr.to_numpy(),vmin=-1,vmax=1,cmap="RdBu_r")
    ax.invert_yaxis()
    ax.set(yticks=np.arange(14)+.5,yticklabels=corr.index,xticks=[.5,1.5],
           xticklabels=["OPC-NPC-like","AC-gliosis-hypoxia"],ylabel="Clone index",title="State association across ROIs")
    ax.tick_params(axis="x",labelrotation=15)
    colorbar(fig,im,ax,"Spearman rho")
    save(fig,"at3-roi")


def temporal():
    site=read(D/"t01_unique_nuclear_site.tsv")
    paired=site.pivot(index=["patient","Patient_Clone","site_id","high_diversity_within_public_subset"],
                 columns="state",values="median").dropna().reset_index()
    paired["delta"]=paired.gliosis_hypoxia-paired.developmental
    q=read(K/"T02_pathology.tsv")
    assert q.section.unique().tolist()==["AT15-BRA-4-FO-C2-S27"] and q.valid_points.max()==4244
    short={"Pseudopalisading cells around necrosis":"Pseudopalisade",
           "Infiltrating tumor (grey matter)":"Grey matter infiltrating",
           "Leading edge (grey matter)":"Grey matter edge"}
    image=q.pivot(index="region",columns="module",values="spearman")
    image=image[[f"Module {i}" for i in range(17)]]
    fig,(a,ax)=plt.subplots(2,1,figsize=(183/25.4,124/25.4),layout="constrained",gridspec_kw={"height_ratios":[.9,1.2]})
    for i,(patient,g) in enumerate(paired.groupby("patient")):
        jitter=np.linspace(-.26,.26,len(g))
        g=g.sort_values("delta")
        a.scatter(i+jitter,g.delta,s=12,c=np.where(g.high_diversity_within_public_subset,PALE,"#999999"),linewidth=0)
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
    OUTPUT=parser.parse_args().output
    OUTPUT.mkdir(parents=True, exist_ok=True)
    print(findfont("Arial",fallback_to_default=False))
    plt.rcParams.update({"font.family":"Arial","font.size":8.5,"axes.titlesize":8.5,"text.color":"black",
                         "axes.labelcolor":"black","xtick.color":"black","ytick.color":"black",
                         "axes.linewidth":.55,"pdf.fonttype":42,"svg.fonttype":"none","svg.hashsalt":"GBM-C-figures-v1"})
    for work in [outlines,gbo_effects,maps,roi,temporal]: work()
