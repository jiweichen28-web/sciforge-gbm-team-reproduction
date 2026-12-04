"""Render L05 author concordance and restart variability at final width."""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import findfont
import numpy as np
import pandas as pd

source,out=map(Path,sys.argv[1:])
out.mkdir(parents=True,exist_ok=True)
assert "Arial" in findfont("Arial",fallback_to_default=False)
plt.rcParams.update({"font.family":"Arial","font.size":8.5,"text.color":"black",
  "axes.labelcolor":"black","axes.titlecolor":"black","xtick.color":"black","ytick.color":"black",
  "svg.fonttype":"none","svg.hashsalt":"L05-formal-v1","pdf.fonttype":42})
def read(name):
    return pd.read_csv(source/(name+".tsv"),sep="\t")
axes=["Contexts","Ligand-Receptor Pairs","Sender Cells","Receiver Cells"]
names=["Donor","Ligand–receptor","Sender","Receiver"]
author=read("author-matches")
restart=read("restart-stability")
summary=read("restart-summary")
fig=plt.figure(figsize=(183/25.4,151/25.4),layout="constrained")
grid=fig.add_gridspec(3,2,height_ratios=[1.1,1,1])
a,b=fig.add_subplot(grid[0,0]),fig.add_subplot(grid[0,1])
for y,axis in enumerate(axes):
    group=author.loc[author.axis.eq(axis)].sort_values("recomputed_factor")
    for x,r in enumerate(group.itertuples(index=False)):
        n=max(1e-13,1-r.cosine)
        a.text(x,y,f"{n:.1e}",ha="center",va="center")
a.set(xlim=(-.5,4.5),ylim=(3.5,-.5),xticks=range(5),xticklabels=range(1,6),
      yticks=range(4),yticklabels=names,xlabel="Matched factor",
      title="A  Author comparison: 1 minus cosine")
a.tick_params(length=0)
b.scatter(summary.loss,summary.mean_cosine,s=12,c="#17668b",alpha=.64,linewidths=0)
for seed,offset in [(12,(10,-5)),(5,(-7,8)),(9,(12,-4))]:
    r=summary.loc[summary.seed.eq(seed)].iloc[0]
    b.annotate(f"Seed {seed}",(r.loss,r.mean_cosine),xytext=offset,textcoords="offset points",
               ha="right" if seed==5 else "left",va="center")
b.set(xlabel="Final masked loss",ylabel="Mean matched cosine",title="B  Across 100 restarts")
for j,(axis,name) in enumerate(zip(axes,names)):
    ax=fig.add_subplot(grid[1+j//2,j%2])
    d=restart.loc[restart.axis.eq(axis)]
    ax.boxplot([d.loc[d.reference_factor.eq(f),"cosine"] for f in range(1,6)],
        tick_labels=range(1,6),whis=(0,100),patch_artist=True,
        boxprops={"facecolor":"#d4e5ee","linewidth":.7},medianprops={"color":"#17668b","linewidth":1.15},
        whiskerprops={"linewidth":.6},capprops={"linewidth":.6})
    ax.set(ylim=(0,1.035),yticks=[0,.25,.5,.75,1],xlabel="Reference factor",
           ylabel="Aligned cosine" if j%2==0 else None,title=f"{'CDEF'[j]}  {name}")
for suffix,metadata in [("svg",{"Date":None}),("pdf",{"CreationDate":None}),("png",None)]:
    fig.savefig(out/f"main.{suffix}",dpi=300,metadata=metadata)
p=out/"main.svg"
p.write_text("\n".join(line.rstrip() for line in p.read_text().splitlines())+"\n")
