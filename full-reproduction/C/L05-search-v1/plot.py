"""Draw the L05 search distribution and independently selected elbow."""
import json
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
plt.rcParams.update({"font.family":"Arial","font.size":9,"text.color":"black",
                      "axes.labelcolor":"black","xtick.color":"black","ytick.color":"black",
                      "svg.fonttype":"none","svg.hashsalt":"L05-search-v1","pdf.fonttype":42,
                      "axes.spines.top":False,"axes.spines.right":False})
seeds=pd.read_csv(source/"seed-keys.tsv",sep="\t")
ranks=pd.read_csv(source/"rank-summary.tsv",sep="\t")
chosen=json.loads((source/"kneedle.json").read_text())["rank"]
author=json.loads((source/"author-rank.json").read_text())["rank"]
fig,ax=plt.subplots(figsize=(183/25.4,91/25.4),layout="constrained")
for rank,block in seeds.groupby("rank"):
    jitter=np.linspace(-.25,.25,len(block))
    ax.scatter(rank+jitter,block.sort_values("loss").loss,s=11,c="#727272",alpha=.65,
               linewidths=0,label="Seed loss (20 per rank)" if rank==1 else None)
ax.axvline(author,color="#806130",ls="--",lw=.8,label=f"Author factor count ({author})")
ax.plot(ranks["rank"],ranks["mean"],color="#17668b",lw=1.35,marker="o",ms=3,label="Mean masked loss")
ax.scatter([chosen],ranks.loc[ranks["rank"].eq(chosen),"mean"],s=73,marker="D",facecolors="white",
           edgecolors="#17668b",linewidths=1.2,zorder=5,label=f"Kneedle elbow ({chosen})")
ax.set(xlabel="CP rank",ylabel="Final masked reconstruction loss",xticks=range(1,16))
ax.legend(loc="upper right",frameon=False)
for suffix in ["svg","pdf","png"]:
    metadata={"svg":{"Date":None},"pdf":{"CreationDate":None}}.get(suffix)
    fig.savefig(out/f"main.{suffix}",dpi=300,metadata=metadata)
path=out/"main.svg"
path.write_text("\n".join(line.rstrip() for line in path.read_text().splitlines())+"\n")
