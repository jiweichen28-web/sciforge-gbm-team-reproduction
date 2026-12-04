"""乙方从冻结输入及公开原表独立复核分配的甲方图。"""
import argparse
from itertools import combinations
from pathlib import Path
import xml.etree.ElementTree as ET

import h5py
import numpy as np
import pandas as pd
from PIL import Image
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[3]
PUBLIC = ROOT/"data/cache/public_sources"


def table(p):
    return pd.read_csv(p, sep="\t")


def field(x):
    if isinstance(x, h5py.Group):
        code = x["codes"][:]
        values = field(x["categories"])
        assert (code >= 0).all()
        return values[code]
    return x.asstr()[:] if x.dtype.kind in "OSU" else x[:]


def states(r, fig):
    names = ["donor_id", "site_id", "annotation_coarse", "annotation_granular", "cell_status"]
    with h5py.File(PUBLIC/"unpacked/snrna/GBM_space_snRNA.h5ad") as h:
        data = pd.DataFrame({key: field(h["obs"][key]) for key in names})
    raw = data.loc[data.cell_status.eq("Malignant")].rename(
        columns={"donor_id":"patient", "site_id":"site"})
    counts = raw.groupby(["patient","annotation_coarse"]).size()
    displayed = table(fig/"patient-composition/input.tsv")
    assert len(displayed) == 108
    assert all(counts.get((x.patient,x.state),0)==x.n for x in displayed.itertuples())
    fractions = displayed.n / displayed.n_status
    np.testing.assert_allclose(fractions, displayed.fraction_status)
    actual = displayed.pivot(index="patient",columns="state",values="n")
    print("coarse pooled dominant states", actual.idxmax(axis=1).nunique())
    assert actual.idxmax(axis=1).nunique()==5
    print("AT13:")
    small = table(fig/"at13-composition/input.tsv")
    at13 = raw.loc[raw.patient.eq("AT13")]
    for site, rows in at13.groupby("site"):
        a = small.loc[small.site.eq(site)]
        assert a.n_status.eq(len(rows)).all()
        n = rows.annotation_coarse.value_counts()
        assert all(n.get(x.state,0)==x.n for x in a.itertuples())
        print(site, len(rows), n.index[0], int(n.iloc[0]), "Hypoxic", int(n.get("Hypoxic",0)))
    frozen = table(r/"roles/A/results/site_pairs.tsv")
    records=[]
    for level, column in [("coarse","annotation_coarse"),("fine","annotation_granular")]:
        matrix = raw.groupby(["patient","site",column]).size().unstack(fill_value=0)
        for patient, group in matrix.groupby(level=0):
            for i,j in combinations(range(len(group)),2):
                a,b = group.iloc[i],group.iloc[j]
                n,m = a.sum(), b.sum()
                leaders_a,leaders_b=set(a.index[a.eq(a.max())]),set(b.index[b.eq(b.max())])
                records.append((patient,level,group.index[i][1],group.index[j][1],n,m,
                                int(leaders_a.isdisjoint(leaders_b)),50*(a/n-b/m).abs().sum()))
    keys = ["patient","level","site_a","site_b"]
    fields = ["malignant_a","malignant_b","switch","tv_pp"]
    joined=frozen.merge(pd.DataFrame(records,columns=keys+fields),on=keys,validate="1:1",suffixes=("_a","_b"))
    assert len(joined)==len(frozen)==332
    for k in fields:
        np.testing.assert_allclose(joined[k+"_a"],joined[k+"_b"])
    display = table(fig/"site-variation/input.tsv")
    coarse = frozen.query("level == 'coarse'").reset_index(drop=True)
    pd.testing.assert_frame_equal(display.drop(columns="eligible_100"),coarse)
    assert display.eligible_100.equals(display[["malignant_a","malignant_b"]].min(axis=1).ge(100))
    for x in table(r/"roles/A/results/support.tsv").itertuples():
        q=joined.loc[joined.level.eq(x.level)&joined.malignant_a_b.ge(x.min_malignant_per_site)
                     & joined.malignant_b_b.ge(x.min_malignant_per_site)]
        by=q.groupby("patient")
        np.testing.assert_allclose(by.tv_pp_b.median().median(),x.patient_weighted_median_tv_pp)
        assert (len(by),int(by.switch_b.max().sum()),len(q),int(q.switch_b.sum()))==(
            x.patients,x.patients_with_switch,x.pairs,x.switched_pairs)
        print(x.level,x.min_malignant_per_site,len(q),x.patients_with_switch,x.patient_weighted_median_tv_pp)


def survival(r, fig):
    base=r/"full-reproduction/A/V01/wang-original"
    km=table(base/"km.tsv")
    selected=km.query("early == 7 and late == 2 and cohort in ['TCGA-CDR','Wang published']").reset_index(drop=True)
    pd.testing.assert_frame_equal(selected,table(fig/"survival/input.tsv"))
    for row in table(base/"logrank.tsv").itertuples():
        subset=km.loc[km.cohort.eq(row.endpoint)&km.early.eq(row.early)&km.late.eq(row.late)]
        arms=[subset.loc[subset.arm.eq(a)].sort_values("days") for a in ("early","late")]
        risk=[]; deaths=[]; variance=expected=observed=0.
        for j, arm in enumerate(arms):
            n=arm.at_risk.iloc[0]; risk.append(n); deaths.append(arm.deaths.sum())
            remaining=n; s=1.
            for point in arm.itertuples():
                assert remaining == point.at_risk
                if point.deaths:
                    s*=1-point.deaths/remaining
                np.testing.assert_allclose(s,point.survival)
                remaining-=point.deaths+point.censored
            assert remaining==0
        assert risk==[row.early_n,row.late_n] and deaths==[row.early_events,row.late_events]
        for t in sorted(set(subset.days)):
            n=[]; events=[]
            for arm, start in zip(arms,risk,strict=True):
                earlier=arm.loc[arm.days.lt(t)]
                n.append(start-earlier.deaths.sum()-earlier.censored.sum())
                events.append(arm.loc[arm.days.eq(t),"deaths"].sum())
            d=sum(events); total=sum(n)
            if d and total>1:
                observed+=events[0]
                expected+=d*n[0]/total
                variance+=n[0]*n[1]*d*(total-d)/(total**2*(total-1))
        z=(observed-expected)/np.sqrt(variance)
        p=2*norm.sf(abs(z))
        np.testing.assert_allclose([z,p],[row.z,row.p])
        print("KM/logrank",row.endpoint,row.early,row.late,"n/events",risk,deaths,
              "censored",[int(a.censored.sum()) for a in arms],"p",p)


def ivy(r, fig):
    data=table(ROOT/"full-reproduction/B/verification/ivy_patient_pairs.tsv")
    q=data.loc[data.structure_abbreviation.eq("CTpan-reference-histology")]
    out=table(fig/"ivy/input.tsv")
    cov=table(r/"full-reproduction/A/S10/output/paired_coverage.tsv").query(
        "region == 'CTpan-reference-histology'").set_index("tumor")
    for row in out.itertuples():
        block=q.loc[q.gene_symbol.eq(row.gene_symbol)].set_index("tumor_name")
        assert len(block)==row.size==8 and set(block.index)==set(cov.index)
        for p, obs in cov.iterrows():
            assert [obs.n,obs.control_n]==block.loc[p,["sample_n_region","sample_n_ct"]].tolist()
        np.testing.assert_allclose(block.delta.mean()*np.log(2),row.mean)
        np.testing.assert_allclose(block.delta.median()*np.log(2),row.median)
        print("Ivy",row.gene_symbol,len(block),int(block.delta.gt(0).sum()),row.mean)


def layout(fig):
    ns={"s":"http://www.w3.org/2000/svg"}
    for name in ["patient-composition","site-variation","at13-composition","survival","ivy"]:
        p=fig/name
        root=ET.parse(p/"main.svg").getroot()
        width,height=[float(root.get(k).removesuffix("pt")) for k in ("width","height")]
        frame=[float(x) for x in root.get("viewBox").split()]
        assert np.allclose([width,height],frame[2:])
        items=root.findall(".//s:text",ns)
        for t in items:
            style=dict(x.strip().split(":",1) for x in t.get("style","").split(";") if ":" in x)
            assert style["font-family"].strip()=="'Arial'"
            assert float(style["font-size"].strip().removesuffix("px"))>=8
            assert style.get("fill","#000000").strip() in ("#000000","black")
            assert not any("\u3400"<=c<="\u9fff" for c in "".join(t.itertext()))
        with Image.open(p/"main.png") as im:
            assert all(abs(dpi-300)<.1 for dpi in im.info["dpi"])
            assert all(abs(x-y*300/72)<1.01 for x,y in zip(im.size,[width,height],strict=True))
            print("format",name,len(items),round(width*25.4/72,1),round(height*25.4/72,1),im.size)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("transfer",type=Path)
    a=parser.parse_args()
    fig=a.transfer/"full-reproduction/A/figures"
    states(a.transfer,fig)
    survival(a.transfer,fig)
    ivy(a.transfer,fig)
    layout(fig)
