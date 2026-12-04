"""Recompute independent lower-layer endpoints from publisher inputs."""
import hashlib
import itertools
import json
import re
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import pdist
from scipy.stats import entropy

PUB = Path("data/cache/public_sources")
OUT = Path(__file__).resolve().parent
AUTHOR = PUB / "unpacked/author/GBM_space_paper-75049439e7ee24ab4c10e5a807a3cadb5bddade0"


def column(field):
    if isinstance(field, h5py.Group):
        codes = field["codes"][:]
        categories = column(field["categories"])
        assert (codes >= 0).all()
        return categories[codes]
    return field.asstr()[:] if h5py.check_string_dtype(field.dtype) else field[:]


def obs(path, keys):
    with h5py.File(path) as f:
        return pd.DataFrame({key:column(f["obs"][key]) for key in keys})


def write(table, name):
    table.to_csv(OUT / name, sep="\t", index=False)


def clone():
    path = PUB / "Fig4a_AT10_clone_prediction.h5ad"
    keys = ["cell_id","site_id","sample","predicted","predicted_probability","joint_clone"]
    c = obs(path, keys)
    r = obs(PUB / "unpacked/snrna/GBM_space_snRNA.h5ad",
            ["cell_id","donor_id","site_id","sample","cell_status","annotation_coarse","annotation_granular"])
    r = r.loc[r.donor_id.eq("AT10")]
    m = c.merge(r, on="cell_id", how="outer", validate="one_to_one", indicator=True, suffixes=("_clone","_rna"))
    p = m.loc[m._merge.eq("both")].copy()
    for key in ["sample","site_id"]:
        assert p[f"{key}_clone"].eq(p[f"{key}_rna"]).all()
    assert p.cell_id.str.split("#").str[0].eq(p.sample_clone).all()
    write(m.groupby(["site_id_rna","sample_rna","_merge","cell_status"], dropna=False,
          observed=True).size().rename("n").reset_index(), "K01_key_audit.tsv")
    p = p.loc[p.cell_status.eq("Malignant")]
    states = sorted(p.annotation_coarse.unique())
    clones = sorted(c.predicted.unique())
    rows = []
    for threshold, site, seeds in itertools.product([.8,.9,.95], ["all", *sorted(c.site_id.unique())], [False,True]):
        part = p.loc[p.predicted_probability.gt(threshold)]
        if site != "all":
            part = part.loc[part.site_id_clone.eq(site)]
        if seeds:
            part = part.loc[part.predicted.eq(part.joint_clone)]
        for label in clones:
            group = part.loc[part.predicted.eq(label)]
            counts = group.annotation_coarse.value_counts()
            for state in states:
                n = counts.get(state,0)
                prop = n/len(group) if len(group) else np.nan
                rows.append((threshold,site,seeds,label,state,n,len(group),prop,n>=10 and prop>=.03))
    write(pd.DataFrame(rows, columns=["threshold","site","seed","clone","state","n","denominator","fraction","support"]),
          "K01_clone_composition.tsv")
    groupmap = {"AC-gliosis-like":"AC-gliosis-hypoxia","AC-progenitor-like":"AC-gliosis-hypoxia",
                "Gliosis-like":"AC-gliosis-hypoxia","Hypoxic":"AC-gliosis-hypoxia",
                "NPC-neuronal-like":"Neuron-like","OPC-like":"OPC-NPC-like","OPC-NPC-like":"OPC-NPC-like",
                "OPC-neuronal-like":"OPC-NPC-like","Proliferative":"Proliferative"}
    primary = p.loc[p.predicted_probability.gt(.9)&p.predicted.ne("diploid")].copy()
    primary["category"] = primary.annotation_coarse.map(groupmap)
    assert primary.category.notna().all()
    counts = primary.groupby(["predicted","category"]).size().unstack(fill_value=0)
    recreated = counts.div(counts.sum(axis=1),axis=0)
    write(recreated.reset_index(),"K01_independent_fig4b.tsv")
    author = pd.read_csv(AUTHOR/"data/Fig4/Fig4b_AT10_clone_composition.csv",index_col=0)
    author.index = author.index.str.removeprefix("AT10_")
    write((recreated-author).reset_index(),"K01_author_delta.tsv")
    seeds = p.loc[p.predicted_probability.gt(.9)&p.predicted.eq(p.joint_clone)]
    write(seeds, "K04_public_nucleus_seeds.tsv.gz")
    return p


def baf():
    b = pd.read_csv(PUB / "Fig4d_BAF_L0_L1.csv").query("chr == 'chr17'")
    pair = b.query("group == 'L0'").merge(b.query("group == 'L1'"), on=["chr","pos","regionID"],
                           how="outer", validate="one_to_one", indicator=True,suffixes=("_L0","_L1"))
    pair["delta"] = np.minimum(pair.BAF_L1,1-pair.BAF_L1) - np.minimum(pair.BAF_L0,1-pair.BAF_L0)
    band = pd.read_csv(PUB / "hg38_cytoBand.txt.gz", sep="\t", header=None,
                        names=["chr","start","end","band","stain"]).query("chr == 'chr17'")
    for row in band.itertuples():
        pair.loc[pair.pos.gt(row.start)&pair.pos.le(row.end), "arm"] = row.band[0]
    write(pair, "K02_chr17_loci.tsv")
    shared = pair.query('_merge == "both"')
    write(shared.groupby("arm").delta.agg(["size","mean","median","min","max"]).reset_index(), "K02_summary.tsv")


def spot_keys(table, prefix):
    pattern = r"[ACGT]{16}-\d+"
    field = table["key"].str.rsplit("_",n=1).str[-1] if prefix else table["key"].str.split("_",n=1).str[0]
    assert field.str.fullmatch(pattern).all() and field.is_unique
    return field


def spatial():
    cases = [("AT10-BRA-5-FO-1_2","EDFig5i_AT10-BRA-5-FO-1_ST_map.h5ad"),
             ("AT15-BRA-4-FO-C2-S27","Fig4g_EDFig5h_AT15-BRA-4-FO-C2-S27_ST_map.h5ad")]
    audit, counts = [], []
    for section, filename in cases:
        path = PUB / filename
        with h5py.File(path) as f:
            labels = [x for x in f["obs"] if x.isdigit() or x == "diploid"]
            values = f["obs"]
            clone = pd.DataFrame({x:column(values[x]) for x in values}).rename(columns={"_index":"key"})
            clone_library, = f["uns/spatial"].keys()
        base_path = PUB / f"unpacked/visium/anndata/{section}.h5ad"
        base = obs(base_path, ["_index","array_row","array_col","in_tissue","sample"]).rename(columns={"_index":"key"})
        base_library, = base["sample"].unique()
        # Constrain cross-version joins to the same instrument/sample ID and validate coordinates.
        assert re.sub(r"spaceranger\d+_", "",clone_library) == re.sub(r"spaceranger\d+_", "",base_library)
        for key in ["array_row","array_col","in_tissue",*labels]:
            clone[key] = pd.to_numeric(clone[key], errors="raise")
        clone["barcode"] = spot_keys(clone, True)
        base["barcode"] = spot_keys(base, False)
        joined = clone.merge(base,on="barcode",how="outer",validate="one_to_one",indicator=True,suffixes=("_clone","_portal"))
        both = joined._merge.eq("both")
        coord_valid = joined[["array_row_clone","array_col_clone","array_row_portal","array_col_portal"]].notna().all(axis=1)
        coord_match = joined.array_row_clone.eq(joined.array_row_portal)&joined.array_col_clone.eq(joined.array_col_portal)
        selected = both & coord_valid & coord_match & joined.in_tissue_clone.eq(1) & joined.in_tissue_portal.eq(1)
        scores = joined[labels]
        valid = selected & np.isfinite(scores).all(axis=1) & scores.ge(0).all(axis=1) & scores.sum(axis=1).gt(0)
        joined["entropy_bits"] = np.nan
        joined.loc[valid,"entropy_bits"] = entropy(scores.loc[valid],axis=1,base=2)
        joined.loc[valid,"top_label"] = scores.loc[valid].idxmax(axis=1)
        joined.loc[valid,"top_normalized_score"] = scores.loc[valid].max(axis=1) / scores.loc[valid].sum(axis=1)
        audit.append((section,filename,clone_library,base_library,len(clone),len(base),both.sum(),
                      (both&~coord_valid).sum(),(both&coord_valid&~coord_match).sum(),valid.sum()))
        for t in [.50,.80,.90,.95]:
            keep = joined.loc[joined.top_normalized_score.ge(t)]
            for label in labels:
                counts.append((section,t,label,int(keep.top_label.eq(label).sum()),int(valid.sum()),len(keep)))
        feature_file = OUT / "public-selected/anndata_selected" / f"{section}.h5ad"
        with h5py.File(feature_file) as f:
            feature_type = column(f["var/feature_types"])
            names = column(f["var/_index"])
            path_cols = np.where(np.char.find(feature_type.astype(str), "Histopath") >= 0)[0]
            from scipy.sparse import csr_matrix
            x = f["X"]
            idx = x["indices"][:]
            matrix = csr_matrix((x["data"][:],idx,x["indptr"][:]),shape=x.attrs["shape"])
            pathology = pd.DataFrame(matrix[:,path_cols].toarray(),columns=names[path_cols])
            pathology["key_portal"] = column(f["obs/_index"])
            metadata = pathology.set_index("key_portal").join(
                joined.loc[valid,["key_portal","entropy_bits","top_normalized_score"]].set_index("key_portal"), how="inner")
        region_summary=[]
        for name in names[path_cols]:
            for threshold in [.75,.9]:
                region = metadata.loc[metadata[name].between(threshold,1+1e-12)]
                region_summary.append((section,name,threshold,len(region),region.entropy_bits.mean(),
                                       region.top_normalized_score.mean()))
        write(pd.DataFrame(region_summary,columns=["section","region","overlap_ge","n","mean_entropy_bits","mean_top_share"]),
              f"K03_{section}_pathology.tsv")
        write(joined.assign(section=section), f"K03_{section}.tsv.gz")
        if section.startswith("AT10"):
            write(joined.loc[valid,["barcode","key_clone","key_portal","array_row_portal","array_col_portal",*labels]],
                  "K04_published_spot_grounding.tsv")
    write(pd.DataFrame(audit,columns=["section","source","clone_library","portal_library","clone_n","portal_n","matched",
                                    "coord_missing","coord_conflict","valid_tissue"]), "K03_key_audit.tsv")
    write(pd.DataFrame(counts,columns=["section","threshold_ge","label","n","total_valid","all_pass"]),
          "K03_dominance.tsv")


def lcm():
    source = pd.read_csv(AUTHOR/"data/Fig4/Fig4e_pyclone_compositions.csv",index_col=0)
    assert source.index.is_unique and source.ge(0).all().all()
    p = source.div(source.sum(axis=1),axis=0)
    from openpyxl import load_workbook
    wb = load_workbook(PUB/"41586_2026_11234_MOESM11_ESM.xlsx", read_only=True)
    key, values = next(wb["Fig5b1"].values)
    wb.close()
    assert key == "parent_nodes"
    parents = list(map(int, values.split(",")))
    assert len(parents) == len(p.columns)-1
    write(pd.DataFrame({"child_index":range(1,len(parents)+1),"parent_index":parents}),"K05_parent_vector.tsv")
    write(pd.DataFrame({"roi":p.index,"shannon_bits":entropy(p,axis=1,base=2),
          "n_ge_5pct":p.ge(.05).sum(axis=1),"top_component":p.idxmax(axis=1),"top_fraction":p.max(axis=1)}),
          "K05_lcm_roi.tsv")
    distances = pdist(p, "braycurtis")
    write(pd.DataFrame([(a,b,d) for (a,b),d in zip(itertools.combinations(p.index,2),distances)],
                       columns=["roi_a","roi_b","bray_curtis"]), "K05_lcm_distances.tsv")
    write(pd.DataFrame(linkage(distances, method="average"), columns=["left","right","distance","n_rois"]),
          "K05_lcm_linkage.tsv")
    phenotype = pd.read_csv(AUTHOR/"data/Fig5/Fig5b2.csv").set_index("PDID").drop(columns=["Unnamed: 0"])
    joint = p.join(phenotype,how="inner",validate="one_to_one")
    rho = joint.corr("spearman").loc[p.columns,phenotype.columns]
    write(rho.rename_axis("clone").reset_index().assign(n_shared_roi=len(joint)), "K05_roi_correlations.tsv")


def time(p):
    for suffix in ["2","3"]:
        t = pd.read_csv(AUTHOR/f"data/Fig5/Fig5a{suffix}.csv").drop(columns=["Unnamed: 0"])
        assert not t.duplicated(["obs_names","Patient_Clone"]).any()
        t[["patient","clone"]] = t.Patient_Clone.str.upper().str.split("_",n=1,expand=True)
        r = p.assign(clone=p.predicted,patient="AT10")
        result = t.merge(r[["cell_id","clone","patient","site_id_rna","joint_clone","predicted_probability"]],
                         left_on=["obs_names","patient","clone"],right_on=["cell_id","patient","clone"],
                         how="left",validate="many_to_one",indicator=True)
        write(result, f"T01_Fig5a{suffix}_joined.tsv.gz")
        for cohort, data in [("all",result),("AT10_joint_seed",result.loc[result.predicted_probability.gt(.9)
                                                           &result.clone.eq(result.joint_clone)])]:
            stat = data.groupby(["Patient_Clone","site_id_rna","cell_class_no_prolif"],dropna=False).time.agg(
                n="size",median="median",mean="mean").reset_index()
            write(stat.assign(cohort=cohort),f"T01_Fig5a{suffix}_{cohort}.tsv")


def spatial_time():
    table = pd.read_csv(AUTHOR/"data/EDFig8/EDFig8b2.csv")
    cols = [c for c in table if c.startswith("Module ")]
    for section, group in table.groupby("sample"):
        assert group["index"].str.endswith("_"+section).all()
        path = PUB/f"unpacked/visium/anndata/{section}.h5ad"
        if not path.exists():
            continue
        portal = obs(path, ["_index","array_col","array_row","in_tissue"])
        portal["barcode"] = portal["_index"].str.split("_",n=1).str[0]
        group = group.assign(barcode=group["index"].str.removesuffix("_"+section))
        paired = group.merge(portal,on="barcode",how="outer",validate="one_to_one",indicator=True,suffixes=("_module","_portal"))
        coords = paired.array_col_module.eq(paired.array_col_portal)&paired.array_row_module.eq(paired.array_row_portal)
        paired["coordinate_match"] = coords
        write(paired,f"T02_{section}_module_keys.tsv.gz")
        usable = paired.loc[coords & paired.in_tissue_module.eq(1)&paired.in_tissue_portal.eq(1)]
        write(usable[cols].corr("spearman").rename_axis("module").reset_index().assign(n=len(usable)),
              f"T02_{section}_module_spearman.tsv")


def main():
    inputs = [PUB/"publisher-files.tsv",PUB/"xenium_filelist.json"]
    publisher = pd.read_csv(PUB/"publisher-files.tsv",sep="\t")
    sources = ["GBM_space_snRNA.tar.gz","spatial_data_visium.tar.gz","spatial_data_visium_selected.tar.gz",
               "Fig4a_AT10_clone_prediction.h5ad","Fig4d_BAF_L0_L1.csv","hg38_cytoBand.txt.gz",
               "EDFig5i_AT10-BRA-5-FO-1_ST_map.h5ad","Fig4g_EDFig5h_AT15-BRA-4-FO-C2-S27_ST_map.h5ad",
               "author_code.tar.gz","41586_2026_11234_MOESM11_ESM.xlsx","xenium_filelist.json"]
    write(publisher.loc[publisher.file.isin(sources)],"publisher-inputs.tsv")
    p = clone()
    print("K01 complete", flush=True)
    for task in [baf, spatial, lcm, lambda:time(p), spatial_time]:
        task()
        print(task.__name__, "complete", flush=True)
    catalog = json.loads((PUB/"xenium_filelist.json").read_text())["items"]
    gbo = pd.DataFrame(r for r in catalog if r["path"].startswith("5101-plex-GBO/")
                       and "/xenium_outputs/" not in r["path"] and r["path"].endswith(".zarr.zip"))
    gbo = gbo.loc[gbo.Biosample.notna()].drop_duplicates("path")
    assert len(gbo) == 40
    write(gbo, "G04_gbo_archives.tsv")
    for name in ["Fig4/Fig4e_pyclone_compositions.csv","Fig5/Fig5b2.csv","Fig5/Fig5a2.csv","Fig5/Fig5a3.csv"]:
        inputs.append(AUTHOR/"data"/name)
    with (OUT/"derived_inputs.sha256").open("w") as out:
        for path in inputs:
            with path.open("rb") as stream:
                out.write(f"{hashlib.file_digest(stream,'sha256').hexdigest()}  {path}\n")


if __name__ == "__main__":
    main()
