"""以 GEO 样本键重算 Ivy 区域对照，同时登记 Xenium 空间对象。"""
from pathlib import Path
import json

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "data/cache/public_sources"
GENES = ["HILPDA", "BNIP3L", "VEGFA", "AKAP12", "ANXA2", "AQP4", "SLC1A3", "ALDH1L1"]


def ivy():
    prefix = SOURCE / "GSE107559_ivygap"
    meta = pd.read_excel(str(prefix) + "_columns-samples.xlsx")
    genes = pd.read_csv(str(prefix) + "_rows-genes.csv.gz")
    genes = genes.loc[genes.gene_symbol.isin(GENES), ["gene_id", "gene_symbol"]]
    expr = pd.read_csv(str(prefix) + "_fpkm_table.csv.gz")
    expr = expr.rename(columns={expr.columns[0]: "gene_id"})
    sample_columns = [c for c in expr.columns if c != "gene_id"]
    assert set(sample_columns) == set(meta.rna_well_id.astype(str))
    assert expr.gene_id.is_unique and meta.rna_well_id.is_unique
    exp = genes.merge(expr, on="gene_id", validate="1:1")
    assert len(exp) == len(GENES)
    exp = exp.melt(id_vars=["gene_id", "gene_symbol"], var_name="rna_well_id", value_name="fpkm")
    exp["rna_well_id"] = exp.rna_well_id.astype(int)
    annotated = exp.merge(meta, on="rna_well_id", validate="m:1")
    keep = ["gene_id", "gene_symbol", "rna_well_id", "tumor_name", "specimen_name",
            "block_name", "study", "structure_abbreviation", "structure_name", "fpkm"]
    annotated[keep].to_csv(HERE / "ivy_marker_spatial_samples.tsv", sep="\t", index=False)
    anatomy = annotated.loc[annotated.study.eq("anatomic structures")].copy()
    anatomy["log2_fpkm1"] = np.log2(anatomy.fpkm + 1)
    regions = anatomy.groupby(["structure_abbreviation", "gene_symbol", "tumor_name"], observed=True).agg(
        mean_log2=("log2_fpkm1", "mean"), sample_n=("rna_well_id", "size")).reset_index()
    control = regions.loc[regions.structure_abbreviation.eq("CT-reference-histology")].drop(columns="structure_abbreviation")
    pairs = regions.loc[~regions.structure_abbreviation.eq("CT-reference-histology")].merge(
        control, on=["gene_symbol", "tumor_name"], suffixes=("_region", "_ct"), validate="m:1")
    pairs["delta"] = pairs.mean_log2_region - pairs.mean_log2_ct
    pairs.to_csv(HERE / "ivy_patient_pairs.tsv", sep="\t", index=False)
    summary = pairs.groupby(["structure_abbreviation", "gene_symbol"]).delta.agg(
        patients="size", equal_mean="mean", positive=lambda d: d.gt(0).sum(), negative=lambda d: d.lt(0).sum())
    summary.to_csv(HERE / "ivy_patient_summary.tsv", sep="\t")
    print(f"Ivy {len(meta)} RNA wells; {anatomy.rna_well_id.nunique()} anatomic wells; {len(pairs)} marker-patient pairs")


def xenium():
    catalog = pd.DataFrame(json.loads((SOURCE / "xenium_filelist.json").read_text())["items"])
    use = catalog.loc[catalog.file_type.eq("spatialdata"), ["Biosample", "Specimen", "section",
                       "path", "Size", "analysis_sw_version", "default_table",
                       "default_point_annotations", "default_shape", "default_mask"]].copy()
    use["panel"] = use.path.str.split("/").str[0]
    use = use.loc[use.panel.isin(["315-plex", "460-plex"])]
    if not use.path.is_unique:
        raise ValueError("Xenium 空间对象路径重复")
    use["local_archive"] = use.path.map(lambda path: (SOURCE / path).is_file())
    use.to_csv(HERE / "xenium_spatial_inventory.tsv", sep="\t", index=False)
    print(use.groupby("panel").agg(objects=("path", "size"), specimens=("Specimen", "nunique"),
                                  patients=("Biosample", "nunique"), bytes=("Size", "sum")).to_string())


if __name__ == "__main__":
    ivy()
    xenium()
