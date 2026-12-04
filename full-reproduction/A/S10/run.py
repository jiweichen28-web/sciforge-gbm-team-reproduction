"""Calculate tumor-matched Ivy GAP anatomical-region contrasts on log1p FPKM."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

REGION = "structure_abbreviation"
REF = "CT-reference-histology"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    base = a.source / "GSE107559_ivygap"
    metadata = pd.read_excel(f"{base}_columns-samples.xlsx")
    fpkm = pd.read_csv(f"{base}_fpkm_table.csv.gz", index_col=0)
    genes = pd.read_csv(f"{base}_rows-genes.csv.gz").set_index("gene_id")
    assert fpkm.index.is_unique and metadata.rna_well_id.is_unique and genes.index.is_unique
    assert set(metadata.rna_well_id.astype(str)) == set(fpkm.columns)
    structures = metadata[metadata.study == "anatomic structures"].copy()
    wells = structures.rna_well_id.astype(str)
    regional = []
    for (tumor, region), block in structures.groupby(["tumor_name", REGION]):
        values = fpkm.loc[:, block.rna_well_id.astype(str)]
        assert np.isfinite(values.to_numpy()).all() and values.ge(0).all().all()
        regional.append(pd.DataFrame({"tumor": tumor, "region": region,
                                     "mean": np.log1p(values).mean(axis=1), "n": len(block)}))
    stack = pd.concat(regional).rename_axis("gene_id").reset_index()
    controls = stack[stack.region == REF].drop(columns="region").rename(
        columns={"mean": "control_mean", "n": "control_n"})
    paired = stack[stack.region != REF].merge(controls, on=["tumor", "gene_id"], validate="many_to_one")
    paired["delta_log1p_fpkm"] = paired["mean"] - paired.control_mean
    summary = paired.groupby(["region", "gene_id"]).delta_log1p_fpkm.agg(["size","mean","median"])
    summary = summary.join(genes[["gene_symbol"]], on="gene_id")
    summary.to_csv(a.out / "gene_effects.tsv.gz", sep="\t", compression={"method":"gzip","mtime":0})
    coverage = paired[["tumor", "region", "n", "control_n"]].drop_duplicates()
    coverage.to_csv(a.out / "paired_coverage.tsv", sep="\t", index=False)
    print(f"{len(wells)} anatomical wells, {coverage.tumor.nunique()} paired tumors, {len(fpkm)} genes")


if __name__ == "__main__":
    main()
