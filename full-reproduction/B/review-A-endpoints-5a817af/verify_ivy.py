"""Independently audit the frozen Ivy projection against the GEO source tables."""
import argparse
import ast
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

AXES = {"developmental": {"OPC-like", "OPC-NPC-like", "NPC-neuronal-like", "OPC-neuronal-like"},
        "gliosis": {"Gliosis-like", "AC-gliosis-like"}, "hypoxia": {"Hypoxic"}}
CONTROL = "CT-reference-histology"


def main(cache, transfer, out):
    out.mkdir(parents=True, exist_ok=True)
    a = transfer / "full-reproduction/A"
    frozen = a / "endpoint-extension"
    members = []
    s5 = pd.read_excel(cache / "41586_2026_11234_MOESM5_ESM.xlsx", sheet_name="Table S5")
    for row in s5.itertuples():
        for axis, labels in AXES.items():
            if row.cell_status == "Malignant" and row.annotation_coarse in labels:
                members.extend(("S5", axis, row.annotation_granular, gene)
                               for gene in ast.literal_eval(row.sig_upreglated_top10))
    s10 = pd.read_csv(a / "V01/table-s10/listed_genes.tsv", sep="\t")
    members.extend(("S10", row.annotation, str(row.module), row.gene)
                   for row in s10.itertuples() if row.module in {2, 7, 11})
    original_members = pd.read_csv(frozen / "program_members.tsv", sep="\t")
    assert sorted(members) == sorted(original_members.itertuples(index=False, name=None))
    programs = defaultdict(set)
    for family, program, _, gene in members:
        programs[family, program].add(gene)

    prefix = cache / "GSE107559_ivygap"
    meta = pd.read_excel(f"{prefix}_columns-samples.xlsx")
    meta["well"] = meta.rna_well_id.astype(str)
    genes = pd.read_csv(f"{prefix}_rows-genes.csv.gz").set_index("gene_id")
    expression = pd.read_csv(f"{prefix}_fpkm_table.csv.gz", index_col=0)
    assert expression.index.is_unique and genes.index.is_unique and meta.well.is_unique
    assert set(meta.well) == set(expression.columns)
    assert set(expression.index) <= set(genes.index)
    anatomy = meta.loc[meta.study.eq("anatomic structures")]
    assert anatomy[["tumor_name", "structure_abbreviation"]].notna().all().all()
    values = expression[anatomy.well].to_numpy()
    assert np.isfinite(values).all() and (values >= 0).all()
    symbol_rows = defaultdict(list)
    for i, symbol in enumerate(genes.loc[expression.index, "gene_symbol"]):
        if pd.notna(symbol):
            symbol_rows[symbol].append(i)
    used = sorted(set().union(*programs.values()) & symbol_rows.keys())
    transformed = pd.DataFrame(
        [np.log1p(values[symbol_rows[s]].sum(axis=0)) for s in used],
        index=used, columns=anatomy.well)
    wells = anatomy.groupby(["tumor_name", "structure_abbreviation"]).well.agg(list)
    contrasts, key_rows = {}, []
    for (tumor, region), arm in wells.items():
        if region == CONTROL:
            continue
        control = wells.get((tumor, CONTROL), [])
        key_rows.append((tumor, region, len(arm), len(control), " | ".join(arm), " | ".join(control)))
        if control:
            contrasts[tumor, region] = transformed[arm].mean(axis=1) - transformed[control].mean(axis=1)
    keys = pd.DataFrame(key_rows, columns=["tumor", "region", "region_wells", "control_wells",
                                           "region_keys", "control_keys"])
    key_counts = keys.set_index(["tumor", "region"])
    delta, cov = [], []
    for (family, program), full in programs.items():
        alternatives = set().union(*(s for (f, p), s in programs.items() if f == family and p != program))
        for variant, symbols in (("full", full), ("exclusive", full - alternatives)):
            available = sorted(symbols & symbol_rows.keys())
            cov.append(("Ivy", family, program, variant, len(symbols), len(available),
                        "|".join(sorted(symbols - symbol_rows.keys())) or "NA"))
            for (tumor, region), region_delta in contrasts.items():
                counts = key_counts.loc[tumor, region]
                delta.append((tumor, region, family, program, variant, counts.region_wells,
                              counts.control_wells, region_delta.loc[available].mean()))
    effect = pd.DataFrame(delta, columns=["tumor", "region", "family", "program", "variant",
                                         "region_wells", "control_wells", "delta"])
    grouping = ["region", "family", "program", "variant"]
    summary = effect.groupby(grouping).delta.agg(tumors="size", positive=lambda x: x.gt(0).sum(),
                                                mean="mean", median="median").reset_index()
    coverage = pd.DataFrame(cov, columns=["dataset", "family", "program", "variant",
                                          "source_n", "matched_n", "missing"])
    for frame, name, order in ((effect, "ivy_program_effects", ["tumor", *grouping]),
                               (summary, "ivy_summary", grouping),
                               (coverage, "program_coverage", ["family", "program", "variant"])):
        reference = pd.read_csv(frozen / f"{name}.tsv", sep="\t", keep_default_na=False)
        if name == "program_coverage":
            reference = reference.query("dataset == 'Ivy'")
        pd.testing.assert_frame_equal(frame.sort_values(order).reset_index(drop=True),
                                      reference.sort_values(order).reset_index(drop=True),
                                      check_exact=False, rtol=1e-12, atol=1e-14)
        frame.to_csv(out / f"{name}.tsv", sep="\t", index=False)
    keys.to_csv(out / "well_pairs.tsv", sep="\t", index=False)
    unique = keys.query("control_wells > 0")
    print(f"GEO wells={len(meta)}, anatomic wells={len(anatomy)}, paired tumors={unique.tumor.nunique()}, "
          f"tumor-region pairs={len(unique)}, program effects={len(effect)}, summary rows={len(summary)}")
    print(unique.groupby("region").agg(tumors=("tumor", "nunique"), regional_wells=("region_wells", "sum"),
                                       control_wells=("control_wells", "sum")).to_string())
    print(f"Unpaired tumor-region rows={len(keys) - len(unique)}; "
          f"used symbols represented by multiple GEO gene IDs={sum(len(symbol_rows[s]) > 1 for s in used)}")
    print(summary[summary.region.str.startswith("CTpan")].to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("cache", "transfer", "out"):
        parser.add_argument(argument, type=Path)
    main(**vars(parser.parse_args()))
