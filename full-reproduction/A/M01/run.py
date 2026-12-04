"""Calculate all feature mean contrasts in the paired publisher metacell matrices."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd


def totals(h, codes, group_n):
    matrix = h["X"]
    result = np.zeros((group_n, matrix.shape[1]), dtype="float64")
    for start in range(0, matrix.shape[0], 256):
        stop = start + 256
        block = matrix[start:stop]
        assert np.isfinite(block).all()
        groups = codes[start:stop]
        for code in np.unique(groups):
            if code >= 0:
                result[code] += block[groups == code].sum(axis=0, dtype="float64")
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    dictionary = pd.read_csv("handoff/state-dictionary-v1.tsv", sep="\t")
    malignant = set(dictionary.loc[dictionary.cell_status == "Malignant", "coarse"])
    rna_path = args.source / "rna_metacell_scdori_11_03_24.h5ad"
    atac_path = args.source / "genescore_metacell_scdori_11_03_24.h5ad"
    with h5py.File(rna_path) as rna, h5py.File(atac_path) as atac:
        ids = [pd.Index(h["obs/_index"].asstr()[:]) for h in (rna, atac)]
        assert all(i.is_unique for i in ids)
        order = ids[0].get_indexer(ids[1])
        assert len(order) == len(ids[0]) and (order >= 0).all()
        metadata = pd.Series(ids[0]).str.split("|", regex=False, expand=True)
        assert metadata.shape[1] == 4 and metadata.notna().all().all()
        metadata.columns = ["ordinal", "state", "library", "patient"]
        keep = metadata.state.isin(malignant)
        selected = metadata.loc[keep]
        keys = pd.MultiIndex.from_frame(selected[["patient", "state"]])
        codes, groups = pd.factorize(keys, sort=True)
        counts = np.bincount(codes)
        row_codes = np.full(len(metadata), -1)
        row_codes[keep] = codes
        genes = [pd.Index(h["var/_index"].asstr()[:]) for h in (rna, atac)]
        assert all(g.is_unique for g in genes)
        common = genes[0].intersection(genes[1])
        values = [totals(rna, row_codes, len(groups)), totals(atac, row_codes[order], len(groups))]
    print("Full matrices read and checked", flush=True)
    group_patients, group_states = [groups.get_level_values(i) for i in (0, 1)]
    records = []
    for patient in ["pooled", *sorted(set(group_patients))]:
        applicable = np.ones(len(groups), dtype=bool) if patient == "pooled" else group_patients == patient
        for state in sorted(malignant):
            target = applicable & (group_states == state)
            other = applicable & ~target
            n1, n0 = counts[target].sum(), counts[other].sum()
            if not n1 or not n0:
                continue
            deltas = [v[target].sum(axis=0)/n1 - v[other].sum(axis=0)/n0 for v in values]
            records.append(pd.DataFrame({"patient": patient, "state": state, "gene": common,
                                         "target_n": n1, "other_n": n0,
                                         "rna_delta": deltas[0][genes[0].get_indexer(common)],
                                         "atac_delta": deltas[1][genes[1].get_indexer(common)]}))
    pd.concat(records, ignore_index=True).to_csv(args.out / "paired_effects.tsv.gz", sep="\t",
                                                index=False, compression={"method":"gzip","mtime":0})
    selected.groupby(["patient", "library", "state"]).size().rename("paired_n").to_csv(
        args.out / "coverage.tsv", sep="\t")
    audit = {"pairs": len(metadata), "malignant_pairs": len(selected),
             "patients": selected.patient.nunique(), "rna_features": len(genes[0]),
             "atac_features": len(genes[1]), "common_features": len(common),
             "contrast_groups": len(records)}
    (args.out / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit), flush=True)


if __name__ == "__main__":
    main()
