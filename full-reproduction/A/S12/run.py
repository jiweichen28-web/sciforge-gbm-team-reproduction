"""Compare direct marker UMI in each malignant state versus the same site's other states."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

GENES = ["AKAP12", "ALDH1L1", "ANXA2", "AQP4", "BNIP3L", "HILPDA", "SLC1A3", "VEGFA"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pseudobulk", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    groups = pd.read_csv(a.pseudobulk/"groups.tsv", sep="\t")
    genes = pd.read_csv(a.pseudobulk/"genes.tsv", sep="\t")
    data = np.load(a.pseudobulk/"pseudobulk.npz")["counts"]
    assert np.array_equal(groups.umi_sum, data.sum(axis=1))
    raw = {g: data[:, genes.loc[genes.symbol.eq(g), "column"]].sum(axis=1) for g in GENES}
    assert set(GENES) <= set(genes.symbol)
    frame = groups.join(pd.DataFrame(raw))
    records = []
    for (patient, site), block in frame[frame.cell_status.eq("Malignant")].groupby(["donor_id","site_id"]):
        for row in block.itertuples():
            other_n = block.n_nuclei.sum() - row.n_nuclei
            other_total = block.umi_sum.sum() - row.umi_sum
            if row.umi_sum <= 0 or other_total <= 0:
                continue
            for gene in GENES:
                n1 = getattr(row, gene)
                n0 = block[gene].sum() - n1
                delta = 1e6*(n1/row.umi_sum - n0/other_total)
                records.append((patient, site, row.annotation_coarse, gene, row.n_nuclei,
                                other_n, n1, n0, row.umi_sum, other_total, delta))
    output = pd.DataFrame(records, columns=["patient","site","state","gene","target_n","other_n",
                         "target_gene_umi","other_gene_umi","target_total_umi","other_total_umi","delta_cpm"])
    output.to_csv(a.out/"site_marker_effects.tsv", sep="\t", index=False)
    print(f"{len(output)} site-state-marker contrasts, {output.patient.nunique()} patients")


if __name__ == "__main__":
    main()
