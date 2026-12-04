"""Audit released Xenium counts and overlap with the local public atlas, without fitting a model."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
import zarr


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("xenium", type=Path)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("atlas", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    a = parser.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    features = pd.read_csv(a.atlas/"genes.tsv", sep="\t")
    atlas_counts = np.load(a.atlas/"pseudobulk.npz")["counts"].sum(axis=0)
    ids = set(features.ensembl)
    detected = set(features.loc[atlas_counts > 0,"ensembl"])
    rows, overlap = [], []
    for spec in pd.read_csv(a.inputs,sep="\t").itertuples():
        path = a.xenium/spec.section_file
        with path.open("rb") as f:
            assert hashlib.file_digest(f,"sha256").hexdigest() == spec.sha256
        with zarr.storage.ZipStore(str(path),mode="r") as store:
            h = zarr.open_group(store=store,mode="r")
            x = h["X"]
            gene = h["var/gene_ids"][:]
            n, m = x.attrs["shape"]
            assert (n,m)==(spec.cells,spec.features) and len(gene)==m
            assert len(np.unique(gene)) == len(gene)
            shared = np.isin(gene, list(ids))
            active = np.isin(gene, list(detected))
            values = x["data"][:]
            assert np.isfinite(values).all() and (values>=0).all() and np.equal(values,np.floor(values)).all()
            matrix = csr_matrix((values, x["indices"][:], x["indptr"][:]),shape=(n,m))
            total = np.asarray(matrix.sum(axis=1,dtype="int64")).ravel()
            available = np.asarray(matrix[:, shared].sum(axis=1,dtype="int64")).ravel()
            gfp_column, = np.flatnonzero(gene=="EGFP")
            egfp = matrix[:,gfp_column].toarray().ravel()
            engrafted = h["obs/engrafted"][:]
            assert len(engrafted) == n
            for group, select in [("all",np.ones(n,dtype=bool)),("engrafted",engrafted),
                                  ("other",~engrafted)]:
                for threshold in (0,150,300):
                    keep = select & (total > threshold)
                    den = total[keep].sum()
                    rows.append((path.name,group,threshold,int(keep.sum()),int(den),
                                 int(available[keep].sum()),int((egfp[keep]>0).sum())))
            overlap.append((path.name,n,m,int(shared.sum()),int(active.sum()),
                            int(np.count_nonzero(np.asarray(matrix.sum(axis=0)).ravel())),
                            int(np.count_nonzero(total!=h["obs/total_counts"][:]))))
    pd.DataFrame(rows,columns=["section","published_group","strict_umi_threshold","cells","umi",
                               "atlas_shared_umi","egfp_detected_cells"]).to_csv(
                                   a.out/"depth_sensitivity.tsv",sep="\t",index=False)
    pd.DataFrame(overlap,columns=["section","cells","xenium_features","shared_ensembl",
                                  "detected_atlas_shared","xenium_detected",
                                  "metadata_umi_disagreement_cells"]).to_csv(
                                      a.out/"feature_overlap.tsv",sep="\t",index=False)
    print(f"{len(overlap)} verified Xenium sections; {sum(r[1] for r in overlap)} cells")


if __name__ == "__main__":
    main()
