"""Aggregate publisher raw UMI counts by patient, site, status and state."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with h5py.File(args.input) as h:
        fields = ["donor_id", "site_id", "cell_status", "annotation_coarse"]
        keys = tuple(h[f"obs/{field}/codes"][:] for field in fields)
        vocab = [h[f"obs/{field}/categories"].asstr()[:] for field in fields]
        encoded = np.ravel_multi_index(keys, tuple(map(len, vocab)))
        unique, ids = np.unique(encoded, return_inverse=True)
        labels = list(zip(*(values[codes] for values, codes in
                            zip(vocab, np.unravel_index(unique, tuple(map(len, vocab))), strict=True)),
                          strict=True))
        groups = pd.DataFrame(labels, columns=fields)
        groups.insert(0, "row", np.arange(len(groups)))
        groups["n_nuclei"] = np.bincount(ids)
        raw = h["raw/X"]
        n, genes = map(int, raw.attrs["shape"])
        assert n == len(ids)
        ptr = raw["indptr"][:].astype("int64")
        counts = np.zeros((len(groups), genes), dtype=np.int64)
        total = 0
        for start in range(0, n, 8192):
            stop = min(n, start + 8192)
            left, right = ptr[start], ptr[stop]
            values = raw["data"][left:right]
            assert np.isfinite(values).all() and (values >= 0).all()
            assert (values == np.floor(values)).all()
            umi = values.astype("int64")
            matrix = csr_matrix((umi, raw["indices"][left:right], ptr[start:stop+1] - left),
                                shape=(stop-start, genes))
            group_matrix = csr_matrix((np.ones(stop-start, dtype="int64"),
                                        (ids[start:stop], np.arange(stop-start))),
                                       shape=(len(groups), stop-start))
            chunk = group_matrix @ matrix
            for group in np.flatnonzero(np.diff(chunk.indptr)):
                a, b = chunk.indptr[group:group+2]
                counts[group, chunk.indices[a:b]] += chunk.data[a:b]
            total += int(umi.sum())
            if start % 65536 == 0:
                print(f"Processed {stop}/{n} nuclei", flush=True)
        groups["umi_sum"] = counts.sum(axis=1)
        assert int(counts.sum()) == total and int(groups.n_nuclei.sum()) == n
        groups.to_csv(args.out / "groups.tsv", sep="\t", index=False)
        pd.DataFrame({"column": np.arange(genes), "symbol": h["raw/var/_index"].asstr()[:],
                      "ensembl": h["raw/var/ENSEMBL"].asstr()[:]}).to_csv(
                          args.out / "genes.tsv", sep="\t", index=False)
        np.savez_compressed(args.out / "pseudobulk.npz", counts=counts)
    audit = dict(nuclei=n, genes=genes, groups=len(groups), umi_total=total,
                 patients=groups.donor_id.nunique(), sites=groups.site_id.nunique())
    (args.out / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit), flush=True)


if __name__ == "__main__":
    main()
