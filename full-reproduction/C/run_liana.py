"""Compute the two communication routes donor by donor from public integer UMI."""
import ast
import gzip
import hashlib
import itertools
import json
import sys
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import h5py
import liana as li
import numpy as np
import pandas as pd
import scanpy as sc
from openpyxl import load_workbook
from scipy import sparse

ROOT = Path(__file__).resolve().parent
PUBLIC = Path("data/cache/public_sources")
RNA = PUBLIC / "unpacked/snrna/GBM_space_snRNA.h5ad"
AUTH = PUBLIC / "unpacked/author/GBM_space_paper-75049439e7ee24ab4c10e5a807a3cadb5bddade0/code/6.MYELOID_SIGNALLING/Analysis"
DONORS = ["AT4", "AT5", "AT6", "AT10", "AT12", "AT14", "AT15"]
GROUP = "signalling_label"
ALIASES = {"Resident-TAMs": "Resident-Microglia TAMs", "Pericytes 1": "Pericytes", "Pericytes 2": "Pericytes",
           **{f"Endothelial ({x})": "Endothelial cells"
              for x in ["CNA-associated", "Other", "arteriole", "capillary", "venule"]}}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def atomic_json(path, value):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    temp.replace(path)


def strings(obs, key):
    field = obs[key]
    if isinstance(field, h5py.Dataset):
        return field.asstr()[:]
    codes = field["codes"][:]
    assert np.all(codes >= 0), key
    return field["categories"].asstr()[:][codes]


def script_definitions(route):
    name = {"gliosis": "6.1.sc_ccc_analysis_c2c_gliosis.py", "other": "6.2.sc_ccc_analysis_c2c_nongliosis.py"}[route]
    path = AUTH / name
    definitions_text = path.read_text().split("CCI_comparisons_TME = ", 1)[1]
    definitions_text = "CCI_comparisons_TME = " + definitions_text.split("adata = adata[adata.obs.donor_id.isin", 1)[0]
    assignments = {node.targets[0].id: ast.literal_eval(node.value)
                   for node in ast.parse(definitions_text).body if isinstance(node, ast.Assign)
                   and isinstance(node.targets[0], ast.Name)
                   and node.targets[0].id in {"CCI_comparisons_TME", "CCI_comparisons_GBM",
                                              "tme_ligand_niches", "gbm_receptor_niches", "donor_id_list"}}
    assert assignments["donor_id_list"] == DONORS
    tme = assignments["CCI_comparisons_TME"]
    ligands = sorted({state for niche in assignments["tme_ligand_niches"] for state in tme[niche]})
    gbm = assignments["CCI_comparisons_GBM"]
    targets = {donor: sorted({state for niche in assignments["gbm_receptor_niches"]
                             for state in gbm[f"sp_batch{donor}"].get(niche, [])}) for donor in DONORS}
    return path, ligands, targets


def definitions(route, out):
    path, script_ligands, script_targets = script_definitions(route)
    source = PUBLIC / "41586_2026_11234_MOESM5_ESM.xlsx"
    workbook = load_workbook(source, read_only=True, data_only=True)
    published_niche = "Gliosis-hypoxia" if route == "gliosis" else "Dev-like"
    sources, targets = set(), {}
    current_class = None
    for title, _, labels in list(workbook["Table S11"].values)[1:]:
        current_class = title or current_class
        if current_class == published_niche and labels:
            sources.update(labels.split(", "))
    patient = None
    for title, niche, labels in list(workbook["Table S12"].values)[1:]:
        patient = title or patient
        if niche == published_niche and patient in DONORS:
            targets[patient] = sorted(set(labels.split(", ")))
    workbook.close()
    assert set(targets) == set(DONORS) and sources
    canonical = {"Proliferatve TAMs":"Proliferative TAMs","Proliferatve T cells":"Proliferative T cells"}
    script_ligands = {canonical.get(s,s) for s in script_ligands}
    rows = []
    for donor in DONORS:
        for role, paper_items, script_items in [("source", sources, script_ligands),
                                                 ("target", set(targets[donor]), set(script_targets[donor]))]:
            rows.extend((donor,role,item,item in paper_items,item in script_items)
                        for item in sorted(paper_items | script_items))
    pd.DataFrame(rows,columns=["donor","role","state","in_published_table","in_public_script"]).to_csv(
        out/"group_definition_audit.tsv",sep="\t",index=False)
    return path, source, sorted(sources), targets


def matrix(h5, rows, column_projection, n_symbols):
    """Read selected CSR rows in contiguous blocks, then combine duplicate symbols."""
    csr = h5["X"]
    ptr = csr["indptr"][:]
    chunks = []
    for start in range(0, int(csr.attrs["shape"][0]), 2048):
        chosen = rows[(rows >= start) & (rows < start+2048)]
        if not len(chosen):
            continue
        end = int(chosen[-1]) + 1
        start = int(chosen[0])
        sl = slice(ptr[start], ptr[end])
        chunk = sparse.csr_matrix((csr["data"][sl], csr["indices"][sl], ptr[start:end+1]-ptr[start]),
                                  shape=(end-start, n_symbols))[chosen-start]
        if not np.all(np.isfinite(chunk.data) & (chunk.data >= 0) & (chunk.data == np.floor(chunk.data))):
            raise ValueError("Input X failed integer UMI audit")
        chunks.append(chunk @ column_projection)
    return sparse.vstack(chunks, format="csr")


def main():
    route = sys.argv[1]
    out = ROOT / f"liana-{route}"
    path, supplement, ligands, targets = definitions(route, out)
    publisher = pd.read_csv(PUBLIC / "publisher-files.tsv", sep="\t")
    publisher.loc[publisher.file.isin(["GBM_space_snRNA.tar.gz", "author_code.tar.gz", "paper.pdf", supplement.name])].to_csv(
        out / "publisher-inputs.tsv", sep="\t", index=False)
    resource = li.resource.select_resource("consensus")
    resource.to_csv(out / "resource.tsv", sep="\t", index=False)
    config = dict(route=route, donors=DONORS, source=str(RNA), matrix="X", author_sha=sha(path), grouping="publication Tables S11-S12", supplement_sha=sha(supplement),
                  publisher_manifest_sha=sha(PUBLIC / "publisher-files.tsv"), script_sha=sha(Path(__file__)),
                  versions={k: version(k) for k in ["liana","anndata","numpy","scanpy"]},
                  scoring="public X integer UMI; sum duplicate HGNC symbols; normalize_total to 10000 and natural log1p before LIANA",
                  min_cells=5, expr_prop=.05, n_perms=1000, seed=0, n_jobs=2,
                  aliases=ALIASES, resource_sha=sha(out / "resource.tsv"), sources=ligands, targets=targets)
    atomic_json(out / "config.json", config)
    config_sha = sha(out / "config.json")
    with h5py.File(RNA, "r") as h:
        obs = pd.DataFrame({name: strings(h["obs"], name) for name in
                            ["donor_id","cell_id","site_id","sample","cell_status","annotation_granular"]})
        assert obs.cell_id.is_unique
        obs[GROUP] = obs.annotation_granular.replace(ALIASES)
        symbols = h["var/SYMBOL"].asstr()[:]
        symbol_idx, unique = pd.factorize(symbols)
        assert all(symbols) and min(symbol_idx) == 0
        projection = sparse.csr_matrix((np.ones(len(symbols), dtype=np.float32),
            (np.arange(len(symbols)), symbol_idx)), shape=(len(symbols), len(unique)))
        pd.DataFrame({"symbol":symbols, "source_col":np.arange(len(symbols)), "merged_col":symbol_idx}).to_csv(
            out / "gene_index.tsv", sep="\t", index=False)
        for donor in DONORS:
            stage = out / donor
            stage.mkdir(exist_ok=True)
            receipt = stage / "done.json"
            edges_path = stage / "edges.tsv.gz"
            if receipt.exists() and edges_path.exists():
                previous = json.loads(receipt.read_text())
                inputs = {"input_sha": stage / "umi.h5ad", "normalized_sha": stage / "normalized.h5ad",
                          "edges_sha": edges_path}
                if previous["config_sha"] == config_sha and all(
                    file.exists() and previous.get(key) == sha(file) for key, file in inputs.items()
                ):
                    pd.read_csv(edges_path, sep="\t", nrows=1)
                    print("verified resume", donor, flush=True)
                    continue
            selected = obs.loc[obs.donor_id.eq(donor) & (
                (obs[GROUP].isin(ligands) & obs.cell_status.eq("TME")) |
                (obs[GROUP].isin(targets[donor]) & obs.cell_status.eq("Malignant")))].copy()
            sizes = selected.groupby([GROUP, "cell_status", "site_id", "sample", "annotation_granular"]).size()
            sizes.rename("n").to_csv(stage / "groups.tsv", sep="\t")
            available = selected[GROUP].value_counts()
            pairs = pd.DataFrame(itertools.product(ligands, targets[donor]), columns=["source","target"])
            for arm in ["source","target"]:
                pairs[f"{arm}_n"] = pairs[arm].map(available).fillna(0).astype(int)
            pairs["eligible"] = pairs[["source_n","target_n"]].ge(5).all(axis=1)
            pairs.to_csv(stage / "pairs.tsv", sep="\t", index=False)
            print(route, donor, "cells", len(selected), "pairs", pairs.eligible.sum(), flush=True)
            assert pairs.eligible.any()
            x = matrix(h, selected.index.to_numpy(), projection, len(symbols))
            selected[GROUP] = selected[GROUP].astype("category")
            selected.index = selected.cell_id
            data = ad.AnnData(x, obs=selected, var=pd.DataFrame(index=unique))
            input_path = stage / "umi.h5ad"
            temp_path = stage / "umi.tmp.h5ad"
            data.write_h5ad(temp_path, compression="gzip")
            temp_path.replace(input_path)
            sc.pp.normalize_total(data, target_sum=1e4)
            sc.pp.log1p(data)
            scoring_path = stage / "normalized.h5ad"
            scoring_tmp = stage / "normalized.tmp.h5ad"
            data.write_h5ad(scoring_tmp, compression="gzip")
            scoring_tmp.replace(scoring_path)
            edges = li.mt.rank_aggregate(data, groupby=GROUP, groupby_pairs=pairs.loc[pairs.eligible, ["source","target"]],
                   resource_name="consensus", expr_prop=.05, min_cells=5, n_perms=1000, seed=0,
                   n_jobs=2, return_all_lrs=False, use_raw=False, inplace=False, verbose=True)
            assert not edges.empty and np.isfinite(edges["magnitude_rank"]).all()
            edges.insert(0, "donor_id", donor)
            with gzip.GzipFile(filename=stage / "edges.tmp.gz", mode="wb", mtime=0) as stream:
                stream.write(edges.to_csv(sep="\t", index=False).encode())
            (stage / "edges.tmp.gz").replace(edges_path)
            atomic_json(receipt, dict(config_sha=config_sha, edges_sha=sha(edges_path),
                                     input_sha=sha(input_path), normalized_sha=sha(scoring_path), n_cells=len(selected), n_edges=len(edges)))
            print(route, donor, "edges", len(edges), flush=True)
    atomic_json(out / "done.json", {"config_sha":config_sha, "donors": DONORS,
                                    "receipts":{d:sha(out / d / "done.json") for d in DONORS}})


if __name__ == "__main__":
    main()
