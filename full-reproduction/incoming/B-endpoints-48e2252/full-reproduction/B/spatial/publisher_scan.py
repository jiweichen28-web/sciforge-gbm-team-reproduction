"""直接读取公开 Visium H5AD，重建空间输入清单、病理分母和距离。"""
from itertools import permutations
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree
import yaml

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
SOURCE = ROOT / "data/cache/public_sources"
CONFIG = yaml.safe_load((ROOT / "config/analysis.yaml").read_text())["spatial"]
FOCUS = ["pseudopalisade", "necrosis", "perinecrotic", "cellular"]


def load(path):
    a = ad.read_h5ad(path, backed="r")
    try:
        obs = a.obs.copy()
        var = a.var.copy()
        spatial = a.obsm["spatial"].copy()
        spatial_key, = a.uns["spatial"]
        d = a.uns["spatial"][spatial_key]["scalefactors"]["spot_diameter_fullres"]
    finally:
        a.file.close()
    with h5py.File(path) as f:
        x = f["X"]
        matrix = csr_matrix((x["data"][:], x["indices"][:], x["indptr"][:]),
                            shape=tuple(x.attrs["shape"]))
    return obs, var, spatial, spatial_key, d, matrix


def features(var, matrix, kind):
    selected = var.feature_types.eq(kind).to_numpy()
    return pd.DataFrame(matrix[:, selected].toarray(), columns=var.index[selected])


def main():
    denominators, pathology, neighbors, network, all_matches = [], [], [], [], []
    sections = sorted((SOURCE / "unpacked/visium/anndata").glob("*.h5ad"))
    assert len(sections) == 97
    for path in sections:
        obs, var, pixels, spatial_key, diameter_px, matrix = load(path)
        use = obs.in_tissue.eq(1).to_numpy()
        assert obs.index.is_unique and obs.sample_name.nunique() == 1
        assert not obs.loc[use, ["array_row", "array_col"]].duplicated().any()
        obs, pixels, matrix = obs.loc[use], pixels[use], matrix[use]
        xy = pixels * (55 / float(diameter_px))
        geometry_verified = spatial_key == path.stem == obs.sample_name.iloc[0]
        section, patient = path.stem, path.stem.split("-")[0]
        states = features(var, matrix, "Cell state abundances")
        six = states.reindex(columns=CONFIG["states"].values())
        denom = six.sum(axis=1, min_count=6)
        ratio = six.iloc[:, 0].div(denom.where(denom.gt(0)))
        hist = features(var, matrix, "Histopath annotation overlap")
        regions = hist.reindex(columns=CONFIG["regions"].values())
        regions.columns = list(CONFIG["regions"])
        regions = regions.where(regions.ge(-2e-15) & regions.le(1 + 2e-15))
        genes = var.feature_types.eq("Gene Expression").to_numpy()
        depth = np.asarray(matrix[:, genes].sum(axis=1)).ravel()
        markers = {}
        for gene in CONFIG["marker_genes"]:
            idx = genes & (var.index == gene)
            if idx.any():
                values = np.asarray(matrix[:, idx].sum(axis=1)).ravel()
                markers[gene] = pd.Series(values).div(pd.Series(depth).where(depth > 0)) * 10000
        denominators.append(dict(patient=patient, section=section, spots=len(obs), genes=int(genes.sum()),
                                 states=states.shape[1], pathology_columns=hist.shape[1], pixel_diameter=diameter_px,
                                 zero_umi=int((depth == 0).sum()), missing_six=int(denom.isna().sum()),
                                 zero_six=int(denom.eq(0).sum()), sample=obs["sample"].iloc[0],
                                 obs_sample_name=obs.sample_name.iloc[0], embedded_spatial_key=spatial_key))
        for threshold in [.75, .90]:
            hits = regions.ge(threshold)
            for rule in ["exclusive", "overlap"]:
                eligible = hits if rule == "overlap" else hits & hits.sum(axis=1).eq(1).to_numpy()[:, None]
                for region in FOCUS:
                    group = eligible[region]
                    value = ratio[group]
                    row = dict(patient=patient, section=section, threshold=threshold, rule=rule, region=region,
                               covered=bool(CONFIG["regions"][region] in hist), selected=int(group.sum()),
                               valid=int(value.count()), ratio_sum=value.sum(), depth_sum=depth[group].sum(),
                               zero_six=int((group & denom.eq(0)).sum()))
                    for g, expression in markers.items():
                        row[g + "_sum"] = expression[group].sum()
                        row[g + "_n"] = expression[group].count()
                    pathology.append(row)
                if threshold == .9 and rule == "exclusive" and geometry_verified:
                    cases = np.flatnonzero(eligible.necrosis & ratio.notna())
                    controls = np.flatnonzero(eligible.cellular & ratio.notna())
                    if len(cases) and len(controls):
                        distances, ix = cKDTree(xy[controls]).query(xy[cases])
                        matched = controls[ix]
                        for i, j, dist in zip(cases, matched, distances, strict=True):
                            all_matches.append((patient, section, obs.index[i], obs.index[j], dist,
                                                ratio.iloc[i], ratio.iloc[j]))
                        neighbors.append((patient, section, len(cases), len(controls), len(set(matched)),
                                          np.median(distances), (ratio.iloc[cases].to_numpy() -
                                                                 ratio.iloc[matched].to_numpy()).mean()))
        if not geometry_verified:
            print(section, "坐标元数据键待核", spatial_key, obs.sample_name.iloc[0], flush=True)
            continue
        niche = features(var, matrix, "Spatial niche abundances")
        active = {c: xy[niche[c].ge(niche[c].median()) & niche[c].gt(4)] for c in niche}
        trees = {c: cKDTree(points) for c, points in active.items() if len(points)}
        for first, second in permutations(trees, 2):
            distance, _ = trees[second].query(active[first])
            lower = distance[distance <= np.quantile(distance, .25)]
            network.append((patient, section, first, second, len(distance), len(active[second]),
                            len(lower), float(lower.mean())))
        print(section, len(obs), hist.shape[1], flush=True)
    tables = {
        "section_denominators": pd.DataFrame(denominators),
        "pathology_sections": pd.DataFrame(pathology),
        "nearest_core_section": pd.DataFrame(neighbors, columns=[
            "patient", "section", "core_n", "cellular_n", "controls_used", "median_um", "average_delta"]),
        "nearest_core_spots": pd.DataFrame(all_matches, columns=[
            "patient", "section", "core_spot_id", "cellular_spot_id", "distance_um", "core_ratio", "cellular_ratio"]),
        "portal_niche_distance": pd.DataFrame(network, columns=[
            "patient", "section", "source", "target", "source_n", "target_n", "lower_quartile_n", "mean_um"]),
    }
    for name, table in tables.items():
        table.to_csv(OUT / (name + ".tsv"), sep="\t", index=False, na_rep="NA")


if __name__ == "__main__":
    main()
