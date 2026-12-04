"""Rebuild S04, S08 and L01 from published nuclei metadata and Visium H5AD."""
import argparse
import gzip
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.spatial.distance import jensenshannon

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "spatial"))
from publisher_scan import CONFIG, ROOT, SOURCE, features, load


def read(path):
    return pd.read_csv(ROOT / path, sep="\t")


def save(frame, path):
    frame.to_csv(path, sep="\t", index=False, na_rep="NA")


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    maps = read("data/sample_map.tsv")
    vis = maps.query("modality == 'visium'").set_index("section", verify_integrity=True)
    rna = read("data/cache/prepared/rna_obs.tsv.gz")
    assert rna.cell_id.is_unique
    rna = rna.merge(maps.query("modality == 'snRNA' and matched_paper_site == True")
                    [["patient", "site", "library"]].drop_duplicates(),
                    left_on=["donor_id", "site_id", "sample"], right_on=["patient", "site", "library"],
                    how="left", validate="many_to_one", indicator=True)
    dictionary = read("data/paper_state_dictionary.tsv").dropna(subset=["visium_label"])
    myeloid = dictionary.query("coarse == 'Myeloid'").visium_label.tolist()
    assert myeloid and len(myeloid) == len(set(myeloid))
    malignant = dictionary.query("cell_status == 'Malignant'")[["fine", "coarse", "visium_label"]]
    fine_map = malignant.set_index("fine", verify_integrity=True).visium_label
    rna_ok = rna.query("_merge == 'both' and cell_status == 'Malignant'").copy()
    rna_ok["state"] = rna_ok.annotation_granular.map(fine_map)
    assert rna_ok.state.notna().all()
    count = rna_ok.groupby(["patient", "site", "state"]).size()
    audit = rna.groupby(["donor_id", "site_id", "_merge"], observed=True).size()
    save(audit.rename("nuclei").reset_index(), out / "S04-rna-keys.tsv")
    paths = sorted((SOURCE / "unpacked/visium/anndata").glob("*.h5ad"))
    assert set(vis.index) == {path.stem for path in paths}
    sites, sections, coverage, regions = [], [], [], []
    first = True
    with gzip.GzipFile(out / "S08-L01-spots.tsv.gz", "wb", mtime=0) as spotfile:
        for path in paths:
            obs, var, _, embedded, _, matrix = load(path)
            meta = vis.loc[path.stem]
            assert obs.index.is_unique and obs.sample_name.nunique() == 1
            use = obs.in_tissue.eq(1).to_numpy()
            obs, matrix = obs.loc[use], matrix[use]
            patient, site = meta.patient, meta.site
            states = features(var, matrix, "Cell state abundances")
            assert states.columns.is_unique
            key_ok = bool(meta.matched_paper_site and obs.sample_name.iloc[0] == path.stem)
            sections.append(dict(patient=patient, site=site, section=path.stem, spots=len(obs),
                                 site_key_confirmed=key_ok, embedded_key_matches=embedded == path.stem))
            if key_ok:
                present = malignant.visium_label[malignant.visium_label.isin(states)].tolist()
                totals = states[present].sum()
                sites.extend((patient, site, path.stem, state, value) for state, value in totals.items())
            spots = pd.DataFrame(dict(patient=patient, site=site, section=path.stem, spot_id=obs.index,
                                      array_row=obs.array_row.to_numpy(), array_col=obs.array_col.to_numpy()))
            gene_cols = var.feature_types.eq("Gene Expression").to_numpy()
            depth = np.asarray(matrix[:, gene_cols].sum(axis=1)).ravel()
            assert (np.isfinite(depth) & (depth >= 0)).all()
            spots["umi"] = depth.astype("int64")
            spots["zero_umi"] = depth == 0
            six = states.reindex(columns=CONFIG["states"].values())
            for label, column in zip(CONFIG["states"], six, strict=True):
                spots["state_" + label] = six[column]
            six_sum = six.sum(axis=1, min_count=6)
            spots["six_state_sum"] = six_sum
            spots["six_state_status"] = np.select([six_sum.isna(), six_sum.eq(0)],
                                                  ["missing", "zero"], default="positive")
            absent_genes = []
            for gene in CONFIG["marker_genes"]:
                cols = gene_cols & (var.index == gene)
                if cols.any():
                    spots[gene] = np.asarray(matrix[:, cols].sum(axis=1)).ravel().astype("int64")
                else:
                    absent_genes.append(gene)
                    spots[gene] = np.nan
            overlap = features(var, matrix, "Histopath annotation overlap")
            hist = overlap.reindex(columns=CONFIG["regions"].values()).set_axis(CONFIG["regions"], axis=1)
            hist = hist.where(hist.ge(-2e-15) & hist.le(1 + 2e-15))
            for region in hist:
                spots["overlap_" + region] = hist[region]
            my = states.reindex(columns=myeloid)
            spots["myeloid_sum"] = my.sum(axis=1, min_count=1)
            for state in my:
                spots[state] = my[state]
            expected = [s for s in my if s in states]
            coverage.append(dict(section=path.stem, patient=patient, spots=len(spots),
                                 zero_umi=int(spots.zero_umi.sum()), zero_six=int(six_sum.eq(0).sum()),
                                 missing_six=int(six_sum.isna().sum()), markers_absent=" | ".join(absent_genes),
                                 histology_absent=" | ".join(c for c in CONFIG["regions"].values() if c not in overlap),
                                 myeloid_present=" | ".join(expected)))
            region_rows = []
            for cutoff in (.75, .90):
                hit = hist.ge(cutoff)
                for rule, selected in (("overlap", hit), ("exclusive", hit & hit.sum(axis=1).eq(1).to_numpy()[:, None])):
                    for region in selected:
                        keep = selected[region]
                        n = int(keep.sum())
                        denom = spots.myeloid_sum[keep]
                        for state in myeloid:
                            values = my[state][keep]
                            ratio = values.div(denom.where(denom.gt(0)))
                            region_rows.append(dict(patient=patient, section=path.stem, cutoff=cutoff, rule=rule,
                                                    region=region, state=state, selected=n, valid=int(ratio.count()),
                                                    sum_fraction=ratio.sum(min_count=1)))
            regions.extend(region_rows)
            spotfile.write(spots.to_csv(sep="\t", index=False, na_rep="NA", header=first).encode())
            first = False
            print(path.stem, len(spots), flush=True)
    save(pd.DataFrame(sections), out / "S04-section-keys.tsv")
    save(pd.DataFrame(coverage), out / "S08-coverage.tsv")
    regional = pd.DataFrame(regions)
    save(regional, out / "L01-section-regions.tsv")
    # Fix the denominator to the same myeloid vocabulary in both regions and all sections.
    # Restrict the primary analysis to fully covered sections before aggregating within patient.
    complete = {r["section"] for r in coverage if len(r["myeloid_present"].split(" | ")) == len(myeloid)}
    primary = regional[regional.section.isin(complete)]
    grouped = primary.groupby(["patient", "cutoff", "rule", "region", "state"])[["valid", "sum_fraction"]].sum()
    grouped["mean_fraction"] = grouped.sum_fraction.div(grouped.valid.where(grouped.valid.ge(20)))
    save(grouped.reset_index(), out / "L01-patient-regions.tsv")
    site_frame = pd.DataFrame(sites, columns=["patient", "site", "section", "state", "abundance"])
    comparisons, compositions = [], []
    for (patient, site), records in site_frame.groupby(["patient", "site"]):
        if (patient, site) not in count.index.droplevel("state"):
            continue
        sections_n = records.section.nunique()
        wide = records.pivot(index="section", columns="state", values="abundance").dropna(axis=1)
        nuclei = count.loc[(patient, site)].reindex(wide.columns, fill_value=0)
        intensity = wide.sum()
        if not (nuclei.sum() and intensity.sum()):
            continue
        rna_fraction, vis_fraction = nuclei / nuclei.sum(), intensity / intensity.sum()
        comparisons.append(dict(patient=patient, site=site, sections=sections_n, common_states=len(nuclei),
                                matched_rna_n=int(nuclei.sum()), all_malignant_rna_n=int(count.loc[(patient, site)].sum()),
                                visium_abundance=intensity.sum(), js_distance_base2=jensenshannon(rna_fraction, vis_fraction, base=2),
                                total_variation=(rna_fraction - vis_fraction).abs().sum() / 2))
        for state in wide:
            compositions.append((patient, site, state, nuclei[state], intensity[state], rna_fraction[state], vis_fraction[state]))
    save(pd.DataFrame(comparisons), out / "S04-site-distance.tsv")
    save(pd.DataFrame(compositions, columns=["patient", "site", "state", "rna_n", "visium_sum",
                                            "rna_fraction", "visium_fraction"]), out / "S04-site-composition.tsv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
