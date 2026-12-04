"""Audit site-confirmed Xenium specimens and paired direct-count contrasts."""
import argparse
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
VERIFIED = ROOT / "full-reproduction/B/verification"
CONTRASTS = {"HILPDA": ("Hypoxic", "AC-progenitor-like"),
             "BNIP3L": ("Hypoxic", "AC-progenitor-like"),
             "VEGFA": ("Hypoxic", "AC-progenitor-like"),
             "AKAP12": ("Hypoxic", "AC-progenitor-like"),
             "ANXA2": ("Hypoxic", "AC-progenitor-like"),
             "AQP4": ("AC-gliosis-like", "AC-progenitor-like"),
             "SLC1A3": ("AC-gliosis-like", "AC-progenitor-like"),
             "ALDH1L1": ("AC-gliosis-like", "AC-progenitor-like")}


def read(path):
    return pd.read_csv(path, sep="\t", dtype={"panel": str})


def save(frame, path):
    frame.to_csv(path, sep="\t", index=False, na_rep="NA")


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    sample = read(ROOT / "data/sample_map.tsv")
    xenium = sample.query("modality == 'xenium'")[["patient", "site", "section", "matched_paper_site"]]
    sections = read(VERIFIED / "xenium_cells_denominators.tsv")
    assert not sections.duplicated(["specimen", "panel"]).any()
    sections = sections.merge(xenium.drop_duplicates(), left_on=["patient", "specimen"],
                              right_on=["patient", "section"], how="left", validate="many_to_one")
    vis = sample.query("modality == 'visium' and matched_paper_site == True")
    same_site = vis.groupby(["patient", "site"]).section.agg(lambda x: " | ".join(sorted(x.unique())))
    sections = sections.join(same_site.rename("visium_sections_same_site"), on=["patient", "site"])
    sections["same_site_confirmed"] = sections.matched_paper_site.eq(True) & sections.visium_sections_same_site.notna()
    sections["histology_registration"] = "unavailable_in_verified_cell_table"
    save(sections, out / "S11-registration.tsv")
    markers = read(VERIFIED / "xenium_cell_type_markers.tsv")
    keys = ["patient", "specimen", "panel"]
    markers = markers.merge(sections[keys + ["site", "same_site_confirmed"]], on=keys, validate="many_to_one")
    indexed = markers.set_index(keys + ["gene", "cell_type"], verify_integrity=True)
    pairs, exclusions = [], []
    for row in sections.itertuples():
        for gene, (test, reference) in CONTRASTS.items():
            key = (row.patient, row.specimen, row.panel, gene)
            info = dict(patient=row.patient, site=row.site, specimen=row.specimen, panel=row.panel,
                        gene=gene, test=test, reference=reference)
            if not row.same_site_confirmed:
                reason = "no_confirmed_visium_site"
            elif gene not in row.genes_present.split(" | "):
                reason = "gene_absent_in_panel"
            elif not all((*key, label) in indexed.index for label in (test, reference)):
                reason = "missing_cell_type"
            else:
                a, b = (indexed.loc[(*key, label)] for label in (test, reference))
                for label, arm in (("test", a), ("reference", b)):
                    for metric in ("n", "positive", "molecules", "denominator"):
                        info[f"{label}_{metric}"] = arm[metric]
                pairs.append(info)
                continue
            exclusions.append(dict(**info, reason=reason))
    paired = pd.DataFrame(pairs)
    save(paired, out / "S11-specimen-pairs.tsv")
    save(pd.DataFrame(exclusions), out / "S11-exclusions.tsv")
    metrics = [name for name in paired if name.startswith(("test_", "reference_"))]
    patient = paired.groupby(["panel", "gene", "patient"])[metrics].sum().reset_index()
    patient["test_per_10000"] = 1e4 * patient.test_molecules / patient.test_denominator
    patient["reference_per_10000"] = 1e4 * patient.reference_molecules / patient.reference_denominator
    patient["difference"] = patient.test_per_10000 - patient.reference_per_10000
    save(patient, out / "S11-patient-pairs.tsv")
    loo = []
    for (panel, gene), rows in patient.groupby(["panel", "gene"]):
        for excluded in ["none", *rows.patient]:
            retained = rows.loc[rows.patient.ne(excluded), "difference"]
            loo.append(dict(panel=panel, gene=gene, excluded=excluded, patients=len(retained),
                            mean_difference=retained.mean(), positive=int(retained.gt(0).sum())))
    save(pd.DataFrame(loo), out / "S11-leave-one-out.tsv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
