"""用完整核 ID 重算 Fig. 1d 和同患者部位差异。"""
import csv
import gzip
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from statistics import median

ROOT = Path("roles/A/results")


def read(handle):
    return csv.DictReader(handle, delimiter="\t")


def save(name, fields, rows):
    with (ROOT / f"{name}.tsv").open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def main():
    ROOT.mkdir(parents=True, exist_ok=True)
    with Path("handoff/state-dictionary-v1.tsv").open() as handle:
        dictionary = list(read(handle))
    labels = {r["fine"]: (r["cell_status"], r["coarse"]) for r in dictionary}
    assert len(labels) == len(dictionary)
    assert {r["version"] for r in dictionary} == {"v1"}
    with Path("data/sample_map.tsv").open() as handle:
        mapped = [(r["patient"], r["site"], r["library"], int(float(r["records"])),
                   r["matched_paper_site"]) for r in read(handle) if r["modality"] == "snRNA"]
    expected = {(p, s, lib): (n, match) for p, s, lib, n, match in mapped}
    assert len(expected) == len(mapped) == len({lib for _, _, lib in expected})
    assert all(s.startswith(p + "-") for p, s, _ in expected)

    ids = set()
    barcodes = set()
    libraries = Counter()
    library_labels = Counter()
    site_labels = Counter()
    problems = Counter()
    rows = 0
    with gzip.open("data/cache/prepared/rna_obs.tsv.gz", "rt") as handle:
        for r in read(handle):
            rows += 1
            cid, barcode = r["cell_id"], r["barcode"]
            key = r["donor_id"], r["site_id"], r["sample"]
            status, coarse, fine = r["cell_status"], r["annotation_coarse"], r["annotation_granular"]
            problems["missing_required"] += any(v in {"", "NA", "NaN"} for v in r.values())
            problems["duplicate_cell_id_rows"] += cid in ids
            problems["id_format_mismatch"] += cid != f"{key[2]}#{barcode}"
            problems["patient_site_mismatch"] += not key[1].startswith(key[0] + "-")
            problems["unmatched_nuclei"] += key not in expected
            problems["coarse_fine_status_mismatch"] += labels.get(fine) != (status, coarse)
            ids.add(cid)
            barcodes.add(barcode)
            libraries[key] += 1
            library_labels[*key, status, coarse, fine] += 1
            site_labels[*key[:2], status, coarse, fine] += 1

    save("library_audit", "patient site library observed expected delta matched_paper_site",
         ((p, s, lib, libraries[p, s, lib], expected.get((p, s, lib), (0, ""))[0],
           libraries[p, s, lib] - expected.get((p, s, lib), (0, ""))[0],
           expected.get((p, s, lib), (0, ""))[1])
          for p, s, lib in sorted(libraries.keys() | expected.keys())))
    problems["library_count_mismatch"] = sum(libraries[k] != expected.get(k, (0, ""))[0]
                                             for k in libraries.keys() | expected.keys())
    problems["map_only_libraries"] = len(expected.keys() - libraries.keys())
    (ROOT / "audit.json").write_text(json.dumps(dict(rows=rows, unique_cell_ids=len(ids),
        unique_barcodes=len(barcodes), repeated_barcode_rows=rows-len(barcodes),
        libraries=len(libraries), **problems), indent=2) + "\n")
    assert not any(problems.values()), problems

    library_label_totals = Counter()
    reconstructed_sites = Counter()
    for (p, site, library, status, coarse, fine), n in library_labels.items():
        library_label_totals[p, site, library] += n
        reconstructed_sites[p, site, status, coarse, fine] += n
    assert library_label_totals == libraries
    assert reconstructed_sites == site_labels
    save("library_labels", "patient site library status coarse fine n",
         ((*key, n) for key, n in sorted(library_labels.items())))

    count = Counter()
    totals = Counter()
    for (p, s, status, coarse, fine), n in site_labels.items():
        for site in (s, "__patient__"):
            totals[p, site, "all"] += n
            totals[p, site, status] += n
            count[p, site, status, "coarse", coarse] += n
            count[p, site, status, "fine", fine] += n
    sets = {"coarse": sorted(set(labels.values())),
            "fine": sorted((status, fine) for fine, (status, _) in labels.items())}
    groups = sorted({(p, s) for p, s, _ in totals})
    composition = []
    for p, s in groups:
        all_n = totals[p, s, "all"]
        assert all_n == totals[p, s, "Malignant"] + totals[p, s, "TME"]
        for level, entries in sets.items():
            for status in ("Malignant", "TME"):
                assert totals[p, s, status] == sum(count[p, s, st, level, label]
                                                     for st, label in entries if st == status)
            for status, label in entries:
                n = count[p, s, status, level, label]
                denom = totals[p, s, status]
                composition.append((p, s, level, status, label, n, all_n, denom,
                                    n/all_n, n/denom if denom else "NA"))
        for status, coarse in sets["coarse"]:
            assert count[p, s, status, "coarse", coarse] == sum(
                count[p, s, status, "fine", fine] for fine, pair in labels.items()
                if pair == (status, coarse))
    save("composition", "patient site level status state n n_all n_status fraction_all fraction_status",
         composition)
    for p, s in groups:
        if s != "__patient__":
            assert totals[p, s, "all"] == sum(n for (patient, site, _), n in libraries.items()
                                               if (patient, site) == (p, s))
        else:
            assert totals[p, s, "all"] == sum(totals[q, site, "all"] for q, site in groups
                                               if q == p and site != s)
    assert sum(totals[p, s, "all"] for p, s in groups if s == "__patient__") == rows

    patient_sites = {p: [s for q, s in groups if q == p and s != "__patient__"]
                     for p, _ in groups}
    site_sizes = [(p, s, totals[p, s, "all"], totals[p, s, "Malignant"],
                   totals[p, s, "TME"], totals[p, s, "Malignant"]/totals[p, s, "all"])
                  for p, s in groups]
    save("denominators", "patient site n_all n_malignant n_tme malignant_fraction", site_sizes)

    pairs = []
    differences = []
    patients = []
    for p, sites in sorted(patient_sites.items()):
        for level, entries in sets.items():
            states = [label for status, label in entries if status == "Malignant"]
            eligible = [s for s in sites if totals[p, s, "Malignant"]]
            vectors = {s: {state: Fraction(count[p, s, "Malignant", level, state],
                                            totals[p, s, "Malignant"]) for state in states}
                       for s in eligible}
            leads = {s: {k for k, v in vector.items() if v == max(vector.values())}
                     for s, vector in vectors.items()}
            current = []
            for a, b in combinations(eligible, 2):
                delta = {k: (vectors[b][k] - vectors[a][k]) * 100 for k in states}
                differences.extend((p, level, a, b, k, float(v)) for k, v in delta.items())
                tv = sum(map(abs, delta.values())) / 2
                switch = leads[a].isdisjoint(leads[b])
                current.append((a, b, tv, switch))
                pairs.append((p, level, a, b, totals[p,a,"Malignant"], totals[p,b,"Malignant"],
                              " | ".join(sorted(leads[a])), " | ".join(sorted(leads[b])),
                              int(switch), float(tv), float(max(map(abs, delta.values())))))
            top = max(current, key=lambda edge: edge[2]) if current else ("", "", None, False)
            patients.append((p, level, len(sites), len(eligible), len(current),
                             sum(edge[3] for edge in current),
                             min((totals[p,s,"Malignant"] for s in eligible), default=0),
                             max((totals[p,s,"Malignant"] for s in eligible), default=0),
                             float(median(edge[2] for edge in current)) if current else "NA",
                             float(top[2]) if current else "NA", top[0], top[1]))
    save("site_pairs", "patient level site_a site_b malignant_a malignant_b leaders_a leaders_b switch tv_pp max_state_abs_pp", pairs)
    save("site_state_deltas", "patient level site_a site_b state b_minus_a_pp", differences)
    save("patient_summary", "patient level sites eligible_sites pairs switched_pairs min_malignant max_malignant median_tv_pp max_tv_pp max_site_a max_site_b", patients)

    support = []
    for level in sets:
        for threshold in (1, 100, 500, 1000):
            eligible_pairs = [row for row in pairs
                              if row[1] == level and min(row[4:6]) >= threshold]
            by_patient = {}
            for row in eligible_pairs:
                by_patient.setdefault(row[0], []).append(row)
            summaries = [median(row[9] for row in group) for group in by_patient.values()]
            support.append((level, threshold, len(by_patient),
                            sum(any(row[8] for row in group) for group in by_patient.values()),
                            len(eligible_pairs), sum(row[8] for row in eligible_pairs),
                            median(summaries) if summaries else "NA"))
    save("support", "level min_malignant_per_site patients patients_with_switch pairs switched_pairs patient_weighted_median_tv_pp", support)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    states = [label for status, label in sets["coarse"] if status == "Malignant"]
    state_colors = dict(zip(states, plt.get_cmap("tab10").colors))
    fig, axes = plt.subplots(2, 1, figsize=(15, 7), height_ratios=[1, 1.3], layout="constrained")
    for ax, selected, title in (
        (axes[0], [(p, s) for p, s in groups if s == "__patient__"], "Patient-level"),
        (axes[1], [(p, s) for p, s in groups if s != "__patient__"], "Sampling-site level"),
    ):
        baseline = [0.] * len(selected)
        for state in states:
            fractions = [100 * count[p, s, "Malignant", "coarse", state] /
                         totals[p, s, "Malignant"] if totals[p, s, "Malignant"] else 0
                         for p, s in selected]
            ax.bar(range(len(selected)), fractions, bottom=baseline, label=state,
                   color=state_colors[state], width=.85)
            baseline = [a+b for a,b in zip(baseline, fractions)]
        ax.set_xticks(range(len(selected)), [p if s == "__patient__" else f"{p}/{s.split('-FO-',1)[-1]}"
                                             for p,s in selected], rotation=65)
        ax.set(ylabel="% of malignant nuclei", ylim=(0, 100), title=title)
    axes[0].legend(ncol=5, fontsize=8, loc="lower left", bbox_to_anchor=(0, 1.13))
    fig.savefig(ROOT / "fig1d_composition.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
