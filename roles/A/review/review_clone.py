"""Independent audit of the sealed C clone join and composition."""
import csv
import gzip
import json
from collections import Counter
from pathlib import Path

import yaml

OUT = Path(__file__).resolve().parent
SEALED = Path("handoff/incoming/C-sealed/tables")
CLONE = Path("data/cache/prepared/clone_obs.tsv.gz")
RNA = Path("data/cache/prepared/rna_obs.tsv.gz")
MAP = Path("data/sample_map.tsv")


def rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        yield from enumerate(csv.DictReader(handle, delimiter="\t"), 2)


def load_keys(path, libraries, has_rna_metadata):
    records = {}
    for line, row in rows(path):
        key = row["cell_id"]
        library, sep, barcode = key.partition("#")
        assert sep and library and barcode and "#" not in barcode, (path, line)
        assert key not in records and library == row["sample"], (path, line, key)
        patient, site = libraries[library]
        assert site == row["site_id"], (path, line, key)
        if has_rna_metadata:
            assert (row["donor_id"], row["barcode"]) == (patient, barcode), (path, line)
        records[key] = None
        if not has_rna_metadata or patient == PATIENT:
            records[key] = (line, patient, site, library, row)
    return records


def library_map(modality):
    result = {}
    for _, row in rows(MAP):
        if row["modality"] == modality:
            assert row["library"] not in result, row
            result[row["library"]] = row["patient"], row["site"]
    return result


def write(name, fields, values):
    with (OUT / name).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(values)


def table_counter(name, fields):
    counts = Counter()
    for _, row in rows(SEALED / f"{name}.tsv"):
        key = tuple(row[field] for field in fields)
        assert key not in counts, (name, key)
        counts[key] = int(row["n"])
    return counts


def main():
    clone = load_keys(CLONE, library_map("clone_predictions"), False)
    rna = load_keys(RNA, library_map("snRNA"), True)
    assert all(record[1] == PATIENT for record in clone.values())
    for key, record in clone.items():
        if key in rna:
            assert rna[key] is not None and record[1:4] == rna[key][1:4], key

    labels = {(row["cell_status"], row["fine"], row["coarse"])
              for _, row in rows(Path("handoff/state-dictionary-v1.tsv"))}
    audit, eligibility, unpaired = Counter(), Counter(), set()
    strata, strata_sizes = {}, Counter()
    selection, clone_sizes, state_counts = Counter(), Counter(), Counter()
    site_barcodes = {}
    for key, record in rna.items():
        if record and key in clone:
            site_barcodes.setdefault(record[4]["barcode"], key)

    sites, clones, universes = set(), set(), {"coarse": set(), "fine": set()}
    primary = CFG["primary_probability_strictly_above"]
    thresholds = sorted({primary, *CFG["probability_sensitivity"]})
    for key in sorted(set(clone) | {key for key, record in rna.items() if record}):
        c, r = clone.get(key), rna.get(key)
        _, patient, site, library, _ = c or r
        merge = "both" if c and r else "left_only" if c else "right_only"
        audit[patient, site, library, merge, "False", "False", "False"] += 1
        if merge != "both":
            unpaired.add((key, patient, site, library, merge))
        rr = r[4] if r else {}
        cr = c[4] if c else {}
        st, fine, coarse = (rr.get(field, "") for field in
                            ("cell_status", "annotation_granular", "annotation_coarse"))
        label, joint = cr.get("predicted", ""), cr.get("joint_clone", "")
        prob = float(cr["predicted_probability"]) if c else None
        if c:
            assert label and 0 <= prob <= 1
            sites.add(site)
            clones.add(label)
        label_ok = (st, fine, coarse) in labels
        assert not r or label_ok, key
        eligibility[label, merge, st, str(label_ok)] += 1
        alternate = ""
        if merge != "both":
            category = "clone_only" if c else "rna_only"
            if r:
                alternate = site_barcodes.get(rr["barcode"], "")
        elif st != "Malignant":
            category = "matched_tme"
        else:
            category = ("low_seed" if label == joint else "low_nonseed") if prob <= primary else (
                "high_seed" if label == joint else "high_nonseed")
            universes["coarse"].add(coarse)
            universes["fine"].add(fine)
            for threshold in thresholds:
                if prob > threshold:
                    for scope in ("all", site):
                        for group in ("all_high", "joint_seed" if label == joint else "high_nonseed"):
                            prefix = threshold, scope, group
                            selection[prefix] += 1
                            clone_sizes[*prefix, label] += 1
                            state_counts[*prefix, label, "coarse", coarse] += 1
                            state_counts[*prefix, label, "fine", fine] += 1
        verdict = {
            "clone_only": "No RNA full key",
            "rna_only": "No clone full key",
            "matched_tme": "Exact key and metadata match, RNA TME excluded",
            "low_seed": "Exact match, joint label agrees, fails primary threshold",
            "low_nonseed": "Exact match, joint label differs, fails primary threshold",
            "high_seed": "Exact match, passes primary and joint seed filters",
            "high_nonseed": "Exact match, passes primary filter, joint label differs",
        }[category]
        sample = (key, patient, site, library, category, label, joint, cr.get("predicted_probability", ""),
                  st, coarse, fine, str(CLONE) if c else "", c[0] if c else "",
                  str(RNA) if r else "", r[0] if r else "", alternate, verdict)
        stratum = site, library, category, label
        strata_sizes[stratum] += 1
        # Prefer a demonstrable barcode collision in RNA-only rows, then sort by full key.
        rank = (not bool(alternate), key)
        if stratum not in strata or rank < strata[stratum][0]:
            strata[stratum] = rank, sample

    audit_fields = ("donor_id", "site_id", "sample", "_merge", "donor_id_mismatch",
                    "site_id_mismatch", "sample_mismatch")
    assert audit == table_counter("clone_join_audit", audit_fields)
    assert eligibility == table_counter("clone_eligibility",
                                        ("predicted", "_merge", "cell_status", "dictionary_match"))
    unpaired_fields = ("cell_id", "donor_id", "site_id", "sample", "_merge")
    sealed_unpaired = [tuple(row[field] for field in unpaired_fields)
                       for _, row in rows(SEALED / "clone_unpaired_keys.tsv")]
    assert len(sealed_unpaired) == len(unpaired) and set(sealed_unpaired) == unpaired
    key_audit = {row["source"]: row for _, row in rows(SEALED / "clone_key_audit.tsv")}
    for source, records in (("clone", clone), ("rna_full", rna)):
        assert int(key_audit[source]["rows"]) == len(records)
        for column in ("missing_key", "duplicate_key_rows", "library_key_disagreement"):
            assert key_audit[source][column] == "0"
    assert key_audit["rna_full"]["barcode_key_disagreement"] == "0"

    expected_keys = {(t, site, group, label, level, state)
                     for t in thresholds for site in sites | {"all"}
                     for group in ("all_high", "joint_seed", "high_nonseed")
                     for label in clones for level, states in universes.items() for state in states}
    for _, row in rows(SEALED / "clone_composition.tsv"):
        prefix = float(row["probability_gt"]), row["site"], row["selection"]
        clone_key = (*prefix, row["clone"])
        key = (*clone_key, row["level"], row["state"])
        expected_keys.remove(key)
        n, denominator = state_counts[key], clone_sizes[clone_key]
        assert (int(row["n"]), int(row["clone_n"]), int(row["selection_n"])) == (
            n, denominator, selection[prefix]), key
        fraction = n / denominator if denominator else 0
        if denominator:
            assert abs(float(row["fraction"]) - fraction) <= 5.1e-11, key
        else:
            assert not row["fraction"], key
        supported = n >= CFG["support_minimum_nuclei"] and fraction >= CFG["support_minimum_fraction"]
        assert row["supported"] == str(supported), key
    assert not expected_keys

    write("join_counts.tsv", (*audit_fields, "n"), ((*key, n) for key, n in sorted(audit.items())))
    write("samples.tsv", ("cell_id", "patient", "site", "library", "stratum", "predicted",
                          "joint_clone", "probability", "rna_status", "rna_coarse", "rna_fine",
                          "clone_source", "clone_line", "rna_source", "rna_line",
                          "matched_cell_id_with_same_barcode", "verdict", "stratum_n"),
          ((*strata[key][1], strata_sizes[key]) for key in sorted(strata)))
    write("primary_counts.tsv", ("scope", "predicted", "high", "seed", "nonseed"),
          ((scope, label, *(clone_sizes[primary, scope, group, label]
                            for group in ("all_high", "joint_seed", "high_nonseed")))
           for scope in ("all", *sorted(sites)) for label in sorted(clones)))
    summary = {
        "clones": len(clone), "rna_full": len(rna), "samples": len(strata),
        "sample_strata": dict(sorted(Counter(sample[1][4] for sample in strata.values()).items())),
        "join": dict(Counter({kind: sum(n for key, n in audit.items() if key[3] == kind)
                              for kind in ("both", "left_only", "right_only")})),
        "matched_by_status": dict(Counter({status: sum(n for key, n in eligibility.items()
                                                       if key[1:3] == ("both", status))
                                          for status in ("Malignant", "TME")})),
        "composition_rows_checked": len(thresholds) * (len(sites) + 1)
        * 3 * len(clones) * sum(map(len, universes.values())),
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary))


if __name__ == "__main__":
    CFG = yaml.safe_load(Path("config/analysis.yaml").read_text())["clone"]
    PATIENT = CFG["patient"]
    main()
