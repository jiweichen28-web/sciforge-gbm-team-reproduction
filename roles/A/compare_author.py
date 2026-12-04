"""对照已封存的甲结果与冻结作者 Fig. 1d 粗类计数。"""
import csv
from collections import Counter
from pathlib import Path

ROLE = Path("roles/A")
AUTHOR = Path("data/cache/author_code/data/Fig1/Fig1d_cell_state_identities.csv")


def main():
    with (ROLE / "results/composition.tsv").open() as handle:
        independent = {
            (r["patient"], r["site"], r["state"]): int(r["n"])
            for r in csv.DictReader(handle, delimiter="\t")
            if r["site"] != "__patient__" and r["level"] == "coarse"
            and r["status"] == "Malignant"
        }
    author = {}
    classes = {}
    with AUTHOR.open() as handle:
        for row in csv.DictReader(handle):
            state = row["annotation_coarse"]
            key = row["donor_id"], row["site_id"], state
            assert key not in author, key
            author[key] = int(row["count"])
            assert classes.setdefault(state, row["cell_class"]) == row["cell_class"]
    assert set(author) <= set(independent)
    assert set(classes) == {state for _, _, state in independent}
    assert all(n > 0 for n in author.values())

    totals = Counter()
    for (patient, site, _), n in author.items():
        totals[patient, site] += n

    mismatches = 0
    with (ROLE / "author_comparison.tsv").open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("patient", "site", "state", "author_cell_class",
                         "independent_n", "author_n", "author_row_present", "delta_n",
                         "author_site_malignant_n"))
        for key, n in sorted(independent.items()):
            reference = author.get(key, 0)
            mismatches += n != reference
            writer.writerow((*key, classes[key[2]], n, reference, int(key in author),
                             n - reference, totals[key[:2]]))
    print(f"{len(independent)} keys, {len(author)} author rows, "
          f"{len(totals)} sites, {mismatches} mismatches, "
          f"{sum(independent.values())} independently counted malignant nuclei")
    assert mismatches == 0


if __name__ == "__main__":
    main()
