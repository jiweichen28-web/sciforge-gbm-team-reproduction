"""Independently audit the case supplement using only the Python standard library."""
import csv
import hashlib
import math
import statistics
import sys
from pathlib import Path


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def number(value):
    return None if value in ("NA", "") else float(value)


def close(actual, expected):
    assert math.isclose(actual, float(expected), rel_tol=1e-12, abs_tol=1e-14)


def index(rows, fields):
    result = {tuple(row[field] for field in fields): row for row in rows}
    assert len(result) == len(rows), fields
    return result


def paired_rows(rows, cohort, field):
    return [row for row in rows if (row[field], row["early"], row["late"]) == (cohort, "7", "2")]


def risk(arm, day):
    return (sum(time >= day for time, _ in arm),
            sum(time == day and event == 1 for time, event in arm),
            sum(time == day and event == 0 for time, event in arm))


def check_curve(arm, frozen):
    days = [0] + sorted({day for day, _ in arm})
    assert len(days) == len(frozen)
    survival = 1.0
    for i, (day, row) in enumerate(zip(days, frozen)):
        n, deaths, censored = risk(arm, day) if i else (len(arm), 0, 0)
        survival *= (n - deaths) / n
        assert (day, n, deaths, censored) == tuple(float(row[k]) for k in
                                                 ("days", "at_risk", "deaths", "censored"))
        close(survival, row["survival"])


def logrank(a, b):
    difference = variance = 0.0
    for day in sorted({time for time, event in a + b if event == 1}):
        na, da, _ = risk(a, day)
        nb, db, _ = risk(b, day)
        n, d = na + nb, da + db
        difference += da - d * na / n
        if n > 1:
            variance += na * nb * d * (n - d) / (n * n * (n - 1))
    z = difference / math.sqrt(variance)
    return z, math.erfc(abs(z) / math.sqrt(2))


def main(root):
    supplement = root / "figures-v2/survival"
    cases = index(read(supplement / "cases.tsv"), ("cohort", "case_key_sha256"))
    summaries = index(read(supplement / "summary.tsv"), ("cohort",))
    wang = root / "V01/wang-original"
    endpoints = read(wang / "endpoint_join.tsv")
    assert all(row["_merge"] == "both" and row["eligible"] == "True" for row in endpoints)
    for row in endpoints:
        status = row["VITAL_STATUS"]
        assert number(row["wang_event"]) == {"Living": 0, "Deceased": 1, "NA": None}[status]
        assert (number(row["wang_days"]) is None) == (status == "NA")
    km = read(wang / "km.tsv")
    figure = read(root / "figures/survival/input.tsv")
    tests = read(wang / "logrank.tsv")
    for cohort, source, columns in (
        ("TCGA-CDR", read(root / "V01/table-s10/scores.tsv"),
         ("shared_all_7", "shared_all_2", "OS.time", "OS")),
        ("Wang published", endpoints, ("score_7", "score_2", "wang_days", "wang_event")),
    ):
        by_patient = index(source, ("patient",))
        values = {key: tuple(number(row[c]) for c in columns) for key, row in by_patient.items()}
        assert all(key[0] and key[0] != "NA" for key in values)
        eligible = {key: (s7, s2) for key, (s7, s2, day, event) in values.items()
                    if day is not None and event is not None}
        q7, q2 = (statistics.quantiles(scores, n=4, method="inclusive")[2]
                  for scores in zip(*eligible.values()))
        groups = {}
        ties = [0, 0]
        for key, (s7, s2, day, event) in values.items():
            assert math.isfinite(s7) and math.isfinite(s2)
            has_os = key in eligible
            if has_os:
                assert math.isfinite(day) and day >= 0 and event in (0, 1)
            flags = (s7 == q7, s2 == q2)
            high = (s7 > q7, s2 > q2)
            groups_if_high = {(True, True): "both_high", (True, False): "module_7",
                              (False, True): "module_2"}
            neither = "at_threshold_neither_high" if any(flags) else "neither_high"
            group = groups_if_high.get(high, neither) if has_os else "missing_os"
            groups.setdefault(group, []).append((day, event))
            if has_os:
                ties = [count + flag for count, flag in zip(ties, flags)]
            digest = hashlib.sha256(f"V01|{cohort}|{key[0]}".encode()).hexdigest()
            audit = cases.pop((cohort, digest))
            for actual, field in zip((s7, s2, day, event, q7, q2),
                                     ("score_7", "score_2", "days", "event", "q75_7", "q75_2")):
                if actual is None:
                    assert number(audit[field]) is None
                else:
                    close(actual, audit[field])
            assert (str(has_os), *map(str, flags), group) == tuple(audit[k] for k in
                    ("os_eligible", "at_q75_7", "at_q75_2", "group")), (cohort, digest, flags, group)
        summary = summaries.pop((cohort,))
        test, = paired_rows(tests, cohort, "endpoint")
        close(q7, test["early_q75"])
        close(q2, test["late_q75"])
        assert len(eligible) == int(test["cohort_n"])
        for arm_name, arm_group in (("early", "module_7"), ("late", "module_2")):
            arm = groups[arm_group]
            assert (len(arm), sum(event for _, event in arm)) == (int(test[f"{arm_name}_n"]),
                                                                  int(test[f"{arm_name}_events"]))
            for table in (km, figure):
                check_curve(arm, [row for row in paired_rows(table, cohort, "cohort")
                                  if row["arm"] == arm_name])
        for field in ("module_7", "module_2", "both_high", "missing_os"):
            assert len(groups.get(field, [])) == int(summary[field])
        assert [len(eligible), *ties] == [int(summary[k]) for k in ("os_eligible", "ties_7", "ties_2")]
        z, p = logrank(groups["module_7"], groups["module_2"])
        close(z, test["z"])
        close(p, test["p"])
        close(p, summary["p"])
        print(cohort, f"source={len(source)} eligible={len(eligible)}", f"q75={q7:.16g}/{q2:.16g}",
              f"ties={ties}", {k: len(v) for k, v in sorted(groups.items())},
              f"z={z:.15g} p={p:.15g}")
    assert not cases and not summaries


if __name__ == "__main__":
    main(Path(sys.argv[1]) / "full-reproduction/A")
