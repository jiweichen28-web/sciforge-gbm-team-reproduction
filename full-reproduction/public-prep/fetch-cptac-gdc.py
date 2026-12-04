"""Cache public GDC CPTAC-3 case, follow-up and RNA STAR source objects."""
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
from urllib.parse import urlencode


ROOT = Path(os.environ.get("GBM_PUBLIC_CACHE", "data/cache/public_sources")) / "cptac"
API = "https://api.gdc.cancer.gov"


def in_filter(field, values):
    return {"op": "in", "content": {"field": field, "value": values}}


def query(endpoint, name, filters, fields):
    output = ROOT / f"{name}.json"
    args = {"filters": json.dumps({"op": "and", "content": filters}),
            "fields": ",".join(fields), "size": 2000}
    url = f"{API}/{endpoint}?{urlencode(args)}"
    scratch = output.with_suffix(".partial")
    subprocess.run(["curl", "-fSsL", "--retry", "4", "--retry-all-errors",
                    "--max-time", "90", "-o", str(scratch), url], check=True)
    result = json.loads(scratch.read_text())["data"]
    if len(result["hits"]) != result["pagination"]["total"]:
        raise ValueError(f"{name} was not completely paginated")
    scratch.replace(output)
    output.with_suffix(".url").write_text(url + "\n")
    return result["hits"]


def stage_file(row):
    file_id = row["file_id"]
    url = f"{API}/data/{file_id}"
    dest = ROOT / "counts" / f"{file_id}.tsv"
    partial = dest.with_suffix(".partial")
    try:
        if not dest.exists():
            subprocess.run(["curl", "-fSsL", "--retry", "3", "--retry-all-errors",
                            "--max-time", "90", "-o", str(partial), url], check=True)
        current = dest if dest.exists() else partial
        with current.open("rb") as stream:
            md5 = hashlib.file_digest(stream, "md5").hexdigest()
        if md5 != row["md5sum"] or current.stat().st_size != row["file_size"]:
            raise ValueError(f"{file_id} did not match the GDC file size and MD5")
        with current.open("rb") as stream:
            sha = hashlib.file_digest(stream, "sha256").hexdigest()
        if current == partial:
            partial.replace(dest)
        return dest.name, url, dest.stat().st_size, md5, sha
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        print(f"{file_id} pending: {type(exc).__name__}", flush=True)
        return None


def main():
    (ROOT / "counts").mkdir(parents=True, exist_ok=True)
    project = in_filter("project.project_id", ["CPTAC-3"])
    cases = query("cases", "cases", [project, in_filter("diagnoses.primary_diagnosis",
        ["Glioblastoma", "Glioblastoma, IDH-wildtype", "Glioblastoma multiforme"])], [
        "case_id", "submitter_id", "disease_type", "primary_site", "demographic.vital_status",
        "demographic.days_to_death", "diagnoses.primary_diagnosis", "diagnoses.days_to_last_follow_up",
        "diagnoses.age_at_diagnosis", "follow_ups.days_to_follow_up", "follow_ups.vital_status",
        "follow_ups.days_to_progression", "follow_ups.follow_up_id",
    ])
    files = query("files", "files", [
        in_filter("cases.project.project_id", ["CPTAC-3"]),
        in_filter("cases.diagnoses.primary_diagnosis",
                  ["Glioblastoma", "Glioblastoma, IDH-wildtype", "Glioblastoma multiforme"]),
        in_filter("access", ["open"]),
        in_filter("data_type", ["Gene Expression Quantification"]),
        in_filter("experimental_strategy", ["RNA-Seq"]), in_filter("analysis.workflow_type", ["STAR - Counts"]),
    ], ["file_id", "file_name", "file_size", "md5sum", "analysis.workflow_type",
        "associated_entities.entity_submitter_id", "cases.case_id", "cases.submitter_id",
        "cases.samples.sample_id", "cases.samples.submitter_id", "cases.samples.sample_type",
    ])
    eligible_cases = {case["case_id"] for case in cases}
    if any(not eligible_cases.intersection(case["case_id"] for case in row["cases"]) for row in files):
        raise ValueError("A STAR file lacks a diagnosis-filtered CPTAC case")
    print(f"{len(cases)} GDC diagnosis-filtered cases and {len(files)} open STAR files", flush=True)
    manifest = ROOT / "verified-counts.tsv"
    scratch = manifest.with_suffix(".partial")
    verified = 0
    with scratch.open("w", newline="") as stream, ThreadPoolExecutor(max_workers=6) as pool:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("file", "gdc_url", "bytes", "publisher_md5", "sha256"))
        for row in pool.map(stage_file, files):
            if row:
                writer.writerow(row)
                stream.flush()
                verified += 1
                if verified % 20 == 0:
                    print(f"{verified}/{len(files)} files verified", flush=True)
    scratch.replace(manifest)
    print(f"{verified}/{len(files)} files verified", flush=True)
    if verified != len(files):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
