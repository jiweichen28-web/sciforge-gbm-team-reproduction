"""Record byte-level provenance and verify frozen public inputs."""
import argparse
import base64
import csv
from hashlib import file_digest
from pathlib import Path

CACHE = Path("data/cache")
MANIFEST = Path("data/manifest.tsv")

def sha256(path):
    with path.open("rb") as handle:
        return file_digest(handle, "sha256").hexdigest()

def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.verify:
        bad = []
        for row in read(MANIFEST):
            if row["status"] != "cached":
                continue
            target = CACHE / row["file"]
            if not target.is_file() or sha256(target) != row["sha256"]:
                bad.append(row["id"])
        if bad:
            raise SystemExit(f"Missing or changed inputs: {', '.join(bad)}")
        return
    rows = read(Path("data/sources.tsv"))
    versions = Path("data/source_http_versions.tsv")
    upstream = {row["id"]:row for row in read(versions)} if versions.exists() else {}
    for row in rows:
        meta = upstream.get(row["id"], {})
        row.update(status=row["access"], bytes="", sha256="", source_md5=meta.get("source_md5_base64",""),
                   expected_http_bytes=meta.get("http_bytes",""), upstream_verification="")
        if not row["file"]:
            continue
        full = CACHE / row["file"]
        part = full.with_name(full.name + ".part")
        if full.is_file():
            row.update(status="cached", bytes=full.stat().st_size, sha256=sha256(full))
            if row["expected_http_bytes"] and row["bytes"] != int(row["expected_http_bytes"]):
                row.update(status="invalid", upstream_verification="length_mismatch")
            elif row["source_md5"]:
                with full.open("rb") as handle:
                    md5 = base64.b64encode(file_digest(handle, "md5").digest()).decode()
                if md5 == row["source_md5"]:
                    row["upstream_verification"] = "source_md5_matches"
                else:
                    row.update(status="invalid", upstream_verification="source_md5_mismatch")
            elif row["expected_http_bytes"]:
                row["upstream_verification"] = "source_length_matches"
        elif part.is_file():
            row.update(status="partial", bytes=part.stat().st_size)
        elif row["access"] == "public":
            row["status"] = "not_cached"
    with MANIFEST.open("w") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", lineterminator="\n", fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

if __name__ == "__main__":
    main()
