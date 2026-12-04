"""Transfer public GBO table members with publisher ZIP integrity checks."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import runpy
from zipfile import ZIP_DEFLATED, ZipFile


def transfer(record, destination, publisher_zip, transport_http):
    with_counts = record["biosample"] == "AT410-E25" and record["day"] in {"7", "14"}
    scope = "counts-and-geometry" if with_counts else "geometry"
    target = destination / f"{record['specimen']}.{scope}.zip"
    receipt = target.with_suffix(".json")
    if target.exists() and receipt.exists():
        return f"{record['specimen']} already staged"
    staging = target.with_suffix(".partial")
    directories = ("obs/", "obsm/spatial/") + (("X/", "var/") if with_counts else ())
    metadata = {"zarr.json", "obsm/zarr.json"}
    marker = "/" + record["default_table"].split(".zip/", 1)[1] + "/"
    members = []
    transport_url = record["url"]
    if transport_http:
        transport_url = "http://" + transport_url.removeprefix("https://")
    with ZipFile(publisher_zip(transport_url, int(record["bytes"]))) as source:
        for entry in source.infolist():
            candidate = "/" + entry.filename.lstrip("/")
            if marker not in candidate or entry.is_dir():
                continue
            key = candidate.split(marker, 1)[1]
            if key in metadata or key.startswith(directories):
                members.append((entry, key))
        keys = {key for _, key in members}
        required = {"obs/zarr.json", "obsm/spatial/zarr.json"}
        if with_counts:
            required.update({"X/zarr.json", "var/zarr.json"})
        if len(keys) != len(members) or not required.issubset(keys):
            raise ValueError(f"Table paths do not match {required - keys}")
        with ZipFile(staging, "w", compression=ZIP_DEFLATED, compresslevel=1) as projected:
            for entry, key in sorted(members, key=lambda item: item[0].header_offset):
                projected.writestr(key, source.read(entry))
    with ZipFile(staging) as projected:
        for entry, key in members:
            result = projected.getinfo(key)
            if (result.CRC, result.file_size) != (entry.CRC, entry.file_size):
                raise IOError(f"Transferred member differs from publisher ZIP: {key}")
        if projected.testzip():
            raise IOError("Projected archive failed CRC check")
    with staging.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    staging.replace(target)
    receipt.write_text(json.dumps({
        "specimen": record["specimen"], "biosample": record["biosample"], "day": record["day"],
        "section": record["section"], "scope": scope, "source_url": record["url"],
        "transport_url": transport_url,
        "source_bytes": int(record["bytes"]), "source_table": record["default_table"],
        "member_path_crc32_bytes": sorted((key, f"{entry.CRC:08x}", entry.file_size)
                                          for entry, key in members),
        "transport_sha256": digest,
    }, indent=2) + "\n")
    return f"{record['specimen']} {scope}: {len(keys)} members"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--transport-http", action="store_true")
    args = parser.parse_args()
    raw = Path(os.environ.get("GBM_PUBLIC_CACHE", "data/cache/public_sources"))
    module = runpy.run_path(str(Path(__file__).with_name("h5-remote-source.py")))
    range_source = module["RangeSource"]

    def publisher_zip(url, size):
        return range_source(url, size, raw / "xenium-gbo-ranges")

    output = raw / "xenium-gbo-tables"
    output.mkdir(exist_ok=True)
    with (raw / "xenium-publisher-catalog.tsv").open() as stream:
        records = [r for r in csv.DictReader(stream, delimiter="\t")
                   if r["panel"] == "5101-plex-GBO" and r["day"]]
    if len(records) != 40 or len({record["specimen"] for record in records}) != 40:
        raise ValueError("Expected exactly 40 distinct publisher table keys")

    def fetch(record):
        try:
            print(transfer(record, output, publisher_zip, args.transport_http), flush=True)
            return True
        except Exception as exc:
            print(f"{record['specimen']} pending: {type(exc).__name__}: {exc}", flush=True)
            return False

    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(fetch, records))
    if not all(results):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
