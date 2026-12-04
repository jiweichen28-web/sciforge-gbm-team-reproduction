"""Report verified current receipts without reading unpublished workspace state."""
import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DONORS = ("AT4","AT5","AT6","AT10","AT12","AT14","AT15")


def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def config_digest(stage):
    path = stage / "config.json"
    if path.is_file():
        return digest(path)
    return None


def receipts(stage, pattern, suffix):
    cfg = config_digest(stage)
    results = []
    if cfg:
        for path in sorted(stage.glob(pattern)):
            row = json.loads(path.read_text())
            if row.get("config_sha") != cfg:
                continue
            if suffix == "edges":
                artifact = path.parent / "edges.tsv.gz"
                expected = row["edges_sha"]
            else:
                artifact = stage / row["checkpoint"]
                expected = row["sha256"]
            if artifact.is_file() and digest(artifact) == expected:
                results.append(row)
    return results


writer = csv.writer(__import__("sys").stdout, delimiter="\t", lineterminator="\n")
writer.writerow(["stage","phase","verified","required","fact"])
for route in ["gliosis","other"]:
    liana = HERE/f"liana-{route}"
    confirmed = receipts(liana,"AT*/done.json","edges")
    writer.writerow([liana.name,"patient",len(confirmed),len(DONORS),
                      f"{sum(r['n_cells'] for r in confirmed)} nuclei; {sum(r['n_edges'] for r in confirmed)} edges"])
    tensor = HERE/f"tensor-{route}"
    for phase, n in [("quick",1),("search",300),("final",100)]:
        fits = receipts(tensor,f"checkpoints/{phase}/rank-*/*.json","fit")
        writer.writerow([tensor.name,phase,len(fits),n,
                         f"{sum(r['iterations'] for r in fits)} recorded iterations"])
verified = {}
for pattern in ["sections/*/done.json", "verified-sections/*/done.json"]:
    for path in (HERE/"gbo").glob(pattern):
        row = json.loads(path.read_text())
        artifact = path.parent/"cells.tsv.gz"
        if not artifact.is_file() or digest(artifact) != row["cells_sha"]:
            continue
        source = row["source_url"].split("/")[-1] if "source_url" in row else row["config"]["source"].split("/")[-1]
        verified[source] = verified.get(source, False) or row["e25"]
writer.writerow(["gbo","Xenium sections",len(verified),40,"G04: unique CRC/local or Range section receipts"])
writer.writerow(["gbo","E25 UMI sections",sum(verified.values()),16,"G05: unique section receipts"])
