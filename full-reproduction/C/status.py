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
sections = list((HERE/"gbo").glob("sections/*/done.json"))
valid = [p for p in sections if digest(p.parent/"cells.tsv.gz") == json.loads(p.read_text())["cells_sha"]]
writer.writerow(["gbo","Xenium sections",len(valid),40,"G04: section receipts"])
writer.writerow(["gbo","E25 UMI sections",sum(json.loads(p.read_text())["e25"] for p in valid),16,"G05: section receipts"])
