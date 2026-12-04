"""Read verified seed receipts and derive stopping facts without editing them."""
import csv
from hashlib import file_digest
import json
from pathlib import Path
import sys

import numpy as np

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root))
from run_tensor import stopping

def sha(path):
    with path.open("rb") as stream:
        return file_digest(stream,"sha256").hexdigest()

route = sys.argv[1]
path = root/f"tensor-{route}"
config = json.loads((path/"config.json").read_text())
config_sha = sha(path/"config.json")
fields = ["phase","rank","seed","sha256","iterations","previous_error","last_error",
          "last_error_change","reached_iteration_limit","reached_threshold","stop",
          "loss","fit_seconds","seconds","peak_rss_bytes","writer_pid"]
writer = csv.DictWriter(sys.stdout,fieldnames=fields,extrasaction="ignore",delimiter="\t",lineterminator="\n")
writer.writeheader()
receipts = sorted((path/"checkpoints").glob("*/*/*.json"))
for receipt in receipts:
    record = json.loads(receipt.read_text())
    data = receipt.with_suffix(".npz")
    assert record["config_sha"] == config_sha and sha(data) == record["sha256"]
    assert receipt.parent.parent.name == record["phase"]
    assert receipt.parent.name == f'rank-{record["rank"]:02d}' and int(receipt.stem) == record["seed"]
    with np.load(data,allow_pickle=False) as entry:
        errors=entry["errors"]
        assert len(errors)==record["iterations"] and np.isfinite(errors).all()
    facts=stopping(errors,config["iterations"],config["tolerance"])
    for k in facts.keys() - {"stop","last_error_change"}:
        if k in record:
            assert facts[k] == record[k]
    row = {**record,**facts}
    writer.writerow({k: row[k] if row.get(k) is not None else "NA" for k in fields})
