"""Check the frozen parity runs and emit a compact table for review."""
import csv
import json
from pathlib import Path
import sys

D = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
fields = ["route","rank","seed","limit","official_iterations","coo_iterations",
          "error_max_abs_delta","factor_max_abs_delta","weight_max_relative_delta",
          "masked_loss_abs_delta","official_seconds","coo_seconds","speedup_median"]
writer = csv.DictWriter(sys.stdout, fieldnames=fields, extrasaction="ignore", delimiter="\t",
                        lineterminator="\n")
writer.writeheader()
for route, ranks, limit in [("small",(1,3,5),500),("gliosis",(1,5,7),500),("other",(1,8,15),4)]:
    records = [json.loads(line) for line in (D/f"{route}.jsonl").read_text().splitlines()]
    assert {(r["rank"],r["seed"],r["limit"]) for r in records} == {(rank, seed, limit) for rank in ranks for seed in (0,7)}
    assert len(records)==6
    for r in records:
        assert r["route"]==route and r["iteration_delta"]==0
        assert len(r["official_errors"])==len(r["coo_errors"])==r["official_iterations"]
        delta=max(abs(a-b) for a,b in zip(r["official_errors"],r["coo_errors"]))
        assert delta==r["error_max_abs_delta"] and delta<1e-9
        assert all(r[key]<1e-9 for key in ("factor_max_abs_delta","weight_max_relative_delta","masked_loss_abs_delta"))
        for key in ("official_seconds","coo_seconds"):
            assert len(r[key])==(2 if route=="other" else 1)
            r[key]=",".join(f"{s:.6f}" for s in r[key])
        writer.writerow(r)
