"""Read-only host snapshots for AT14 resource review."""
import argparse
from datetime import datetime
from pathlib import Path
import json
import subprocess
import time

ROOT = Path(__file__).resolve().parents[4]
RUN = ROOT / "data/cache/b-full-runs"
FORMAL = RUN / "AT14/seed-0/joint-spatial-300-03e4b0f"
COMPARE = RUN / "AT14-300-compare-03e4b0f"


def get(*parts):
    return subprocess.run(parts, capture_output=True, text=True).stdout.strip()


def last(path):
    if path.is_file():
        with path.open() as f:
            line = None
            for row in f:
                line = row.strip()
            return line
    return None


def snapshot():
    proc = get("ps", "-axo", "pid=,ppid=,rss=,time=,stat=,command=")
    return dict(timestamp=datetime.now().astimezone().isoformat(),
                memory=get("memory_pressure", "-Q"), swap=get("sysctl", "-n", "vm.swapusage"),
                paging=[x for x in get("vm_stat").splitlines() if x.startswith(
                    ("Mach Virtual", "Swapins:", "Swapouts:", "Pageins:", "Pageouts:"))],
                writers=[x.strip() for x in proc.splitlines() if x.split()[0] in
                    {"33678","78847","79863","26279","26278","79333"}
                    or ("compare-300-03e4b0f/compare.py" in x and "python" in x and " -lc " not in x)],
                epoch_300=last(FORMAL/"epoch_wallclock.tsv"),
                nmf_publisher=last(RUN/"NMF-publisher.log"),
                post_300={k:(COMPARE / k).exists() for k in
                          ("abundance/COMPLETE", "rank16", "with-rank16/COMPLETE", "COMPLETE")})


def main(after):
    if after:
        while True:
            live = "run_300_03e4b0f.py" in get("ps","-p","78847","-o","command=")
            verified = (FORMAL/"S06_300_VERIFIED").is_file()
            if verified and not live:
                break
            if not live and not verified:
                raise RuntimeError("300 writer exited without verification marker")
            time.sleep(2)
    for i in range(8):
        print(json.dumps(snapshot()), flush=True)
        if i != 7:
            time.sleep(4)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--after-300",action="store_true")
    main(p.parse_args().after_300)
