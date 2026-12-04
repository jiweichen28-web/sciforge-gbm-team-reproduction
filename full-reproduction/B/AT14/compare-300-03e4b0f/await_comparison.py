"""Run the independent comparison after an exact-300 completion marker."""
import argparse
import fcntl
from pathlib import Path
import subprocess
import sys
import time

B = Path(__file__).resolve().parents[2]
ROOT = B.parents[1]
RUN = ROOT / "data/cache/b-full-runs"
FORMAL = RUN / "AT14/seed-0/joint-spatial-300-03e4b0f"


def main(out, author):
    out.mkdir(parents=True)
    with (RUN / "AT14-300-comparison-03e4b0f.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        pid = int((RUN / "AT14-300-03e4b0f.pid").read_text())
        while not (FORMAL / "S06_300_VERIFIED").is_file():
            command = subprocess.run(["ps","-p",str(pid),"-o","command="], capture_output=True,text=True)
            if "run_300_03e4b0f.py" not in command.stdout:
                raise RuntimeError("Exact-300 writer exited without verified output")
            time.sleep(20)
        command = [sys.executable, "-u", __file__.replace("await_comparison.py","compare.py"),
                   str(RUN/"S05-seal-fa85ddc"), str(B/"site-validation/S08-L01-spots.tsv.gz"), str(author)]
        # Verify and deliver table/figure evidence independently of later NMF headroom.
        subprocess.run(command + [str(out/"abundance"),"--formal",str(FORMAL)], check=True)
        subprocess.run(command + [str(out/"with-rank16"),"--formal",str(FORMAL),
                                 "--nmf-store",str(out/"rank16")], check=True)
        (out / "COMPLETE").touch()


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    p.add_argument("author",type=Path)
    main(**vars(p.parse_args()))
