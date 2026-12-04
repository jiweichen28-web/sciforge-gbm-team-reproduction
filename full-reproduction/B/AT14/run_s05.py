"""串行启动 S05 全尺寸短跑，单线程、低优先级、独立产出。"""
from pathlib import Path
import argparse
from datetime import datetime
import os
import re
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[3]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    os.nice(15)
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONUNBUFFERED="1")
    base = [sys.executable, "-u", str(ROOT/"full-reproduction/B/AT14/stages.py")]
    reference = out/"reference-3"
    stages = [
        ("reference-3", "reference-only", ["--draws", "32", "--epochs", "3"]),
        ("joint-3", "joint-spatial", ["--reference", str(reference), "--epochs", "3"]),
        ("joint-35", "joint-spatial", ["--reference", str(reference), "--epochs", "35"]),
    ]
    for name, mode, options in stages:
        while True:
            report = subprocess.check_output(["memory_pressure"], text=True)
            match = re.search(r"System-wide memory free percentage: (\d+)%", report)
            if match is None:
                raise RuntimeError(report)
            percent = int(match[1])
            print(f"{datetime.now().astimezone().isoformat()} {name} 可用内存估计 {percent}%", flush=True)
            if percent >= 35:
                break
            time.sleep(30)
        command = [*base, mode, "--full-short", "--out", str(out/name), *options]
        print(repr(command), flush=True)
        started = time.monotonic()
        with (out/(name+".log")).open("x") as log:
            subprocess.run(command, cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
        print(f"完成 {name}: {time.monotonic()-started:.3f} s", flush=True)
    (out/"COMPLETE").write_text("S05 全尺寸短跑完成\n")


if __name__ == "__main__":
    main()
