"""将先行参考进程的成果交给四片联合模型，不重复已完成参考。"""
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[3]
RUN = ROOT / "data/cache/b-full-runs"
SEED = RUN / "AT14/seed-0"
pid = int((RUN / "AT14-seed0.pid").read_text())


def is_training():
    result = subprocess.run(["ps", "-p", str(pid), "-o", "command="], capture_output=True, text=True)
    return "full-reproduction/B/AT14/train.py" in result.stdout


while is_training() and not (SEED / "reference/COMPLETE").exists():
    time.sleep(2)
if not (SEED / "reference/COMPLETE").exists():
    raise SystemExit("参考进程退出，尚无完整参考后验；查看 AT14-seed0.log")
if is_training():
    os.kill(pid, signal.SIGTERM)
    while is_training():
        time.sleep(1)
for section in sorted(SEED.glob("AT14-*")):
    if section.is_dir():
        section.rename(SEED / ("early-single-section-" + section.name))
subprocess.run([sys.executable, "full-reproduction/B/AT14/launch.py"], cwd=ROOT, check=True)
subprocess.run([sys.executable, "full-reproduction/B/NMF/queue_at14.py"], cwd=ROOT, check=True)
