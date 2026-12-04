"""等待同一 CPU 训练结束，再启动 AT14 新后验 NMF。"""
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[3]
RUN = ROOT / "data/cache/b-full-runs"
TRAIN = RUN / "AT14/seed-0"
while True:
    if (TRAIN / "reference/COMPLETE").exists() and len(list(TRAIN.glob("AT14-*/COMPLETE"))) == 4:
        subprocess.run([sys.executable, "full-reproduction/B/NMF/search.py", str(TRAIN),
                        str(RUN / "NMF-AT14-new")], cwd=ROOT, check=True)
        break
    pid = int((RUN / "AT14-seed0.pid").read_text())
    status = subprocess.run(["ps", "-p", str(pid), "-o", "command="], capture_output=True, text=True)
    if "full-reproduction/B/AT14/train.py" not in status.stdout:
        raise SystemExit("AT14 训练已退出且四片未完成；查看训练日志")
    time.sleep(30)
