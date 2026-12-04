"""接完正在训练的旧参考进程，再从新的独立入口串联正式分析。"""
from pathlib import Path
import os
import signal
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[3]
RUN = ROOT / "data/cache/b-full-runs"
SEED = RUN / "AT14/seed-0"
PROGRAM = "full-reproduction/B/AT14/stages.py"


def main():
    pid = int((RUN / "AT14-seed0.pid").read_text())
    marker = SEED / "reference/COMPLETE"

    def legacy_is_running():
        status = subprocess.run(["ps", "-p", str(pid), "-o", "command="], capture_output=True, text=True)
        return "full-reproduction/B/AT14/train.py" in status.stdout

    print(f"等待旧版参考 PID {pid}", flush=True)
    while not marker.exists() and legacy_is_running():
        time.sleep(1)
    if not marker.exists():
        raise SystemExit("旧版参考退出且后验没有完成标记")
    # 旧脚本下一步会进入单片路径；参考后验与模型均已落盘后接管。
    if legacy_is_running():
        os.kill(pid, signal.SIGTERM)
        while legacy_is_running():
            time.sleep(1)
    for folder in sorted(SEED.glob("AT14-*")):
        if folder.is_dir():
            folder.rename(SEED / ("legacy-single-section-" + folder.name))
    reference = SEED / "reference-10000-v2"
    spatial = SEED / "joint-spatial-v2"
    stages = [
        (reference, [PROGRAM, "reference-only", "--out", str(reference), "--model",
                     str(SEED / "reference/model"), "--draws", "10000"]),
        (spatial, [PROGRAM, "joint-spatial", "--out", str(spatial), "--reference",
                   str(reference), "--epochs", "6000"]),
    ]
    for folder, command in stages:
        if not (folder / "COMPLETE").exists():
            subprocess.run([sys.executable, "-u", *command], cwd=ROOT, check=True)
    subprocess.run([sys.executable, "-u", "full-reproduction/B/NMF/search.py", str(spatial),
                    str(RUN / "NMF-AT14-new-v2")], cwd=ROOT, check=True)


if __name__ == "__main__":
    main()
