"""后台启动或检查 B 的 AT14 进程，状态保存在工作区缓存。"""
import fcntl
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[3]
RUN = ROOT / "data/cache/b-full-runs"
RUN.mkdir(parents=True, exist_ok=True)
with (RUN / "launch.lock").open("w") as lock:
    fcntl.flock(lock, fcntl.LOCK_EX)
    pid_file = RUN / "AT14-seed0.pid"
    if pid_file.exists():
        pid = int(pid_file.read_text())
        current = subprocess.run(["ps", "-p", str(pid), "-o", "command="], capture_output=True, text=True)
        if "full-reproduction/B/AT14/train.py" in current.stdout:
            raise SystemExit(f"AT14 进程已在运行，PID {pid}")
    environment = dict(os.environ, OMP_NUM_THREADS="3", OPENBLAS_NUM_THREADS="3",
                       VECLIB_MAXIMUM_THREADS="3", PYTHONUNBUFFERED="1")
    with (RUN / "AT14-seed0.log").open("ab") as log:
        process = subprocess.Popen(
            [str(ROOT / "data/cache/b-full-env/bin/python"), "-u", "full-reproduction/B/AT14/train.py",
             "--out", "data/cache/b-full-runs/AT14", "--seed", "0"],
            cwd=ROOT, env=environment, stdin=subprocess.DEVNULL, stdout=log,
            stderr=subprocess.STDOUT, start_new_session=True)
    pid_file.write_text(f"{process.pid}\n")
    print(process.pid)
