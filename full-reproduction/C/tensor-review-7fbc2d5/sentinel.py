"""Full-length Other rank-8 seed-0 sentinel, admitted only during an idle lock."""
import fcntl
from pathlib import Path
import sys

import psutil
import tensorly as tl
from threadpoolctl import threadpool_limits

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root/"tensor-diagnostic-v1"))
from bench import run

assert tl.__version__ == "0.8.1"
with (root/"tensor.lock").open("a+") as lock:
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        sys.exit("Sentinel deferred: production tensor lock is occupied.")
    if psutil.virtual_memory().available < 2 * 1024**3:
        sys.exit("Sentinel deferred: below production memory headroom.")
    tl.set_backend("numpy")
    with threadpool_limits(limits=1):
        run("other", [(8, 0, 500)], 1)
