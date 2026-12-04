"""Build the frozen AT14 published matrix without writing data or fitting."""
import argparse
import fcntl
import json
from pathlib import Path
import subprocess
import sys
import time

from threadpoolctl import threadpool_info, threadpool_limits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "patient-handoff-6679176"))
from handoff import INDEX, LEGACY, LOCKS, RUN, identity, original_input, patients, target

EXPECTED = {
    "matrix_sha256": "33d954288476f782ba9f27b2e3ce81290e7a1e0d43f04a8822f90e82e5c72317",
    "spot_sha256": "962c559432bcda93d266b12392ea7468d97a57546d0c21d5797a95619a8f9c34",
    "state_sha256": "f0322ecfeb38ce99480ddb0210c40b39ecbfdbdd78aa7d7877d371a9ef999d04",
    "search_sha256": "cc034a640544f0884a5de30df0e6cae939ba9eacea572836edad4704112e18b2",
}


def queue_snapshot():
    queue = sorted(patients().patient.unique())
    log = (RUN / "NMF-publisher.log").read_text(errors="replace").splitlines()
    started = [line.split()[0] for line in log if line.split() and line.split()[0] in queue]
    latest = started[-1] if started else None
    command = subprocess.run(["ps", "-p", "33678", "-o", "command="],
                             capture_output=True, text=True).stdout.strip()
    markers = [p for p in queue if (LEGACY / p / "COMPLETE").is_file()]
    root = LEGACY / latest if latest else LEGACY
    checkpoints = sorted(p.name for p in root.glob("rank*.npz"))
    return dict(order=queue, latest=latest, pid_33678_command=command, legacy_completed=markers,
                latest_checkpoint=checkpoints[-1] if checkpoints else None)


def main(patient, out):
    if patient != "AT14":
        raise ValueError("This preparation is explicitly scoped to AT14")
    root = target(out)
    proposed = root / patient
    if proposed.is_symlink() or proposed.resolve().parent != root:
        raise ValueError("Planned patient target escapes isolated tree")
    lock_path = LOCKS / f"{patient}.lock"
    before = queue_snapshot()
    if (LEGACY / patient / "COMPLETE").is_file() or (proposed / "COMPLETE").is_file():
        raise ValueError("AT14 completion marker already exists; audit read-only before selecting a source")
    try:
        handle = lock_path.open("r")
    except FileNotFoundError as exc:
        raise ValueError("Existing patient lock missing; dry-run will not create it") from exc
    with handle, threadpool_limits(limits=1):
        try:
            fcntl.flock(handle, fcntl.LOCK_SH | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError("Patient write lock is occupied") from exc
        start = time.monotonic()
        frame, inputs = original_input(patient)
        record = identity(patient, frame, inputs)
        elapsed = time.monotonic() - start
        if record["shape"] != [13387,89] or any(record[k] != value for k,value in EXPECTED.items()):
            raise ValueError("AT14 input or the original solver differs from the approved read-only baseline")
        after = queue_snapshot()
        blockers = ["Production fit awaits A’s explicit approval"]
        if after["pid_33678_command"]:
            blockers.append("Legacy writer is outside the AT14 lock; no mechanically enforced exclusion")
        if after["latest"] in ("AT13","AT14") or (LEGACY / patient).exists():
            blockers.append("Legacy queue at predecessor or AT14 directory exists")
        if any((p / patient).exists() for p in RUN.glob("NMF-handoff-*") if p != root):
            blockers.append("An isolated AT14 directory exists; distinguish fixture and production before adoption")
        print(json.dumps(dict(record=record, build_fingerprint_seconds=elapsed, lock=str(lock_path),
            proposed_output=str(proposed), read_only=True, blockers=blockers, queue_before=before,
            queue_after=after, threads=threadpool_info(), sections={key: int(n) for key, n in frame.groupby(level=0).size().items()}),
            indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--patient",required=True,choices=("AT14",))
    p.add_argument("--out",required=True,type=Path)
    main(**vars(p.parse_args()))
