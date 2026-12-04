"""Exercise the new wrapper against the original solver on an isolated small input."""
import argparse
import json
import os
from pathlib import Path
import resource
import shutil
import subprocess
import sys
import time

import numpy as np
from threadpoolctl import threadpool_limits

import handoff as h


def sample(phase, started):
    print(json.dumps(dict(phase=phase, elapsed_s=time.monotonic()-started,
                          maxrss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)), flush=True)


def refusal(label, fn):
    try:
        fn()
    except (ValueError, FileNotFoundError) as exc:
        print(f"PASS rejection: {label}: {exc}", flush=True)
    else:
        raise AssertionError(label)


def main(root):
    root = h.target(root)
    root.mkdir()
    data = root / "fixture"
    data.mkdir()
    started = time.monotonic()
    rng = np.random.default_rng(6679176)
    for patient in ("AT14", "AT3"):
        n, k = 96, 54
        x = rng.uniform(.01, 1, (n, 5)) @ rng.uniform(.01, 1, (5, k))
        np.savez(data / f"{patient}.npz", X=x, sections=np.repeat([patient+"-fixture-1", patient+"-fixture-2"], n//2),
                 spots=np.array([f"fixture-{j:03}" for j in range(n)]),
                 states=np.array([f"state-{j:02}" for j in range(k-1,-1,-1)]))
    sample("fixture-build", started)

    def load(patient):
        return h.fixture(data, patient)

    reference = root / "old-recipe"
    frame, sources = load("AT14")
    with threadpool_limits(limits=1):
        h.search.search(frame, reference, h.search.RANKS)
        old_seal = h.verify_all(reference, frame, h.identity("AT14", frame, sources), legacy=True)
    sample("old-recipe-fit-and-disk", started)
    assert len(old_seal["files"]) == 94
    new = h.RUN / f"{root.name}-resumed"
    sibling = h.RUN / f"{root.name}-other"
    command = [sys.executable, "-u", str(h.HERE / "handoff.py"), "--fixture", str(data)]
    registry = [str(root), str(new), str(sibling)]
    (root / "outputs.json").write_text(json.dumps(registry, indent=2))

    with h.patient_lock("AT14") as lock:
        second = subprocess.run(command + ["--patients", "AT14", "--out", str(sibling)],
                                capture_output=True, text=True)
        assert second.returncode and "already has an owner" in second.stderr
        print(f"PASS cross-output same-patient rejection: {lock}; pid={os.getpid()}", flush=True)
        distinct = subprocess.run(command + ["--patients", "AT3", "--out", str(sibling)],
                                  capture_output=True, text=True, check=True)
        print(distinct.stdout, end="")
        assert (sibling / "AT3/COMPLETE").is_file() and not (sibling / "AT14").exists()
    sample("independent-patient-fit-and-disk", started)

    class DeliberateStop(ValueError):
        pass

    fitdir = new / "AT14"

    def stop(path):
        if path.name == "rank50-seed03.npz":
            sample("rank50-checkpoint-after-land", started)
        if path.name == "rank10-seed04.npz" and not (fitdir / "rank10-seed05.npz").exists():
            raise DeliberateStop("injected after the fifth journaled checkpoint")

    refusal("controlled interruption", lambda: h.run_one("AT14", new, load, stop))
    prior = h.checked_files(fitdir)
    assert len(prior) == 5

    def sample_50(path):
        if path.name == "rank50-seed03.npz":
            sample("rank50-fit-and-disk", started)

    h.run_one("AT14", new, load, sample_50)
    assert all(h.sha(fitdir / name) == digest for name, digest in prior.items())
    for name in h.checkpoint_names():
        with np.load(reference / name) as a, np.load(fitdir / name) as b:
            for key in ("W", "H", "iterations", "error", "converged"):
                np.testing.assert_array_equal(a[key], b[key])
    for name in ("state_keys.tsv", "spot_keys.tsv", "fit_diagnostics.tsv", "rank_stability.jsonl"):
        assert h.sha(reference / name) == h.sha(fitdir / name)
    print("PASS 90 restart keys exact W/H, error, iterations, convergence and all nine stability rows")

    refusal("legacy root target", lambda: h.target(h.LEGACY))
    refusal("unknown patient", lambda: h.whitelist(["AT99"]))
    changed, provenance = load("AT14")
    changed.iloc[0, 0] += 1
    refusal("different input", lambda: h.run_one("AT14", new, lambda _: (changed, provenance)))

    # Keep all altered test objects apart from the accepted run and leave them intact.
    for label in ("bad-config", "missing", "sha-conflict"):
        corruption = h.RUN / f"{root.name}-{label}"
        shutil.copytree(fitdir, corruption / "AT14")
        patient = corruption / "AT14"
        if label == "bad-config":
            record = json.loads((patient / "input.json").read_text())
            record["config"]["tol"] = .002
            h.freeze_json(patient / "input.json", record)
        elif label == "missing":
            victim = patient / "rank50-seed09.npz"
            victim.rename(patient / "preserved-rank50-seed09.npz")
        else:
            victim = patient / "rank50-seed09.npz"
            shutil.copyfile(victim, patient / "preserved-rank50-seed09.npz")
            with victim.open("ab") as f:
                f.write(b"simulated conflict")
        refusal(label, lambda: h.run_one("AT14", corruption, load))
        print(f"Preserved fixture evidence: {patient}", flush=True)
    h.run_one("AT14", new, load)
    sample("verification-end", started)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    main(parser.parse_args().root)
