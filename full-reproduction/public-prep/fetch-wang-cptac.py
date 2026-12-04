"""Fetch the two frozen public Wang et al. 2021 cohort files."""
import hashlib
import os
from pathlib import Path
import subprocess


VERSION = "d6cc6fc7858b2226f7924958a5201c14c6422c05"
STUDY = f"cBioPortal/datahub/{VERSION}/public/gbm_cptac_2021"
CLINICAL = {
    "data_clinical_patient.txt": (22687, "8153cf95a47a7539761b3165887cd656d27d742d141f74206286bc4e37c0f07d"),
    "data_clinical_sample.txt": (11109, "ee5fa1c23306a2376d605b90cc944114c6676fed93169d8d48c63077d40fba7c"),
}


def main():
    cache = Path(os.environ.get("GBM_PUBLIC_CACHE", "data/cache/public_sources")) / "cptac"
    cache.mkdir(parents=True, exist_ok=True)
    for name, (size, expected) in CLINICAL.items():
        url = f"https://media.githubusercontent.com/media/{STUDY}/{name}"
        target = cache / name
        partial = target.with_suffix(".partial")
        subprocess.run(["curl", "-fSsL", "--retry", "4", "--retry-all-errors",
                        "--max-time", "60", "-o", str(partial), url], check=True)
        with partial.open("rb") as stream:
            actual = hashlib.file_digest(stream, "sha256").hexdigest()
        if partial.stat().st_size != size or actual != expected:
            raise ValueError(f"Clinical source checksum failed for {name}")
        partial.replace(target)
        (cache / f"{name}.url").write_text(url + "\n")
        print(name, expected, flush=True)


if __name__ == "__main__":
    main()
