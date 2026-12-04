"""Install the seven sealed C figures without changing their bytes."""
import hashlib
from pathlib import Path
import shutil

source = Path("full-reproduction/incoming/C-publication-e2e06e8/full-reproduction/C/publication-4468d2a")
destination = Path(__file__).resolve().parent / "figures"
manifest = {}
for line in (source / "delivery.sha256").read_text().splitlines():
    digest, name = line.split("  ", 1)
    file = source / name
    with file.open("rb") as handle:
        if hashlib.file_digest(handle, "sha256").hexdigest() != digest:
            raise ValueError(f"Sealed C file differs: {file}")
    manifest[Path(name)] = digest
for stem in ("05-gliosis-tensor", "06-spp1-cd44", "07-organoid-labels", "08-organoid-counts",
             "S03-at3-roi", "S04-at10-clones", "S05-pseudotime"):
    for suffix in ("pdf", "svg", "png", "tsv"):
        name = Path("figures") / f"{stem}.{suffix}"
        if name not in manifest:
            raise ValueError(f"C manifest lacks {name}")
        shutil.copyfile(source / name, destination / name.name)
