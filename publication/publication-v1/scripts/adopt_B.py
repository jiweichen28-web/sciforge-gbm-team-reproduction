"""Install the seven sealed B figures without changing their bytes."""
import hashlib
from pathlib import Path
import shutil

source = Path("full-reproduction/incoming/B-publication-0053053/full-reproduction/B/publication-4468d2a")
destination = Path(__file__).resolve().parent / "figures"
manifest = {}
for line in (source / "output.sha256").read_text().splitlines():
    digest, name = line.split("  ", 1)
    file = source / name
    with file.open("rb") as handle:
        if hashlib.file_digest(handle, "sha256").hexdigest() != digest:
            raise ValueError(f"Sealed B file differs: {file}")
    manifest[Path(name)] = digest
for stem in ("01-hypoxia-pathology", "02-pseudopalisade-umi", "03-xenium", "11-at14",
             "S02-rna-visium", "S06-pseudopalisade", "S08-sensitivity"):
    for suffix in ("pdf", "svg", "png", "tsv"):
        name = Path("figures") / f"{stem}.{suffix}"
        if name not in manifest:
            raise ValueError(f"B manifest lacks {name}")
        shutil.copyfile(source / name, destination / name.name)
