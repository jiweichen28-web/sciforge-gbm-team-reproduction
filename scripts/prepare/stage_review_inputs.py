"""Restore byte-identical review handoffs from the role commits in this repository."""
import csv
from hashlib import sha256
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parents[2]


def read_table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def main():
    sources = {
        (row["sender"], row["source"]): row["commit"]
        for row in read_table(ROOT / "verification/review-sources.tsv")
    }
    transfers = read_table(ROOT / "verification/transfer-log.tsv")
    staged = set()
    for row in transfers:
        source = row["source"]
        source_commit = sources.get((row["sender"], source))
        if source_commit is None:
            continue
        target = ROOT / row["destination"]
        content = subprocess.check_output(["git", "show", f"{source_commit}:{source}"], cwd=ROOT)
        digest = row["sha256"]
        if sha256(content).hexdigest() != digest:
            raise ValueError(f"Source digest mismatch for {source_commit}:{source}")
        if target.exists():
            if sha256(target.read_bytes()).hexdigest() != digest:
                raise ValueError(f"Existing review input differs: {target}")
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            with target.open("xb") as stream:
                stream.write(content)
        staged.add(target)
    print(f"Verified {len(staged)} review inputs")


if __name__ == "__main__":
    main()
