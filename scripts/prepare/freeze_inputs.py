"""Hash exact analysis inputs, including local projections from large sources."""
import argparse
import csv
from pathlib import Path

from manifest import sha256

CACHE = Path("data/cache")
FROZEN = Path("data/frozen_inputs.tsv")

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.verify:
        with FROZEN.open() as handle:
            inputs = list(csv.DictReader(handle, delimiter="\t"))
        mismatches = []
        for row in inputs:
            file = CACHE / row["cache_path"]
            if not file.is_file() or sha256(file) != row["sha256"]:
                mismatches.append(str(file))
        if mismatches:
            raise SystemExit("Missing or changed analysis inputs: " + ", ".join(mismatches))
        return
    input_files = {
        "prepared/rna_obs.tsv.gz": "RNA nucleus obs",
        "prepared/clone_obs.tsv.gz": "AT10 clone nucleus obs",
        "prepared/metacell_rna_markers.tsv.gz": "paired metacell RNA markers",
        "prepared/metacell_atac_markers.tsv.gz": "paired metacell ATAC gene scores",
        "prepared/metacell_shapes.json": "full source metacell shapes",
        "EDFig5i_AT10-BRA-5-FO-1_ST_map.h5ad": "AT10 per-spot clone probabilities",
        "Fig4d_BAF_L0_L1.csv": "per-locus BAF",
        "Fig4g_EDFig5h_AT15-BRA-4-FO-C2-S27_ST_map.h5ad": "AT15 per-spot clone probabilities",
        "hg38_cytoBand.txt.gz": "UCSC hg38 cytobands",
        "41586_2026_11234_MOESM5_ESM.xlsx": "publication metadata",
        "author_code/data/Fig1/Fig1d_cell_state_identities.csv": "author Fig1 comparison",
        "author_code/data/Fig2/Fig2d_network_plot.csv": "author Fig2 comparison",
        "author_code/data/Fig3/Fig3a3.csv": "author Fig3 comparison",
        "author_code/data/Fig4/Fig4b_AT10_clone_composition.csv": "author Fig4 comparison",
        "xenium_study.json": "Xenium biosample and section index",
        "xenium_filelist.json": "complete Xenium file index",
    }
    for file in sorted((CACHE / "prepared/visium").glob("*.tsv*")):
        input_files[str(file.relative_to(CACHE))] = "Visium section-level metadata or spot projection"
    with FROZEN.open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["cache_path", "bytes", "sha256", "role"])
        for path, role in sorted(input_files.items()):
            file = CACHE / path
            writer.writerow([path, file.stat().st_size, sha256(file), role])

if __name__ == "__main__":
    main()
