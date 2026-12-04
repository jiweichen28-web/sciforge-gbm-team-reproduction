"""Render the revised RNA–ATAC figure from the frozen v1 source."""
import argparse
import shutil
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "figures"))
import render

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--out", type=Path, required=True)
args = parser.parse_args()
source_draw = render.paired
source_tables = render.extracted


def draw(axes, table):
    source_draw(axes, table)
    annotation, = [node for node in axes[1].texts if node.get_text() == "AT3"]
    annotation.set_position((4, -7))
    annotation.set_ha("left")
    annotation.set_va("top")


render.paired = draw
render.extracted = lambda: {"rna-atac": source_tables()["rna-atac"]}
with TemporaryDirectory() as directory:
    sys.argv = [sys.argv[0], "--out", directory]
    render.main()
    shutil.copytree(Path(directory) / "rna-atac", args.out, dirs_exist_ok=True)
