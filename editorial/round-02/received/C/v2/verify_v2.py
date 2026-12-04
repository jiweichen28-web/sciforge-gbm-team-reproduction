"""Check submitted SVG styles and geometry, PNG metadata and frozen data keys."""
import csv
import hashlib
import math
import re
from fractions import Fraction
from pathlib import Path
from xml.etree import ElementTree as ET

from matplotlib.font_manager import findfont
from PIL import Image

ROOT = Path(__file__).resolve().parent
V1 = ROOT.parent / "v1"


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


ns = "{http://www.w3.org/2000/svg}"
root = ET.parse(ROOT / "main.svg").getroot()
x0, y0, width, height = map(float, root.attrib["viewBox"].split())
width_pt = float(root.attrib["width"].removesuffix("pt"))
height_pt = float(root.attrib["height"].removesuffix("pt"))
assert math.isclose(width_pt * 25.4 / 72, 183, abs_tol=1e-5)
assert math.isclose(height_pt * 25.4 / 72, 98, abs_tol=1e-5)
assert (x0, y0, width, height) == (0, 0, width_pt, height_pt)
labels = root.findall(f".//{ns}text")
assert len(labels) == 21
assert set(t.text for t in labels) >= {"FO-1", "FO-2", "Clone 1", "Clone 2", "Selected nuclei (%)"}
parents = {item: parent for parent in root.iter() for item in parent}
for label in labels:
    assert label.text.isascii()
    node, styles = label, {}
    while node is not None:
        assert not node.get("transform") or re.fullmatch(r"rotate\(-?(?:0|90) [\d.]+ [\d.]+\)", node.get("transform"))
        for pair in node.get("style", "").split(";"):
            if ":" in pair:
                name, value = pair.split(":", 1)
                styles.setdefault(name.strip(), value.strip())
        if node.get("fill"):
            styles.setdefault("fill", node.get("fill"))
        node = parents.get(node)
    assert styles["font-family"] == "'Arial'"
    assert styles.get("fill", "#000000") in {"#000000", "#000", "black"}
    assert float(styles["font-size"].removesuffix("px")) * min(width_pt/width, height_pt/height) == 8.5
print(f"SVG: {len(labels)} English text nodes, Arial, black, effective 8.5 pt, 183 × 98 mm.")
print("Arial:", findfont("Arial", fallback_to_default=False))

with Image.open(ROOT / "main.png") as im:
    assert im.mode == "RGBA" and im.size == (2161, 1157)
    assert all(abs(dpi - 300) < .01 for dpi in im.info["dpi"])
    print("PNG:", im.size, "at 300 dpi.")
    im.verify()

v1, v2 = (read(folder / "plot_input.tsv") for folder in [V1, ROOT])
keys = ["source_commit", "probability_gt", "site", "selection", "clone", "level",
        "state", "n", "clone_n", "fraction", "supported"]
assert [tuple(r[k] for k in keys) for r in v1] == [tuple(r[k] for k in keys) for r in v2]
assert len(v2) == 36
for i, expected in enumerate([(537,7), (182,5), (731,4), (399,5)]):
    group = v2[9*i:9*i+9]
    assert (int(group[0]["clone_n"]), sum(r["supported"] == "True" for r in group)) == expected
    assert sum(Fraction(int(r["n"]), int(r["clone_n"])) for r in group) == 1
print("Four 100% bars: counts, denominators, order, proportions and support flags match v1.")
marker_file = ROOT / "marker_effects.tsv"
sha = hashlib.sha256(marker_file.read_bytes()).hexdigest()
assert sha == "2b757b5a7f03497426806a1416f3c138c942d6faf1f180c09c79d91764832bce"
pooled = {r["gene"]: r for r in read(marker_file) if r["patient"] == "pooled" and r["reference"] == "other_malignant"}
assert len(pooled) == 8
for gene in ("HILPDA","BNIP3L","VEGFA","AKAP12"):
    assert float(pooled[gene]["rna_delta"]) > 0 and float(pooled[gene]["atac_delta"]) > 0
for gene in ("AQP4","SLC1A3"):
    assert float(pooled[gene]["rna_delta"]) < 0 < float(pooled[gene]["atac_delta"])
print("Frozen marker table SHA-256 and eight pooled comparator rows verified.")
