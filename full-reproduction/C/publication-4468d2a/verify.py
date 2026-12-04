"""Check figure set, editable typography, vector PDFs and raster export dimensions."""
import re
import subprocess
from pathlib import Path
import xml.etree.ElementTree as ET

import pandas as pd
from PIL import Image

HERE = Path(__file__).resolve().parent
WIDTH = 183 / 25.4 * 72
NS = "{http://www.w3.org/2000/svg}"
PANEL_COUNTS = {
    "05": {"A": 35, "B": 3435, "C": 20, "D": 15},
    "06": {"A": 21, "B": 21}, "07": {"A": 120},
    "08": {"A": 10, "B": 10, **dict.fromkeys("CDEF", 16)}, "S03": {"A": 28},
    "S04": dict.fromkeys("ABCD", 54), "S05": {"A": 90, "B": 3},
}


def command(*args):
    return subprocess.check_output(args, text=True)


def main():
    out = HERE / "figures"
    index = pd.read_csv(HERE / "figure-index.tsv", sep="\t").query("owner == 'C'")
    assert {f.name for f in out.iterdir()} == {
        f"{stem}.{ext}" for stem in index.stem for ext in ["png", "svg", "pdf", "tsv"]}
    for item in index.itertuples():
        base = out / item.stem
        d = pd.read_csv(base.with_suffix(".tsv"), sep="\t")
        assert d.panel.value_counts().to_dict() == PANEL_COUNTS[item.id]
        if item.id == "06":
            target = d[d.gene.eq("CD44")]
            assert target.groupby("panel").donor.nunique().to_dict() == {"A": 7, "B": 7}
            assert not target.duplicated(["panel", "donor"]).any()
        if item.id == "08":
            direct = d[d.panel.isin(["A", "B"])]
            assert direct.n_sections.eq(8).all()
            assert (direct.positive_percent - 100 * direct.positive_cells / direct.n_cells).abs().lt(1e-10).all()
        svg = ET.parse(base.with_suffix(".svg")).getroot()
        assert abs(float(svg.attrib["width"].removesuffix("pt")) - WIDTH) < .001
        assert not svg.findall(f".//{NS}image")
        labels = svg.findall(f".//{NS}text")
        assert labels
        for el in labels:
            style = dict(s.strip().split(": ", 1) for s in el.attrib["style"].split(";"))
            assert style["font-family"] == "'Arial'"
            assert float(style["font-size"].removesuffix("px")) >= 9
            assert style.get("fill", "#000000") == "#000000"
        height = float(svg.attrib["height"].removesuffix("pt"))
        with Image.open(base.with_suffix(".png")) as png:
            xdpi, ydpi = png.info["dpi"]
            assert min(xdpi, ydpi) >= 300 and abs(xdpi - 320) < .1
            assert abs(png.width / xdpi * 72 - WIDTH) < .25
            assert abs(png.height / ydpi * 72 - height) < .25
            assert png.convert("RGB").getpixel((0, 0)) == (255, 255, 255)
        pdf = str(base.with_suffix(".pdf"))
        pdf_info = command("pdfinfo", pdf)
        assert re.search(r"^Pages:\s+1$", pdf_info, re.M)
        w, h = re.search(r"Page size:\s+([\d.]+) x ([\d.]+) pts", pdf_info).groups()
        assert abs(float(w) - WIDTH) < .01 and abs(float(h) - height) < .01
        assert all("Arial" in line.split()[0] and "yes" in line.split()
                   for line in command("pdffonts", pdf).splitlines()[2:])
        assert len(command("pdfimages", "-list", pdf).splitlines()) == 2
        bbox = ET.fromstring(command("pdftotext", "-bbox", pdf, "-"))
        words = bbox.findall(".//{*}word")
        assert words
        for word in words:
            r = word.attrib
            assert 0 < float(r["xMin"]) < float(r["xMax"]) < float(w), word.text
            assert 0 < float(r["yMin"]) < float(r["yMax"]) < float(h), word.text
        print(f"{item.stem}: {len(d)} panel rows, {len(labels)} SVG text elements, 1 vector PDF, 320 dpi")


if __name__ == "__main__":
    main()
