"""Check the assembled deliverables without rerendering them."""
from pathlib import Path
import re
import subprocess
import sys
from xml.etree import ElementTree

import pandas as pd
from PIL import Image


EXPECTED = {
    "01-hypoxia-pathology": {"A", "B"},
    "02-pseudopalisade-umi": {"A", "B", "A/B"},
    "03-xenium": {"A", "B"},
    "11-at14": set("ABCDEF") | {"A–F"},
    "S02-rna-visium": {"A", "B"},
    "S06-pseudopalisade": {"A", "B", "A/B"},
    "S08-sensitivity": {"A", "B"},
}


def verify(root):
    files = set(path.name for path in root.iterdir() if path.is_file())
    outputs = {f"{stem}.{ext}" for stem in EXPECTED for ext in ("pdf", "svg", "png", "tsv")}
    assert files == outputs | {"sources.sha256"}
    palette = {"#69a9ba", "#e3a767", "#ad93c5", "#84b88a"}
    neutral = {"#454545", "#8c8c8c", "#cccccc", "#000000", "#ffffff"}
    used = set()
    for stem, panels in EXPECTED.items():
        pdf, svg, png, tsv = (root / f"{stem}.{ext}" for ext in ("pdf", "svg", "png", "tsv"))
        info = subprocess.check_output(["pdfinfo", str(pdf)], text=True)
        width, height = map(float, re.search(r"Page size:\s+([\d.]+) x ([\d.]+) pts", info).groups())
        assert abs(width * 25.4 / 72 - 183) < .01 and re.search(r"Pages:\s+1\b", info)
        fonts = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        assert fonts and all("ArialMT" in line and line.split()[-5:-2] == ["yes"]*3 for line in fonts)
        colors = set(re.findall(r"#[0-9a-f]{6}(?![0-9a-f])", svg.read_text().lower()))
        assert colors & palette and colors <= palette | neutral, (stem, colors)
        used.update(colors & palette)
        root_svg = ElementTree.parse(svg).getroot()
        labels = root_svg.findall(".//{http://www.w3.org/2000/svg}text")
        assert labels and not root_svg.findall(".//{http://www.w3.org/2000/svg}image")
        for label in labels:
            style = label.attrib["style"]
            assert "Arial" in style and float(re.search(r"font-size: ([\d.]+)px", style)[1]) >= 9
            assert "fill:" not in style or "fill: #000000" in style
        with Image.open(png) as raster:
            dpi = raster.info["dpi"]
            assert min(dpi) >= 300
            assert abs(raster.width - width / 72 * dpi[0]) <= 2
            assert abs(raster.height - height / 72 * dpi[1]) <= 2
            assert raster.getpixel((0, 0))[:3] == (255, 255, 255)
        table = pd.read_csv(tsv, sep="\t")
        assert set(table.panel) == panels and table.source_path.notna().all() and table.source_line.ge(2).all()
        print(f"{stem}\t{width*25.4/72:.2f} mm\t{dpi[0]:.2f} dpi\t{len(labels)} editable labels\t{len(table)} TSV rows")

    assert used == palette


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
