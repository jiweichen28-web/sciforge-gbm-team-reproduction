"""Verify formats and physical size for the C figure package."""
import re
import subprocess
from pathlib import Path
from xml.etree import ElementTree

from PIL import Image

D = Path(__file__).resolve().parent
NS = "{http://www.w3.org/2000/svg}"
SIZES = {"gbo-outlines": 198, "gbo-radial": 82, "clone-space": 129,
         "at3-roi": 83, "latent-time": 124}
print("figure\twidth_mm\theight_mm\teditable_text\tmin_pt\tSVG_images\tPDF_images\tPNG_ppi")
for name, height in SIZES.items():
    svg = ElementTree.parse(D / f"{name}.svg").getroot()
    assert abs(float(svg.attrib["width"][:-2]) - 183 / 25.4 * 72) < 1e-5
    assert abs(float(svg.attrib["height"][:-2]) - height / 25.4 * 72) < 1e-5
    assert not list(svg.iter(NS + "image"))
    texts = list(svg.iter(NS + "text"))
    assert texts
    sizes = []
    for item in texts:
        style = item.get("style", "")
        assert "font-family: 'Arial'" in style
        assert all(ord(char) < 128 or char in "−" for char in "".join(item.itertext()))
        assert re.search(r"\bfill:\s*(?!#000000\b|black\b)\S+", style) is None
        sizes.append(float(re.search(r"font-size: ([\d.]+)px", style)[1]))
    assert min(sizes) >= 8
    pdf = D / f"{name}.pdf"
    for tool in ["pdfimages", "pdffonts"]:
        args = [tool, "-list", str(pdf)] if tool == "pdfimages" else [tool, str(pdf)]
        lines = subprocess.check_output(args, text=True).splitlines()[2:]
        if tool == "pdfimages":
            assert not lines
        else:
            assert lines and all("Arial" in line and "yes yes yes" in line for line in lines)
    with Image.open(D / f"{name}.png") as png:
        png.verify()
    with Image.open(D / f"{name}.png") as png:
        assert all(abs(x - 300) < .01 for x in png.info["dpi"])
        assert abs(png.width - 183 / 25.4 * 300) < 1
        assert abs(png.height - height / 25.4 * 300) < 1
    print(f"{name}\t183\t{height}\t{len(texts)}\t{min(sizes)}\t0\t0\t300")
