#!/bin/sh
set -eu

if [ "$#" != 3 ]; then
    printf 'Usage: %s ANALYSIS_PYTHON PLOT_PYTHON NEW_OUTPUT_DIRECTORY\n' "$0" >&2
    exit 2
fi
analysis=$1
plot=$2
out=$3
support=full-reproduction/C/L05-search-portable-v1
frozen=full-reproduction/C/L05-search-v1
production=full-reproduction/C/tensor-gliosis
test -f "$frozen/output.sha256"
(cd "$frozen" && shasum -a 256 -c output.sha256)
mkdir "$out"
mkdir "$out/mpl"
export MPLCONFIGDIR="$(cd "$out/mpl" && pwd)"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
{
    "$analysis" -B - <<'PY'
from importlib.metadata import version
import sys
print("analysis.python", sys.version.replace("\n", " "))
for name in ["matplotlib","numpy","pandas","scipy","kneed","tensorly","cell2cell"]:
    print("analysis."+name,version(name))
PY
    "$plot" -B - "$support/plot-requirements.lock" <<'PY'
from hashlib import file_digest
from importlib.metadata import distributions
from pathlib import Path
import platform, sys
from matplotlib.font_manager import findfont
assert platform.python_version() == "3.12.14", platform.python_version()
print("plot.python", sys.version.replace("\n", " "))
normalize = lambda s: s.lower().replace("_","-")
got = {normalize(d.metadata["Name"]):d.version for d in distributions()}
lock = dict(line.split("==",1) for line in Path(sys.argv[1]).read_text().splitlines())
assert got == lock, {"expected":lock,"installed":got}
for name, version in sorted(got.items()):
    print("plot."+name,version)
font = Path(findfont("Arial",fallback_to_default=False)).resolve()
with font.open("rb") as f:
    print("arial.sha256", file_digest(f,"sha256").hexdigest())
print("arial.path",font)
PY
    pdftotext -v 2>&1
} > "$out/environment.txt"
"$analysis" -B "$frozen/audit.py" "$production" "$out" > "$out/audit.log"
"$analysis" -B "$frozen/author.py" "$out"
"$plot" -B "$frozen/plot.py" "$out" "$out"
"$analysis" -B - "$frozen" "$out" <<'PY'
from hashlib import file_digest
from pathlib import Path
import difflib,sys
frozen,out=map(Path,sys.argv[1:])
names=["seed-keys.tsv","rank-summary.tsv","kneedle.json","author-rank.json",
       "input-fingerprint.json","main.svg","main.pdf","main.png"]
def digest(p):
    with p.open("rb") as f: return file_digest(f,"sha256").hexdigest()
mismatches=[]
with (out/"comparison.tsv").open("w") as log:
    log.write("file\tfrozen_sha256\treplay_sha256\tbyte_identical\n")
    for name in names:
        a,b=digest(frozen/name),digest(out/name)
        log.write(f"{name}\t{a}\t{b}\t{a==b}\n")
        if a!=b: mismatches.append(name)
if "main.svg" in mismatches:
    old,new=((p/"main.svg").read_text().splitlines(keepends=True) for p in (frozen,out))
    (out/"svg.diff").write_text("".join(difflib.unified_diff(old,new,fromfile="frozen",tofile="replay")))
if mismatches:
    sys.exit("Byte mismatches: "+", ".join(mismatches))
print("All eight frozen outputs reproduced byte for byte.")
PY
