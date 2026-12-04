#!/bin/sh
set -eu
test "$#" = 3
analysis=$1
plot=$2
out=$3
d=full-reproduction/C/L05-formal-v1
mkdir "$out"
mkdir "$out/mpl"
export MPLCONFIGDIR="$(cd "$out/mpl" && pwd)"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
"$analysis" -B "$d/audit.py" "$out"
"$plot" -B "$d/plot.py" "$out" "$out"
