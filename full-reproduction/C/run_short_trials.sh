#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
base=full-reproduction/C
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONUNBUFFERED=1
py="$base/spacetree/.venv/bin/python"
shasum -a 256 -c "$base/trial-inputs.sha256"
if [ ! -s "$base/gbo/scanvi-trial/done.json" ]; then
    /usr/bin/time -l /usr/bin/nice -n 12 "$py" "$base/gbo/run_scanvi_trial.py" >> "$base/gbo/scanvi-resume.log" 2>&1
fi
if [ ! -s "$base/spacetree/done.json" ]; then
    /usr/bin/time -l /usr/bin/nice -n 12 "$py" "$base/spacetree/run_spacetree.py" >> "$base/spacetree/resume.log" 2>&1
fi
