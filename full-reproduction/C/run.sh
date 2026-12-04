#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
base=full-reproduction/C
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 NUMEXPR_NUM_THREADS=2
export NUMBA_NUM_THREADS=2 MPLBACKEND=Agg PYTHONUNBUFFERED=1
export MPLCONFIGDIR="$PWD/$base/environment/mpl"
py="$base/environment/.venv/bin/python"
for route in gliosis other; do
    date -u >> "$base/liana-$route/run.log"
    /usr/bin/time -l "$py" "$base/run_liana.py" "$route" >> "$base/liana-$route/run.log" 2>&1
done
for route in gliosis other; do
    date -u >> "$base/tensor-$route/run.log"
    /usr/bin/time -l "$py" "$base/run_tensor.py" "$route" >> "$base/tensor-$route/run.log" 2>&1
done
