#!/bin/sh
# Watch only C's receipts; compare author outputs only after independent completion.
set -eu
cd "$(dirname "$0")/../.."
base=full-reproduction/C
py="$base/environment/.venv/bin/python"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MPLBACKEND=Agg PYTHONUNBUFFERED=1 MPLCONFIGDIR="$PWD/$base/environment/mpl"
while :; do
    "$py" "$base/status.py" > "$base/live-receipt.tmp"
    mv "$base/live-receipt.tmp" "$base/live-receipt.tsv"
    for route in gliosis other; do
        edge="$base/liana-$route"
        tensor="$base/tensor-$route"
        if [ -s "$edge/done.json" ] && [ ! -s "$edge/post.done" ]; then
            if /usr/bin/nice -n 12 "$py" "$base/compare_communication.py" "$route" >> "$edge/post.log" 2>&1; then
                shasum -a 256 "$edge/done.json" "$edge/author_edge_comparison.tsv" > "$edge/post.done"
            fi
        fi
        if [ -s "$tensor/done.json" ] && [ ! -s "$tensor/post.done" ]; then
            if /usr/bin/nice -n 12 "$py" "$base/compare_communication.py" "$route" --factors >> "$tensor/post.log" 2>&1; then
                shasum -a 256 "$tensor/done.json" "$tensor/author_factor_comparison.tsv" > "$tensor/post.done"
            fi
        fi
    done
    if [ -s "$base/spacetree/done.json" ] && [ ! -s "$base/spacetree/K04-training-verification.json" ]; then
        "$py" "$base/spacetree/verify_training.py" >> "$base/spacetree/verification.log" 2>&1 || :
    fi
    sleep 60
done
