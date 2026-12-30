#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}"
export OPENBLAS_NUM_THREADS=1
for check in levels roots cells mw bands
do
    python -B "$check.py" | diff -u "$check.txt" -
    printf '%s passed\n' "$check"
done
