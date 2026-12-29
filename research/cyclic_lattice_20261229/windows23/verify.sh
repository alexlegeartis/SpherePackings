#!/bin/sh
# The rank-22 replay needs NumPy. Both new checkers use the standard library.
set -eu
cd "$(dirname "$0")"
if [ -z "${PYTHON:-}" ]; then
    PYTHON=python3
    for candidate in ../.venv/bin/python ../../.venv/bin/python ../../../../.venv/bin/python; do
        if [ -x "$candidate" ]; then
            PYTHON="$candidate"
            break
        fi
    done
fi
"$PYTHON" -B ../check.py ../certificates/n22.json
"$PYTHON" -B check_thresholds.py
"$PYTHON" -B check_barrier.py
