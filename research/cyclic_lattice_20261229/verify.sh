#!/bin/sh
# Use the project environment when available. PYTHON can specify another interpreter.
set -eu
cd "$(dirname "$0")"
if [ -z "${PYTHON:-}" ]; then
    PYTHON=python3
    for candidate in .venv/bin/python ../.venv/bin/python ../../../.venv/bin/python; do
        if [ -x "$candidate" ]; then
            PYTHON="$candidate"
            break
        fi
    done
fi
"$PYTHON" -B replay.py -j "${JOBS:-4}"
"$PYTHON" -B crosscheck.py
"$PYTHON" -B check_kissing16.py
"$PYTHON" -B check_targets.py
"$PYTHON" -B check_design23.py
"$PYTHON" -B check_windows.py
