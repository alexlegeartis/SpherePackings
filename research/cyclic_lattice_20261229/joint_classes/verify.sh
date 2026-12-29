#!/bin/sh
set -eu
cd "$(dirname "$0")"
PYTHON=${PYTHON:-python3}
"$PYTHON" -B replay.py
"$PYTHON" -B check_witnesses.py
"$PYTHON" -B check_limit.py
