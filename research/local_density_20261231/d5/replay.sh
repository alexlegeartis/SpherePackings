#!/usr/bin/env bash
# Run in a clean copy. Inputs are supplied locally. This wrapper uses no network.
set -euo pipefail
if [ "$#" -ne 3 ]; then
    echo 'Usage: bash replay.sh Nowicki.zip /path/sp2 /path/SpherePackings' >&2
    exit 2
fi
python_command="${PYTHON:-python3}"
zipfile="$(realpath "$1")"
sp2="$(realpath "$2")"
export SPHERE="$(realpath "$3")"
export U="$sp2/sprint/a44/d5" A="$sp2/sprint/a44"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
mkdir -p record
run_step() {
    local label="$1"
    shift
    "$python_command" -B -u "$@" 2>&1 | tee "record/$label.log"
}
run_step inputs prepare.py "$zipfile"
run_step angles ownang.py &
angle_pid=$!
run_step wedges verify_wedge.py &
wedge_pid=$!
run_step exterior "$SPHERE/research/natural_upper_20261230/inputs.py" 5 "$sp2" &
exterior_pid=$!
run_step fees fees.py
run_step transfers transfers.py
run_step radial ownrad.py
wait "$angle_pid"
wait "$wedge_pid"
wait "$exterior_pid"
run_step result ledger.py
