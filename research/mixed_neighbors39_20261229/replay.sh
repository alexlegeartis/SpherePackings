#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}"
temporary="$(mktemp -d)"
trap 'rm -f -- "$temporary/patch" && rmdir -- "$temporary"' EXIT
python3 -B unrestricted.py
"${CXX:-g++}" -std=c++17 -Wall -Wextra -Wshadow -O3 -march=native -fopenmp patch.cpp -o "$temporary/patch"
"$temporary/patch"
