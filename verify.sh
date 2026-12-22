#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
python3 code/scores.py > "$tmp/iterations.txt"
python3 code/lift.py > "$tmp/lift.txt"
python3 code/deterministic.py
python3 code/center_test.py
python3 code/lower.py > "$tmp/lower.txt"
python3 code/benchmarks.py > "$tmp/benchmarks.txt"
echo "Scores, payments, continuous menu and benchmarks recomputed."
python3 code/check_grids.py > "$tmp/grids.txt"
python3 code/parity.py >> "$tmp/grids.txt"
for name in iterations lift lower benchmarks grids; do
    diff -u "certificates/$name.txt" "$tmp/$name.txt"
done
echo "Exact grids and parity checked."
if [ "${1:-full}" = full ]; then
    g++ -std=c++17 -O3 -fopenmp code/upper.cpp -lz -o "$tmp/upper"
    "$tmp/upper" certificates/stream.z 64 1 > "$tmp/upper.txt"
    "$tmp/upper" certificates/stream.z 128 4 >> "$tmp/upper.txt"
    diff -u certificates/upper.txt "$tmp/upper.txt"
    cat "$tmp/upper.txt"
fi
echo "All requested checks passed."
