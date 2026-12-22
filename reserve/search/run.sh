#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-3}"
unset PYTHONOPTIMIZE
if [ -e candidates ] || [ -e as2.npy ]; then
    echo "Run in a new copy of the extracted archive." >&2
    exit 1
fi
mkdir -p candidates/certificates
ln -s ../../previous candidates/previous
cp -R ../code candidates/code
for lib in opt asym shift; do
    g++ -std=c++17 -O3 -fPIC -shared -fopenmp "$lib.cpp" -o "$lib.so"
done
python3 initialize.py
python3 prefit.py 42 22 .4977
python3 prefit.py 45 23 .47223
python3 prefit.py 0 0 .4977
python3 prefit.py large 45 23 .431
python3 four.py
python3 small.py .025 as2
python3 freeze.py
for job in check_reserve check_large replay_reserve replay_large; do
    python3 "candidates/code/$job.py" > "candidates/$job.txt"
    tail -1 "candidates/$job.txt"
done
