#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=7
g++ -std=c++17 -O3 -ffast-math -march=native -fPIC -shared -fopenmp ../../bound/fit.cpp -o fit.so
g++ -std=c++17 -O3 -ffast-math -march=native -fPIC -shared -fopenmp fast.cpp -o fast.so
python3 -B first.py
python3 -B second.py
python3 -B go.py 48 f48 valid
python3 -B export.py
