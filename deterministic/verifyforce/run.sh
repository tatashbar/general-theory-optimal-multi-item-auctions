#!/bin/sh
set -eu
cd "$(dirname "$0")"
for task in path path-audit; do
    g++ -O3 -std=c++17 -fPIC -shared "$task.cpp" -o "$task.so"
    python3 -B check.py "$task" > "$task.log"
    cat "$task.log"
    diff -u results.txt "$task.log"
done
