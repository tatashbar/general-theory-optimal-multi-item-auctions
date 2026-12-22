#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -B test_general.py > "$tmp/expected.txt"
diff -u expected.txt "$tmp/expected.txt"
python3 -B run_general.py instance.json --detail > "$tmp/instance_output.json"
diff -u instance_output.json "$tmp/instance_output.json"
cat "$tmp/expected.txt"
for name in unpenalized integrate_lift face_bound
do
    python3 -B "$name.py" > "$tmp/$name.txt"
    diff -u "$name.txt" "$tmp/$name.txt"
    cat "$tmp/$name.txt"
done
