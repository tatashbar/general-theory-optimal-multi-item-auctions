#!/bin/sh
# Default runs the new computations. "all" also replays the two original suites.
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 revision/check_numbering.py
sh weighted_code/verify.sh
(cd weighted_code && PYTHONPATH=../code python3 -c 'import scores; from test_general import uniform; uniform(scores)')
python3 ironingcheck/check.py
python3 buyer/verify_sja.py > "$tmp/dimensions"
diff -u buyer/check.log "$tmp/dimensions"
tail -1 "$tmp/dimensions"
if [ "$#" -gt 0 ] && [ "$1" = all ]; then
    sh verify.sh full
    sh reserve/verify.sh
fi
echo "Requested replication checks passed."
