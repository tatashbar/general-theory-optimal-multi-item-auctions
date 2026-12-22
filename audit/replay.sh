#!/bin/sh
# Provide a clean extracted copy of the pinned repository as the only argument.
set -eu
cd "$1/code"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
sha256sum -c SHA256SUMS
sh verify.sh full
for f in verify-*.sh research/check.sh; do sh "$f"; done
python3 step/audit_threshold.py
python3 orbit/check.py
python3 edge/check.py
