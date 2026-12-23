#!/bin/sh
# Runs the calculations of Appendix F and compares each output with the stored one.
set -eu
cd "$(dirname "$0")"
python3 -B check.py > replay.txt
diff -u checks.txt replay.txt
echo "symbolic checks passed"
python3 -B corner/check_corner.py > corner-replay.txt
diff -u corner/results.txt corner-replay.txt
echo "corner passed"
sh verifyforce/run.sh
python3 -B bound/check.py > bound-replay.txt
diff -u bound/results.txt bound-replay.txt
python3 -B bound/audit.py
echo "earlier checks passed"
python3 -B menu/check.py > menu-replay.txt
diff -u menu/results.txt menu-replay.txt
echo "menu certificate passed"
python3 -B menu/audit.py > independent-replay.txt
diff -u menu/independent.txt independent-replay.txt
echo "second implementation passed"
