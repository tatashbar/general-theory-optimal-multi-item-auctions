#!/bin/sh
set -eu
cd "$(dirname "$0")"
# The programs read the main programs and certificates through reserve/previous.
[ -e previous ] || ln -s .. previous
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 previous/code/lower.py > "$tmp/lower.txt"
diff -u previous/certificates/lower.txt "$tmp/lower.txt"
python3 previous/code/check_upper.py > "$tmp/upper.txt"
head -2 previous/certificates/pressure.txt | diff -u - "$tmp/upper.txt"
echo "Feasible revenue and base field checked."
for job in check_threshold replay_threshold check_reserve check_large replay_reserve replay_large; do
  f=${job#check_}
  python3 "code/$job.py" > "$tmp/$f.txt"
  diff -u "certificates/$f.txt" "$tmp/$f.txt"
  echo "$job passed"
  tail -1 "$tmp/$f.txt"
done
if [ "${1:-}" = full ]; then sh previous/verify.sh full; fi
