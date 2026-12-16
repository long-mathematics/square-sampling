#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for name in batch direct tail borders side_check profiles; do
    g++ -O3 -std=c++20 -march=native -Wall -Wextra -fopenmp "$name.cpp" -o "$tmp/$name"
done
for seed in six six-ripatti; do
    echo "$seed"
    "$tmp/profiles" < "../cross-class/examples/$seed"
done > "$tmp/profiles.txt"
diff -u profiles.txt "$tmp/profiles.txt"
python3 -B splits.py "$tmp/profiles" > "$tmp/splits.txt"
diff -u splits.txt "$tmp/splits.txt"
OMP_NUM_THREADS=6 "$tmp/batch" > "$tmp/batch.txt"
diff -u batch.txt "$tmp/batch.txt"
"$tmp/direct" > "$tmp/direct.txt"
diff -u direct.txt "$tmp/direct.txt"
while read -r id pairs; do
    OMP_NUM_THREADS=1 "$tmp/batch" "$((id+1))" "$id" | grep -F "edges $pairs "
done < direct.txt
OMP_NUM_THREADS=8 "$tmp/tail" 0 169 > "$tmp/tail.txt"
diff -u tail.txt "$tmp/tail.txt"
OMP_NUM_THREADS=5 "$tmp/borders" 22 > "$tmp/borders.txt"
diff -u borders.txt "$tmp/borders.txt"
OMP_NUM_THREADS=4 "$tmp/side_check" 22 | sort -n > "$tmp/side.txt"
diff -u borders.txt "$tmp/side.txt"
python3 -B audit.py "$@" > "$tmp/audit.txt"
diff -u audit.txt "$tmp/audit.txt"
cat "$tmp/audit.txt"
