#!/usr/bin/env bash
# Run from any directory. Supply paths to manuscript sources relative to this file.
set -euo pipefail
cd "$(dirname "$0")"
if (( $# == 0 )); then
  set -- diagonals/*.tex exponents/*.tex jacobson-matthews/jm-*.tex magic/*.tex rectangles/*.tex rectangles/earlier/*.tex
fi
out="$PWD/build"
for src in "$@"; do
  echo "Building $src"
  dest="$out/$(dirname "$src")"
  mkdir -p "$dest"
  (
    cd "$(dirname "$src")"
    for pass in 1 2; do
      pdflatex -halt-on-error -file-line-error -interaction=nonstopmode -output-directory="$dest" "$(basename "$src")" > "$dest/$(basename "$src" .tex).build" || {
        tail -n 25 "$dest/$(basename "$src" .tex).build" >&2
        exit 1
      }
    done
  )
done
