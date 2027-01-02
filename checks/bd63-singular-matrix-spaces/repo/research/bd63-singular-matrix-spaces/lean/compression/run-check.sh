#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
echo "== Lean 4.37 compression and n=2 formalization (m3) =="
lean --version
rm -f BD63.olean BD63N2.olean
for f in BD63.lean BD63N2.lean BD63N2Full.lean; do
  if grep -nE '\b(sorry|admit)\b|^axiom ' "$f"; then
    echo "forbidden proof escape found in $f" >&2
    exit 1
  fi
done
lean -R . -o BD63.olean BD63.lean
LEAN_PATH=".:$LEAN_PATH" lean -R . -o BD63N2.olean BD63N2.lean
LEAN_PATH=".:$LEAN_PATH" lean -R . BD63N2Full.lean
