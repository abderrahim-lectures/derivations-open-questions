#!/usr/bin/env bash
# Reproduce every exact check for results/bd24-superalgebras-fi.md.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
OUT="$ROOT/results/bd24-superalgebras-fi-exact-output.txt"
{
  echo "=== BD-24 exact verification output ==="
  echo "=== 1. two-sided supercentral functional identities ==="
  (cd "$ROOT/research/bd24-superalgebras-fi/two_sided_fi" && python3 verify.py)
  echo
  echo "=== 2. centers, supercenters, and the Clifford field ==="
  (cd "$ROOT/research/bd24-superalgebras-fi/centers_clifford" && python3 verify.py)
  echo
  echo "=== 3. linear k-supercommuting maps on M_{1,1} ==="
  (cd "$ROOT/research/bd24-superalgebras-fi/matrix_m11_supercommuting" && python3 verify.py)
} > "$OUT"
echo "ALL BD-24 CHECKS PASSED"
echo "Output written to $OUT"
