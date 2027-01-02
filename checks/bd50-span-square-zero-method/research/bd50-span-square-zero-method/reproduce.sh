#!/bin/bash
# Re-run every exact check for BD-50 and write the exact output file.
set -euo pipefail
cd "$(dirname "$0")/../.."
OUT="results/bd50-span-square-zero-method-exact-output.txt"
{
  echo "=== BD-50 primary exact checker (coordinator copy of m10's checker) ==="
  python3 research/bd50-span-square-zero-method/verify_bd50.py
  echo
  echo "=== BD-50 independent exact checker (coordinator copy of m11's checker) ==="
  python3 research/bd50-span-square-zero-method/verify_bd50_independent.py
  echo
  echo "=== BD-50 positive-boundary checker (coordinator copy of m12's checker) ==="
  python3 research/bd50-span-square-zero-method/verify_identities_m12.py
  echo
  echo "ALL BD-50 COORDINATOR CHECKS PASSED"
} > "$OUT"
cat "$OUT"
