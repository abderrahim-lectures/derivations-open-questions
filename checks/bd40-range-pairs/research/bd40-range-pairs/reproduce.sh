#!/usr/bin/env bash
# Re-run every exact check for register item BD-40.
# Output is deterministic and rewrites results/bd40-range-pairs-exact-output.txt.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
OUT="results/bd40-range-pairs-exact-output.txt"
{
  echo "========================================================================"
  echo "BD-40 spectral-radius domination: exact finite-dimensional output"
  echo "========================================================================"
  echo
  echo "--- research/bd40-range-pairs/check_bd40.py ---"
  python3 research/bd40-range-pairs/check_bd40.py
  echo
  echo "--- research/bd40-range-pairs/independent_check.py ---"
  python3 research/bd40-range-pairs/independent_check.py
} | tee "$OUT"
