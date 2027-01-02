#!/usr/bin/env bash
# One-command reproduction of every BD-16 check in this directory.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
OUT="results/bd16-three-free-lie-exact-output.txt"
{
  echo "=== BD-16 (3-free Lie algebras) exact reproduction ==="
  echo "Project root: $ROOT"
  echo "All arithmetic is exact (integers, rationals, finite fields); no floating point, no randomness."
  echo
  echo "--- 1. Exact integer counterexample certificates ---"
  python3 research/bd16-three-free-lie/verify_certificates.py
  echo
  echo "--- 2. Exact nilpotent Lie algebra certificates in U(L) (PBW, Fractions) ---"
  python3 research/bd16-three-free-lie/verify_heisenberg.py
  python3 research/bd16-three-free-lie/verify_free_nilpotent_class3.py
  echo
  echo "--- 3. Exact orthogonal-generation formulas ---"
  python3 research/bd16-three-free-lie/verify_orthogonal_generation.py
  echo
  echo "--- 4. Exact multilinear FI checks over F_101 (full m<=4 for sl_3) ---"
  ( cd research/bd16-three-free-lie && FULL_ML=1 python3 ml_checks.py )
  echo
  echo "--- 5. Exact arbitrary-map census in M_2(F_p), T_2(F_p), p=2,3 ---"
  ( cd research/bd16-three-free-lie && python3 census_m2_t2.py )
  echo
  echo "ALL BD-16 REPRODUCTION CHECKS PASSED"
} | tee "$OUT"
