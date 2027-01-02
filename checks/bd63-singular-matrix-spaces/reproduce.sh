#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out="../../results/bd63-singular-matrix-spaces-exact-output.txt"
tmp="../../results/bd63-singular-matrix-spaces-exact-output.txt.tmp"
trap 'rm -f "$tmp"' EXIT
{
  echo "BD-63 singular matrix spaces: exact reproduction output"
  echo "Working directory: $(pwd)"
  echo
  echo "################ n<=4 exact certificates ################"
  python3 check_bd63.py
  echo
  echo "################ M_3(F_2) exhaustive census and orbits ################"
  g++ -O3 -std=c++17 enum_m3_f2.cpp -o enum_m3_f2
  ./enum_m3_f2
  python3 orbit_m3_f2.py
  echo
  echo "################ higher-n families and finite-field checks ################"
  bash families/run_families.sh
  echo
  echo "################ supporting exact checkers (m2, m4, m7, m9) ################"
  (cd support/m2 && bash reproduce.sh >/dev/null)
  cat support/m2/exact-output.txt
  echo
  echo "-- m4 infinite-field descent checker --"
  python3 descent_forms_m4/checker.py
  echo
  echo "-- m7 higher-n families / F2 and Draisma certificates --"
  (cd support/m7 && bash reproduce.sh)
  echo
  echo "-- m9 general tools and Dieudonne/tangent certificates --"
  python3 support/m9/check_general_tools.py
  echo
  echo "################ Lean 4.37 / Mathlib interface check ################"
  bash lean/run-checks.sh
  echo
  echo "################ Lean 4.37 compression-space formalization ################"
  bash lean/compression/run-check.sh
  echo
  echo "ALL BD63 CHECKS PASSED"
} >"$tmp" 2>&1
sed -E -i 's/time [0-9.]+s/time omitted/g; s/time [0-9]+\.[0-9]+/time omitted/g; s/elapsed_seconds [0-9.]+/elapsed_seconds omitted/g' "$tmp"
mv "$tmp" "$out"
trap - EXIT
cat "$out" | tail -5
echo "Exact output written to $out"
