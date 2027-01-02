#!/usr/bin/env bash
# One-command exact reproduction of all BD-63 computations of member m2.
# Exact arithmetic only (integers / rationals / finite fields F_2, F_3).
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONHASHSEED=0
mkdir -p data out
cc -O2 -o scripts/m3_f2_full scripts/m3_f2_full.c

./scripts/m3_f2_full data/m3_f2_full_spaces.txt > out/m3_f2_full.txt
python3 -u scripts/verify_f2.py            > out/verify_f2.txt
python3 -u scripts/classify_f2.py         > out/m3_f2_orbits.txt
python3 -u scripts/m3_chart_enum.py 3     > out/m3_f3_enum.txt 2> out/m3_f3_enum.err
python3 -u scripts/analyze_chart.py 3     > out/m3_f3_maximal_chart.txt
python3 -u scripts/m3_f3_orbits.py        > out/m3_f3_orbits.txt
python3 -u scripts/n4_classes.py          > out/n4_classes.txt

{
  echo "=== M3(F_2): full exhaustive enumeration (C program) ==="
  cat out/m3_f2_full.txt
  echo
  echo "=== M3(F_2): independent verification of the list ==="
  cat out/verify_f2.txt
  echo
  echo "=== M3(F_2): GL_3(F_2)^2 orbit classification ==="
  cat out/m3_f2_orbits.txt
  echo
  echo "=== M3(F_3): chart enumeration of singular subspaces containing A0 ==="
  cat out/m3_f3_enum.txt
  cat out/m3_f3_enum.err
  echo
  echo "=== M3(F_3): maximal subspaces containing A0 ==="
  cat out/m3_f3_maximal_chart.txt
  echo
  echo "=== M3(F_3): stabilizer orbits and exact total counts ==="
  cat out/m3_f3_orbits.txt
  echo
  echo "=== M4 over algebraically closed (characteristic 0 certificates): 10 classes ==="
  cat out/n4_classes.txt
} > exact-output.txt
echo "Reproduction finished; see exact-output.txt"
