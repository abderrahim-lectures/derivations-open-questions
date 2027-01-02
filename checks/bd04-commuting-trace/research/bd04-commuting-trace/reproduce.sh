#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
WORK="$ROOT/.scratch/bd04-commuting-trace-run"
rm -rf "$WORK"
mkdir -p "$WORK/homogeneous" "$WORK/finite"

echo "=== 1. Exact homogeneous evaluation rank registry ==="
(
  cd "$WORK/homogeneous"
  python3 "$HERE/check_homogeneous_field_rank.py" > output.txt
  diff -u "$HERE/homogeneous-field-registry.txt" finite-field-registry.txt
  cat output.txt
)
echo "homogeneous_registry: PASS"

echo
echo "=== 2. Direct M_2(F_11), n=10 (p=n+1) coefficient check ==="
python3 "$HERE/check_m2_coefficients.py" --p 11 --n 10

echo
echo "=== 3. Exact finite-field trace spaces ==="
python3 "$HERE/bd04_finite_registry.py" --m 2 --p 5 --r 1 --n 3 --output-dir "$WORK/finite/m2_p5_r1_n3"
python3 "$HERE/bd04_finite_registry.py" --m 3 --p 5 --r 1 --n 3 --output-dir "$WORK/finite/m3_p5_r1_n3"
python3 "$HERE/bd04_finite_registry.py" --m 2 --p 11 --r 1 --n 10 --output-dir "$WORK/finite/m2_p11_r1_n10"
python3 "$HERE/bd04_finite_registry.py" --m 2 --p 5 --r 2 --n 3 --output-dir "$WORK/finite/m2_p5_r2_n3"
python3 "$HERE/bd04_finite_registry.py" --m 2 --p 5 --r 2 --n 4 --output-dir "$WORK/finite/m2_p5_r2_n4"

echo
echo "ALL BD04 EXACT CHECKS PASSED"
