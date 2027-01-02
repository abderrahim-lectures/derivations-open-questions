#!/usr/bin/env bash
# Reproduce every BD-27 check:
#   1. main certificates, censuses, tables and structure-theorem checks (verify_bd27.py);
#   2. exhaustive dimension <=5 censuses over F_2 and F_3 (dim5/run_all.py).
# Run from the project root:
#   bash research/bd27-nonsymmetric-bilinear/reproduce.sh
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
OUT="$ROOT/.scratch/bd27-run"
mkdir -p "$OUT" "$OUT/dim5"
g++ -O2 -std=c++17 -o "$OUT/analyze" "$HERE/analyze.cpp"
export BD27_ANALYZE="$OUT/analyze"
python3 "$HERE/verify_bd27.py" > "$OUT/main-output.txt"
python3 "$HERE/cyclic/verify_cyclic.py" > "$OUT/cyclic-output.txt"
python3 "$HERE/cyclic/verify_descent.py" > "$OUT/descent-output.txt"
# Dimension <=5 censuses in a scratch working directory.
( cd "$OUT/dim5"
  g++ -O3 -o enum_export "$HERE/dim5/enum_export.cpp"
  ./enum_export 2 > tables4_F2.txt
  g++ -O3 -o enum_dim3 "$HERE/dim5/enum_dim3.cpp"
  ./enum_dim3 2 > tables3_F2.txt
  ./enum_dim3 3 > tables3_F3.txt
  python3 "$HERE/dim5/run_all.py" > run_all_stdout.txt
)
{
  cat "$OUT/main-output.txt"
  echo ""
  echo "=== BD-27 dimension <=5 exhaustive census (member m6, integrated) ==="
  cat "$OUT/dim5/exact_output.txt"
  echo ""
  echo "=== BD-27 cyclic radical-square-zero family C_n (member m4, integrated) ==="
  cat "$OUT/cyclic-output.txt"
  echo ""
  echo "=== BD-27 descent from F_3[S_3] (member m4, integrated) ==="
  cat "$OUT/descent-output.txt"
} | tee "$ROOT/results/bd27-nonsymmetric-bilinear-exact-output.txt"
grep -q "ALL BD-27 CHECKS PASSED" "$OUT/main-output.txt"
grep -q "ALL M6 CHECKS PASSED" "$OUT/dim5/exact_output.txt"
grep -q "ALL CYCLIC FAMILY CHECKS PASSED" "$OUT/cyclic-output.txt"
grep -q "ALL DESCENT CHECKS PASSED" "$OUT/descent-output.txt"
echo "=== BD-27 REPRODUCTION PASSED ==="
