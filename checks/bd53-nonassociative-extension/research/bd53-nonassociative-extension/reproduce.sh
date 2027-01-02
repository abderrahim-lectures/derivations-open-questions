#!/usr/bin/env bash
# Re-run every BD-53 exact check.
# Usage from project root:
#   bash research/bd53-nonassociative-extension/reproduce.sh
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
OUT="$ROOT/.scratch/bd53-run"
mkdir -p "$OUT" "$ROOT/results"
python3 "$HERE/verify_main.py" > "$OUT/main.txt"
python3 "$HERE/verify_m12_original.py" > "$OUT/m12.txt"
python3 "$HERE/verify_scalar_obstructions.py" > "$OUT/m11.txt"
python3 "$HERE/verify_ring_m1.py" > "$OUT/m1.txt"
python3 "$HERE/verify_socle_m5.py" > "$OUT/m5.txt"
python3 "$HERE/nonunital_m2/check_bd53_nonunital.py" > "$OUT/m2.txt"
python3 "$HERE/verify_m10.py" > "$OUT/m10.txt"
( cd "$HERE/params_m6"
  { python3 param_kernel.py
    echo
    python3 check_n4.py
    echo
    python3 verify_FI.py
    echo
    python3 commutator_check.py
    echo
    python3 nonvanishing_counterexample.py
  } > "$OUT/m6.txt" )
python3 "$HERE/verify_m7.py" > "$OUT/m7.txt"
{
  echo "=== BD-53 MAIN CHECKER (coordinator): 8-dim Q counterexample + finite positive tables ==="
  cat "$OUT/main.txt"
  echo
  echo "=== BD-53 INDEPENDENT ORIGINAL m12 CHECKER (SymPy) ==="
  cat "$OUT/m12.txt"
  echo
  echo "=== BD-53 F-SCALAR / DIRECT-PRODUCT OBSTRUCTIONS (m11, Q/F3/F5/F2) ==="
  cat "$OUT/m11.txt"
  echo
  echo "=== BD-53 RING M_n(R) CERTIFICATES (m1, Z, Z/4, Z[1/2]) ==="
  cat "$OUT/m1.txt"
  echo
  echo "=== BD-53 SOCLE / TRANSPOSE F5 CERTIFICATES (m5) ==="
  cat "$OUT/m5.txt"
  echo
  echo "=== BD-53 NON-UNITAL / UNITIZATION CERTIFICATES (m2) ==="
  cat "$OUT/m2.txt"
  echo
  echo "=== BD-53 PRIME FI / NONVANISHING FINITE CERTIFICATES (m10) ==="
  cat "$OUT/m10.txt"
  echo
  echo "=== BD-53 PARAMETER KERNELS / FI DIMENSIONS / CHAR-|n COUNTEREXAMPLE (m6) ==="
  cat "$OUT/m6.txt"
  echo
  echo "=== BD-53 INFINITE-DIMENSIONAL OPERATOR ALGEBRA FINITE SANITY CHECKS (m7) ==="
  cat "$OUT/m7.txt"
} | tee "$ROOT/results/bd53-nonassociative-extension-exact-output.txt"
grep -q "ALL BD-53 MAIN CHECKS PASSED" "$OUT/main.txt"
grep -q "ALL EXACT CHECKS PASSED" "$OUT/m12.txt"
grep -q "ALL EXACT CHECKS PASSED" "$OUT/m11.txt"
grep -q "ALL EXACT CHECKS PASSED" "$OUT/m1.txt"
grep -q "All exact finite-field checks passed." "$OUT/m5.txt"
grep -q "ALL EXACT CHECKS PASSED" "$OUT/m2.txt"
grep -q "ALL EXACT CHECKS PASSED" "$OUT/m10.txt"
grep -q "ALL CERTIFICATES PASSED" "$OUT/m6.txt"
grep -q "ALL D10 EXACT CHECKS PASSED" "$OUT/m7.txt"
echo "=== BD-53 REPRODUCTION PASSED ==="
