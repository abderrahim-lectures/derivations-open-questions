#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
OUT="results/bd31-skew-symmetry-theorem-86-exact-output.txt"
{
  echo "BD-31 exact reproduction (all arithmetic exact; no floating point, no randomized checks)"
  echo "=== check_n2_identity.py ==="
  python3 research/bd31-skew-symmetry-theorem-86/check_n2_identity.py
  echo "=== check_n2_matrix.py ==="
  python3 research/bd31-skew-symmetry-theorem-86/check_n2_matrix.py
  echo "=== check_n3_m2.py ==="
  python3 research/bd31-skew-symmetry-theorem-86/check_n3_m2.py
  echo "=== check_n3_structured.py ==="
  python3 research/bd31-skew-symmetry-theorem-86/check_n3_structured.py
  echo "=== check_weyl_dim.py ==="
  python3 research/bd31-skew-symmetry-theorem-86/check_weyl_dim.py
  echo "ALL BD-31 CHECKS PASSED"
} | tee "$OUT"
