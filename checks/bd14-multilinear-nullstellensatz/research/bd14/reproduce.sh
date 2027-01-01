#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
OUT="results/bd14-exact-output.txt"
{
  echo "=== BD-14 exact all-field and finite certificates ==="
  echo "--- 1. M2 degree 1-3, M2 degree-4 counterexample, PI_{2,4}, M3 degree-4, M3 degree-5 support ---"
  python3 research/bd14/verify_all_fields.py
  echo "--- 2. M3 degree-3 all-field symbolic proof checker ---"
  python3 research/bd14/verify_m3_deg3.py
  echo "--- 3. M3(F_2) degree-3 exhaustive finite certificate ---"
  python3 research/bd14/f2_exhaustive_m3_deg3.py
  echo "--- 4. M3 degree-5 strong pair templates (38 templates, 42 symmetric deltas) ---"
  python3 research/bd14/verify_m3_d5_templates.py
  echo "--- 5. M3 degree-5 support sizes 3 and 4: graph-connected or injective contraction ---"
  mkdir -p .scratch
  g++ -O2 -std=c++17 research/bd14/check_m3_d5_small_supports.cpp -o .scratch/bd14-small-supports
  .scratch/bd14-small-supports research/bd14/templates_m3_d5.tsv
  echo "--- 6. M3 degree-8 central polynomial (every field) and degree-9 counterexample for |F|>3 ---"
  python3 research/bd14/verify_m3_central.py
  echo "=== ALL BD-14 REPRODUCTION CHECKS PASSED ==="
} | tee "$OUT"
