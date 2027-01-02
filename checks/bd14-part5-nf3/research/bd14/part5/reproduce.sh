#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
cd "$ROOT"
OUT="results/bd14-part5-exact-output.txt"
mkdir -p .scratch
{
  echo "=== BD-14 part 5 exact reproduction ==="
  echo "--- 1. degree-8 counterexample for every char F != 3 ---"
  python3 research/bd14/part5/verify_degree8.py
  echo "--- 2. characteristic-3 degree-8 counterexample: arithmetic checks ---"
  python3 research/bd14/part5/verify_char3_proof.py
  echo "--- 3. characteristic-3 trace identity: exhaustive 9^8 matrix-unit check mod 3 ---"
  g++ -O2 -std=c++17 research/bd14/part5/verify_trace_identity.cpp -o .scratch/bd14-part5-trace-identity
  .scratch/bd14-part5-trace-identity
  echo "--- 4. degree-7 central/identity dimension certificate ---"
  python3 research/bd14/part5/verify_id47.py
  echo "--- 5. degree-7/8 matrix-unit evaluation-support census (all fields) ---"
  python3 research/bd14/part5/verify_support_census.py
  echo "=== ALL BD-14 PART-5 REPRODUCTION CHECKS PASSED ==="
} | tee "$OUT"
