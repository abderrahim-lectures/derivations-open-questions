#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../../.."
export PYTHONPATH="$PWD:$PWD/research/bd72/part2${PYTHONPATH:+:$PYTHONPATH}"
export PYTHONDONTWRITEBYTECODE=1
OUT="results/bd72-part2-exact-output.txt"
: > "$OUT"
run() {
  echo "" | tee -a "$OUT"
  echo "==============================================================================" | tee -a "$OUT"
  echo "== $*" | tee -a "$OUT"
  echo "==============================================================================" | tee -a "$OUT"
  "$@" 2>&1 | tee -a "$OUT"
}
run python3 research/bd72/part2/check_char2_projection.py
run python3 research/bd72/part2/check_char2_projection_independent.py
run python3 research/bd72/part2/check_char2_larger_scan.py
run python3 research/bd72/part2/check_t2_symbolic.py
run python3 research/bd72/part2/check_t2_finite_prime.py
run python3 research/bd72/part2/check_t2_char2_fields.py
run python3 research/bd72/part2/check_t2_prime_counts.py
run python3 research/bd72/part2/check_block_upper_symbolic.py
run python3 research/bd72/part2/check_block_upper_direct.py
run python3 research/bd72/part2/check_kernel_classification.py
run python3 research/bd72/part2/check_tn_classification.py
run sage research/bd72/part2/check_q_minors.sage
run python3 research/bd72/part2/check_alternating_s3.py
echo "" | tee -a "$OUT"
echo "=== ALL BD-72 PART-2 EXACT CHECKS PASSED ===" | tee -a "$OUT"
