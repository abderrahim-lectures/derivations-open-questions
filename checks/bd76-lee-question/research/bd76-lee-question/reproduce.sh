#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
OUT="results/bd76-lee-question-exact-output.txt"
{
  echo "BD-76 exact reproduction (exact arithmetic only; no floating point, no randomized checks)"
  echo "=== check_bd76.py (coordinator checker) ==="
  python3 -u research/bd76-lee-question/check_bd76.py
  echo "=== independent_audit/independent_bd76.py special ==="
  python3 -u research/bd76-lee-question/independent_audit/independent_bd76.py special
  echo "=== independent_audit/independent_bd76.py basic ==="
  python3 -u research/bd76-lee-question/independent_audit/independent_bd76.py basic
  echo "=== independent_audit/additional_checks.py ==="
  (cd research/bd76-lee-question/independent_audit && python3 -u additional_checks.py)
  echo "ALL BD-76 REPRODUCTION CHECKS PASSED"
} | tee "$OUT"
