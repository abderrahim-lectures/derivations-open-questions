#!/usr/bin/env bash
# Re-run every exact BD-65 check and rewrite the exact output file.
# Exact arithmetic only (F_2 bitmask linear algebra, F_p Gaussian elimination,
# exact integer/polynomial arithmetic for the prime-PI certificates).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
OUT="results/bd65-strong-degree-exact-output.txt"
: > "$OUT"
run() {
  local label="$1"; shift
  echo "==================== $label ====================" >> "$OUT"
  "$@" >> "$OUT" 2>&1
  echo "[exit 0] $label" >> "$OUT"
  echo "" >> "$OUT"
}
run "Main BD-65 finite checks (verify_bd65.py)" python3 research/bd65-strong-degree/verify_bd65.py
run "Member m10 subset checks (verify_subsets.py)" python3 research/bd65-strong-degree/members/m10/verify_subsets.py
run "Member m11 prime-PI certificates (verify_prime_pi.py)" python3 research/bd65-strong-degree/members/m11/verify_prime_pi.py
run "Member m12 retract/Leavitt checks (verify_bd65.py)" python3 research/bd65-strong-degree/members/m12/verify_bd65.py
run "Member m1 primitive/subset checks (verify_bd65_subsets.py)" python3 research/bd65-strong-degree/members/m1/verify_bd65_subsets.py
run "Member m6 relative-degree checks (relative_checker.py)" python3 research/bd65-strong-degree/members/m6/relative_checker.py
run "Member m5 arithmetic/localization checks (verify_arithmetic.py)" python3 research/bd65-strong-degree/members/m5/verify_arithmetic.py
echo "BD65 REPRODUCTION OK"
