#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
python3 "$HERE/verify_bd54.py"
python3 "$HERE/verify_symbolic.py"
python3 "$HERE/verify_m2_dual_z3.py"
(cd "$HERE" && python3 verify_incidence.py)
python3 "$HERE/verify_group_algebra_f3s3.py"
python3 "$HERE/verify_zero_algebra.py"
echo "=== ALL BD-54 REPRODUCTION CHECKS PASSED ==="
