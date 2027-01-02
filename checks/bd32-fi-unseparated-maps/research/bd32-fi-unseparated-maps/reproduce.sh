#!/usr/bin/env bash
# Re-run every exact checker for BD-32 (exact integer arithmetic only).
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 research/bd32-fi-unseparated-maps/check_all_functions.py
python3 research/bd32-fi-unseparated-maps/check_affine_formal.py
python3 research/bd32-fi-unseparated-maps/check_counterexamples.py
echo "ALL BD-32 CHECKS PASSED"
