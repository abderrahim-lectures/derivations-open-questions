#!/usr/bin/env bash
# One reproduction command for BD-63 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

python3 check_bd63.py

echo "BD63 SINGULAR MATRIX SPACES CHECKS DONE"
