#!/usr/bin/env bash
# One reproduction command for BD-28 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

python3 -I ./verify.py

echo "BD28 OTHER CLASSES THEOREM 37 CHECKS DONE"
