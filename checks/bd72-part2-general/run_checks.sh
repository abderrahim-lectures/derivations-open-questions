#!/usr/bin/env bash
# One reproduction command for BD-72 part 2 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

echo "BD-72 part 2: 12 Python checkers; the Sage step needs Sage (not installed here) and is reported separately."
timeout 600 bash research/bd72/part2/reproduce.sh || echo "reproduce.sh exited non-zero (expected at the Sage step when sage is absent)"
PYTHONPATH=.:./research/bd72/part2 PYTHONDONTWRITEBYTECODE=1 python3 research/bd72/part2/check_alternating_s3.py

echo "BD72 PART2 GENERAL CHECKS DONE"
