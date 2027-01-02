#!/usr/bin/env bash
# One reproduction command for BD-14 (part 4) (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

SKIP_EXTENSION=1 timeout 540 bash research/bd14/part4/reproduce.sh
timeout 560 python3 -I research/bd14/part4/extension10_16/verify_residual_extensions.py
timeout 120 python3 -I research/bd14/part4/extension10_16/verify_wall.py

echo "BD14 PART4 M3 DEGREE5 CHECKS DONE"
