#!/usr/bin/env bash
# One reproduction command for BD-85 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd85-central-polynomial-degree/reproduce.sh

echo "BD85 CENTRAL POLYNOMIAL DEGREE CHECKS DONE"
