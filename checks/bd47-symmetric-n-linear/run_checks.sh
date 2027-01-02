#!/usr/bin/env bash
# One reproduction command for BD-47 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd47-symmetric-n-linear/reproduce.sh

echo "BD47 SYMMETRIC N LINEAR CHECKS DONE"
