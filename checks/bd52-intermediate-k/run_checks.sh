#!/usr/bin/env bash
# One reproduction command for BD-52 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd52-intermediate-k/reproduce.sh

echo "BD52 INTERMEDIATE K CHECKS DONE"
