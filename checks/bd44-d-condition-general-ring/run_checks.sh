#!/usr/bin/env bash
# One reproduction command for BD-44 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd44-d-condition-general-ring/reproduce.sh

echo "BD44 D CONDITION GENERAL RING CHECKS DONE"
