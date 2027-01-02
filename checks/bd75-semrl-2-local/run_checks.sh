#!/usr/bin/env bash
# One reproduction command for BD-75 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd75-semrl-2-local/reproduce.sh

echo "BD75 SEMRL 2 LOCAL CHECKS DONE"
