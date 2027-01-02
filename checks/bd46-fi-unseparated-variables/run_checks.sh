#!/usr/bin/env bash
# One reproduction command for BD-46 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd46-fi-unseparated-variables/reproduce.sh

echo "BD46 FI UNSEPARATED VARIABLES CHECKS DONE"
