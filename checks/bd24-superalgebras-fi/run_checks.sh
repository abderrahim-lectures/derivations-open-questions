#!/usr/bin/env bash
# One reproduction command for BD-24 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd24-superalgebras-fi/reproduce.sh

echo "BD24 SUPERALGEBRAS FI CHECKS DONE"
