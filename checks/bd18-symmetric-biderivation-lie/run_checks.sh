#!/usr/bin/env bash
# One reproduction command for BD-18 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd18-symmetric-biderivation-lie/reproduce.sh

echo "BD18 SYMMETRIC BIDERIVATION LIE CHECKS DONE"
