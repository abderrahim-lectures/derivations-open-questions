#!/usr/bin/env bash
# One reproduction command for BD-25 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd25-two-results-common/reproduce.sh

echo "BD25 TWO RESULTS COMMON CHECKS DONE"
