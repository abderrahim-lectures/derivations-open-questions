#!/usr/bin/env bash
# One reproduction command for BD-96 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd96/part3/reproduce.sh

echo "BD96 PART3 HEIGHT TWO CHECKS DONE"
