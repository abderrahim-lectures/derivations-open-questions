#!/usr/bin/env bash
# One reproduction command for BD-50 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd50-span-square-zero-method/reproduce.sh

echo "BD50 SPAN SQUARE ZERO METHOD CHECKS DONE"
