#!/usr/bin/env bash
# One reproduction command for BD-30 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash reproduce.sh

echo "BD30 FI UNKNOWN PRODUCTS CHECKS DONE"
