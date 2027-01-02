#!/usr/bin/env bash
# One reproduction command for BD-01 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd01-banach-derivations-primitive/reproduce.sh

echo "BD01 BANACH DERIVATIONS PRIMITIVE CHECKS DONE"
