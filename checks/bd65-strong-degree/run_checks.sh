#!/usr/bin/env bash
# One reproduction command for BD-65 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd65-strong-degree/reproduce.sh

echo "BD65 STRONG DEGREE CHECKS DONE"
