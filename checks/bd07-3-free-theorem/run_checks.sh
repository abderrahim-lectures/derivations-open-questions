#!/usr/bin/env bash
# One reproduction command for BD-07 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash root/research/bd07-3-free-theorem/reproduce.sh

echo "BD07 3 FREE THEOREM CHECKS DONE"
