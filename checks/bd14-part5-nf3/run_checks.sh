#!/usr/bin/env bash
# One reproduction command for BD-14 part 5 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd14/part5/reproduce.sh

echo "BD14 PART5 NF3 CHECKS DONE"
