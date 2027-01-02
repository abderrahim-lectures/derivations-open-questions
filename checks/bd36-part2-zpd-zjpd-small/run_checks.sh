#!/usr/bin/env bash
# One reproduction command for BD-36 part 2 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd36/part2/reproduce.sh

echo "BD36 PART2 ZPD ZJPD SMALL CHECKS DONE"
