#!/usr/bin/env bash
# One reproduction command for BD-41 part 5 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd41/part5/reproduce.sh

echo "BD41 PART5 BOUNDS CHECKS DONE"
