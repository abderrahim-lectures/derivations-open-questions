#!/usr/bin/env bash
# One reproduction command for BD-41 part 4 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd41/part4/reproduce.sh

echo "BD41 PART4 ALGEBRAICALLY CLOSED CHECKS DONE"
