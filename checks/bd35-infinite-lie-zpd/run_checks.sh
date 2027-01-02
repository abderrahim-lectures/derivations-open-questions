#!/usr/bin/env bash
# One reproduction command for BD-35 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd35-infinite-lie-zpd/reproduce.sh

echo "BD35 INFINITE LIE ZPD CHECKS DONE"
