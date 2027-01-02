#!/usr/bin/env bash
# One reproduction command for BD-17 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd17-local-derivations-l1g/reproduce.sh

echo "BD17 LOCAL DERIVATIONS L1G CHECKS DONE"
