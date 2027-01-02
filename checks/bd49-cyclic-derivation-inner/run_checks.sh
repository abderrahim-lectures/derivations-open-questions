#!/usr/bin/env bash
# One reproduction command for BD-49 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd49-cyclic-derivation-inner/reproduce.sh

echo "BD49 CYCLIC DERIVATION INNER CHECKS DONE"
