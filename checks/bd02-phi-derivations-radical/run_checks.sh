#!/usr/bin/env bash
# One reproduction command for BD-02 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd02-phi-derivations-radical/reproduce.sh

echo "BD02 PHI DERIVATIONS RADICAL CHECKS DONE"
