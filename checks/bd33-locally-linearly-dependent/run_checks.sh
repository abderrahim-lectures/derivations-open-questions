#!/usr/bin/env bash
# One reproduction command for BD-33 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd33-locally-linearly-dependent/reproduce.sh

echo "BD33 LOCALLY LINEARLY DEPENDENT CHECKS DONE"
