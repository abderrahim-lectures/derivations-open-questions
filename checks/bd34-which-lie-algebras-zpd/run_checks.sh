#!/usr/bin/env bash
# One reproduction command for BD-34 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd34-which-lie-algebras-zpd/reproduce.sh

echo "BD34 WHICH LIE ALGEBRAS ZPD CHECKS DONE"
