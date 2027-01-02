#!/usr/bin/env bash
# One reproduction command for BD-54 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd54-zpd-local-automorphisms/reproduce.sh

echo "BD54 ZPD LOCAL AUTOMORPHISMS CHECKS DONE"
