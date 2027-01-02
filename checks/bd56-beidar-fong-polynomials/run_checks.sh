#!/usr/bin/env bash
# One reproduction command for BD-56 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd56-beidar-fong-polynomials/reproduce.sh

echo "BD56 BEIDAR FONG POLYNOMIALS CHECKS DONE"
