#!/usr/bin/env bash
# One reproduction command for BD-43 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd43-three-homogeneous-extension/reproduce.sh

echo "BD43 THREE HOMOGENEOUS EXTENSION CHECKS DONE"
