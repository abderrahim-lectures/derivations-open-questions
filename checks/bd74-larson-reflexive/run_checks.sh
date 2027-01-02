#!/usr/bin/env bash
# One reproduction command for BD-74 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd74-larson-reflexive/reproduce.sh

echo "BD74 LARSON REFLEXIVE CHECKS DONE"
