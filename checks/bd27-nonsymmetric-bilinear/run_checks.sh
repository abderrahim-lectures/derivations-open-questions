#!/usr/bin/env bash
# One reproduction command for BD-27 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

PYTHONPATH=./research/bd27-nonsymmetric-bilinear bash research/bd27-nonsymmetric-bilinear/reproduce.sh

echo "BD27 NONSYMMETRIC BILINEAR CHECKS DONE"
