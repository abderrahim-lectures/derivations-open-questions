#!/usr/bin/env bash
# One reproduction command for the BD-84 computational verification suite.
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS

log="$(mktemp)"
trap 'rm -f "$log"' EXIT
bash research/bd84/reproduce.sh 2>&1 | tee "$log"
grep -qx 'BD84 REPRODUCTION PASSED' "$log"

rm -rf .scratch
echo "ALL BD84 CHECKS PASSED"
