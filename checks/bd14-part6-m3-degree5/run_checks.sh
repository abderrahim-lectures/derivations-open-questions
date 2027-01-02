#!/usr/bin/env bash
# One reproduction command for the BD-14 part 6 checks.
# Run from this directory: bash run_checks.sh
# Needs Python 3 with SymPy, g++ (C++17) and sha256sum.
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet
trap 'rm -rf .scratch' EXIT
mkdir -p .scratch
bash research/bd14/part6/reproduce.sh > .scratch/bd14-part6-output.txt 2>&1
diff -u outputs/bd14-part6-exact-output.txt .scratch/bd14-part6-output.txt
tail -n 1 .scratch/bd14-part6-output.txt | grep -q '=== ALL BD-14 PART-6 EXACT CHECKS PASSED ==='
rm -rf .scratch
sha256sum -c SHA256SUMS --quiet
echo 'ALL BD14 PART6 CHECKS PASSED'
