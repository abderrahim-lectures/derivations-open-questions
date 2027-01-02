#!/usr/bin/env bash
# One reproduction command for the BD-14 part 8 checks.
# Run from this directory: bash run_checks.sh
# Needs Python 3 with sympy and python-sat, g++ (C++17) and sha256sum.
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet
trap 'rm -rf .scratch results' EXIT
mkdir -p .scratch results
bash research/bd14/part8/reproduce.sh
diff -u outputs/bd14-part8-exact-output.txt results/bd14-part8-exact-output.txt
grep -q '=== ALL BD-14 PART-8 EXACT CHECKS PASSED ===' results/bd14-part8-exact-output.txt
grep -q '=== ALL BD-14 PART-8 C=3,4 EXACT CHECKS PASSED (SIZES 45--55) ===' results/bd14-part8-exact-output.txt
rm -rf results .scratch
sha256sum -c SHA256SUMS --quiet
echo 'ALL BD14 PART8 CHECKS PASSED'
