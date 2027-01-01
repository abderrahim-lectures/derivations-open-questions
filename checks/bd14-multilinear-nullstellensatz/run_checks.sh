#!/usr/bin/env bash
# One reproduction command for the BD-14 checks.
# Run from this directory: bash run_checks.sh
# Needs Python 3 with sympy and numpy, g++ (C++17), and sha256sum.
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

rm -rf .scratch
mkdir -p .scratch/root/research .scratch/root/results
cp -r research/bd14 .scratch/root/research/bd14
( cd .scratch/root && bash research/bd14/reproduce.sh > reproduce.log 2>&1 )
tail -n 1 .scratch/root/reproduce.log | grep -q 'ALL BD-14 REPRODUCTION CHECKS PASSED'

cmp .scratch/root/results/bd14-exact-output.txt outputs/bd14-exact-output.txt
echo 'regenerated output matches outputs/bd14-exact-output.txt'

rm -rf .scratch
sha256sum -c SHA256SUMS --quiet
echo 'ALL BD14 CHECKS PASSED'
