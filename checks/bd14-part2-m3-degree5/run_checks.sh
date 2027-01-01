#!/usr/bin/env bash
# One reproduction command for the BD-14 part 2 checks.
# Run from this directory: bash run_checks.sh
# Needs Python 3, g++ (C++17) and sha256sum.
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

rm -rf .scratch
mkdir -p .scratch/root/research/bd14 .scratch/root/results
cp -r research/bd14/part2 .scratch/root/research/bd14/part2
( cd .scratch/root && bash research/bd14/part2/reproduce.sh > reproduce.log 2>&1 )
tail -n 1 .scratch/root/reproduce.log | grep -q 'ALL BD-14 PART-2 SIZE<=5 CHECKS PASSED'

cmp .scratch/root/results/bd14-part2-exact-output.txt outputs/bd14-part2-exact-output.txt
echo 'regenerated output matches outputs/bd14-part2-exact-output.txt'

rm -rf .scratch
sha256sum -c SHA256SUMS --quiet
echo 'ALL BD14 PART2 CHECKS PASSED'
