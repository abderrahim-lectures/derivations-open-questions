#!/usr/bin/env bash
# One reproduction command for the BD-14 part 3 checks.
# Run from this directory: bash run_checks.sh
# Needs Python 3 with SymPy, g++ (C++17, OpenMP) and sha256sum.
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet
trap 'rm -rf .scratch' EXIT

rm -rf .scratch
mkdir -p .scratch/root/research/bd14
python3 -B -I research/bd14/part3/verify_kernel_rank.py > .scratch/kernel-rank.log
diff -u outputs/bd14-kernel-rank-output.txt .scratch/kernel-rank.log
cp -r research/bd14/. .scratch/root/research/bd14/
if ! ( cd .scratch/root && bash research/bd14/part3/reproduce.sh > reproduce.log 2>&1 ); then
  tail -n 60 .scratch/root/reproduce.log
  exit 1
fi
LOG=.scratch/root/reproduce.log
tail -n 1 "$LOG" | grep -q '=== ALL BD-14 PART-3 CONSOLIDATED CHECKS PASSED ==='
grep -q 'MAXIMUM DISCONNECTED SUPPORT SIZE = 78' "$LOG"
grep -q 'total distinct supports covered: 2785950' "$LOG"

rm -rf .scratch
sha256sum -c SHA256SUMS --quiet
echo 'ALL BD14 PART3 CHECKS PASSED'
