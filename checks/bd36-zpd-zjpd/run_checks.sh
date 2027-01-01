#!/usr/bin/env bash
# One reproduction command for the BD-36 exact verification suite.
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS

rm -rf .scratch results research/bd36/__pycache__
mkdir -p .scratch/bd36

echo "== Exact zpd/zJpd tables =="
gcc -O3 -o .scratch/bd36/decide research/bd36/decide_fp.c
python3 -B -I research/bd36/build_tables.py > .scratch/bd36-exact-output.txt
diff -u outputs/bd36-exact-output.txt .scratch/bd36-exact-output.txt
diff -u outputs/bd36-exact-table.json results/bd36-exact-table.json

echo "== Explicit witnesses =="
python3 -B -I research/bd36/verify_witnesses.py > .scratch/bd36-witness-output.txt
diff -u outputs/bd36-witness-output.txt .scratch/bd36-witness-output.txt

echo "== Characteristic-2 M_2(R_5) =="
python3 -B -I research/bd36/verify_char2_R5.py > .scratch/bd36-char2-R5-output.txt
diff -u outputs/bd36-char2-R5-output.txt .scratch/bd36-char2-R5-output.txt

rm -rf .scratch results research/bd36/__pycache__
sha256sum -c SHA256SUMS --quiet
echo "ALL BD36 CHECKS PASSED"
