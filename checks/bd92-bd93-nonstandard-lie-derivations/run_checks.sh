#!/usr/bin/env bash
# One reproduction command for the BD-92 and BD-93 certificates.
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS

rm -rf .scratch
mkdir -p .scratch

echo "== Independent pure-Python check =="
python3 -I independent_check.py > .scratch/independent.txt
diff -u outputs/independent-check.txt .scratch/independent.txt

echo "== A_10 exact checker =="
python3 -I research/bd92/verify_a10.py > .scratch/main.txt
diff -u outputs/bd92-main-output.txt .scratch/main.txt

echo "== Census of representative algebras =="
python3 -I research/bd92/census_examples.py > .scratch/census.txt
diff -u outputs/bd92-census-output.txt .scratch/census.txt

echo "== Incidence algebra census =="
python3 research/bd92/census_incidence.py 3 4 > .scratch/incidence.txt
diff -u outputs/bd92-incidence-census.txt .scratch/incidence.txt

rm -rf .scratch
sha256sum -c SHA256SUMS --quiet
echo "ALL BD92/BD93 CHECKS PASSED"
