#!/usr/bin/env bash
# One reproduction command for the BD-96 height-two four-point checks.
# Run from this directory: bash run_height_two.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

rm -rf .scratch
mkdir -p .scratch

norm_json() { python3 -B normalize.py json "$1" > "$2"; }

echo "== F_3 census of D9a, D9b, D9c =="
python3 -B research/bd96/d9_f3_scan.py --p 3 --prefix .scratch/bd96-f3 > .scratch/d9.log 2>&1
for name in D9a D9b D9c; do
  norm_json ".scratch/bd96-f3-${name}.json" ".scratch/bd96-f3-${name}.norm.json"
  diff -u "outputs/bd96-f3-${name}.json" ".scratch/bd96-f3-${name}.norm.json"
done

echo "== Symbolic T4a/T4b identities, rank cross-check, centred scans and height-two normalizer =="
python3 -B research/bd96/height_two_checks.py > .scratch/bd96-height-two-checks.txt
diff -u outputs/bd96-height-two-checks.txt .scratch/bd96-height-two-checks.txt

echo "== D9 low-rank wall configuration =="
python3 -B research/bd96/d9_lowrank_wall.py > .scratch/bd96-d9-lowrank-wall.txt
diff -u outputs/bd96-d9-lowrank-wall.txt .scratch/bd96-d9-lowrank-wall.txt

echo "== T4a and T4b over F_3: spectrum scans =="
python3 -B research/bd96/t4_f3_scan.py .scratch/bd96-f3 > .scratch/t4.log 2>&1
for name in T4a T4b; do
  norm_json ".scratch/bd96-f3-${name}.json" ".scratch/bd96-f3-${name}.norm.json"
  diff -u "outputs/bd96-f3-${name}.json" ".scratch/bd96-f3-${name}.norm.json"
done

rm -rf .scratch
sha256sum -c SHA256SUMS --quiet
echo "ALL BD96 HEIGHT-TWO CHECKS PASSED"
