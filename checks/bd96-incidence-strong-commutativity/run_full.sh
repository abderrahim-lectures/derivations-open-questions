#!/usr/bin/env bash
# Full reproduction of every BD-96 finite output.
# Run from this directory: bash run_full.sh
# This includes the core suite and the long scans (about 20-40 minutes).
set -euo pipefail
cd "$(dirname "$0")"

bash run_checks.sh

rm -rf .scratch
mkdir -p .scratch

norm_json() { python3 -B normalize.py json "$1" > "$2"; }

echo "== Structured F_3 census of V =="
python3 -B research/bd96/v_f3_scan.py > .scratch/bd96-v-f3-scan.txt
python3 -B normalize.py time .scratch/bd96-v-f3-scan.txt > .scratch/bd96-v-f3-scan.norm.txt
diff -u outputs/bd96-v-f3-scan.txt .scratch/bd96-v-f3-scan.norm.txt

echo "== Four-point connected posets over F_2, dimensions 7-10: spectrum scans =="
pids=()
for dim in 7 8 9 10; do
  python3 -B research/bd96/multi_spectrum.py 4 2 "$dim" \
    --output ".scratch/bd96-f2-dim${dim}.json" > ".scratch/dim${dim}.log" 2>&1 &
  pids+=("$!")
done
for p in "${pids[@]}"; do wait "$p"; done
for dim in 7 8 9 10; do
  norm_json ".scratch/bd96-f2-dim${dim}.json" ".scratch/bd96-f2-dim${dim}.norm.json"
  diff -u "outputs/bd96-f2-dim${dim}.json" ".scratch/bd96-f2-dim${dim}.norm.json"
done

echo "== T4a and T4b over F_3: spectrum scans =="
python3 -B research/bd96/t4_f3_scan.py .scratch/bd96-f3 > .scratch/t4.log 2>&1
for name in T4a T4b; do
  norm_json ".scratch/bd96-f3-${name}.json" ".scratch/bd96-f3-${name}.norm.json"
  diff -u "outputs/bd96-f3-${name}.json" ".scratch/bd96-f3-${name}.norm.json"
done

rm -rf .scratch
sha256sum -c SHA256SUMS --quiet
echo "ALL BD96 CHECKS PASSED"
