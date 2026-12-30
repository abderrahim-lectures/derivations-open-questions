#!/usr/bin/env bash
# Full reproduction of every BD-96 finite output.
# Run from this directory: bash run_full.sh
# This includes the core suite, the long scans and the height-two suite
# (about 35-60 minutes).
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

echo "== T4a and T4b over F_3, D9a-D9c over F_3, height-two checks and low-rank wall =="
rm -rf .scratch
bash run_height_two.sh

echo "ALL BD96 CHECKS PASSED"
