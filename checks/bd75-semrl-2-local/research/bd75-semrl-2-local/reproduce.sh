#!/usr/bin/env bash
# Re-run every exact check of the BD-75 report and write the exact output.
set -euo pipefail
cd "$(dirname "$0")/../.."
OUT=results/bd75-semrl-2-local-exact-output.txt
python3 -u research/bd75-semrl-2-local/bd75_exact.py > "$OUT"
{
  echo
  echo "=================================================================="
  echo "Supplementary check: Tang W(2,2) audit (exact deterministic JSON)"
  echo "=================================================================="
  python3 research/bd75-semrl-2-local/check_w22.py
  echo
  echo "=================================================================="
  echo "Supplementary check: split extensions F_p[t]/(t^n) (exact)"
  echo "=================================================================="
  python3 research/bd75-semrl-2-local/check_split_extensions.py
  echo
  echo "ALL BD-75 REPRODUCTION CHECKS FINISHED"
} >> "$OUT"
tail -3 "$OUT"
