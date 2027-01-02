#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../../.."   # project root
mkdir -p results
OUT=results/bd96-part3-exact-output.txt

{
  echo "=== BD-96 part 3 exact reproduction ==="
  echo "--- 1. Arbitrary-field proof checks (formulas, rank strata, tables, dualities) ---"
  python3 research/bd96/part3/check_proofs.py
  echo "--- 2. D9a/D9b/D9c exact F_2 census ---"
  python3 research/bd96/d9_f3_scan.py --p 2 --output results/bd96-part3-D9-F2.json
  echo "--- 3. D9a/D9b/D9c exact F_3 census ---"
  python3 research/bd96/d9_f3_scan.py --p 3 --output results/bd96-part3-D9-F3.json
  echo "--- 4. P1--P5 exact F_2 census and constructive normalization ---"
  python3 research/bd96/part3/census_p_family.py --p 2 --cases P1,P2,P3,P4,P5 --output results/bd96-part3-p-family-F2.json
  echo "--- 5. P1--P5 exact F_3 census and constructive normalization ---"
  python3 research/bd96/part3/census_p_family.py --p 3 --cases P1,P2,P3,P4,P5 --output results/bd96-part3-p-family-F3.json
  echo "=== ALL BD-96 PART-3 REPRODUCTION CHECKS PASSED ==="
} 2>&1 | tee "$OUT"
