#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
cd "$ROOT"
mkdir -p .scratch
OUT="results/bd14-part2-exact-output.txt"
{
  echo "=== BD-14 part 2: degree-5 supports of size at most five (all fields) ==="
  CXX=g++
  $CXX -O3 -std=c++17 research/bd14/part2/component_contraction_census.cpp -o .scratch/bd14-part2-census
  .scratch/bd14-part2-census research/bd14/part2/templates_m3_d5.tsv .scratch/bd14-part2-certificates.tsv
  python3 research/bd14/part2/verify_certificates.py .scratch/bd14-part2-certificates.tsv
  echo "=== ALL BD-14 PART-2 SIZE<=5 CHECKS PASSED ==="
} | tee "$OUT"
rm -f .scratch/bd14-part2-certificates.tsv .scratch/bd14-part2-census
