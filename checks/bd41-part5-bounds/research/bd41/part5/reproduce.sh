#!/usr/bin/env bash
# One-command exact reproduction for BD-41 part 5.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../../.." && pwd)"
cd "$root"
ev="$here/evals"
mkdir -p "$ev" .scratch/bd41-part5 results
out="results/bd41-part5-exact-output.txt"
tmp=".scratch/bd41-part5"

{
  echo "=== BD-41 part 5 exact reproduction ==="
  echo "[1/5] T_n four-summand theorem and regular normal form"
  python3 "$here/verify_tn_four.py" --output "$ev/tn_four_certificates.json"
  python3 "$here/symbolic_regular.py"

  echo "[2/5] branching quiver counterexample and exact counts"
  python3 "$here/check_quiver_theorem.py"
  g++ -O3 -std=c++17 "$here/quiver_check.cpp" -o "$tmp/quiver_check"
  "$tmp/quiver_check" 2
  "$tmp/quiver_check" 3

  echo "[3/5] exact T_5(F_5) sumset scan"
  g++ -O3 -std=c++17 "$here/check_t5_f5.cpp" -o "$tmp/t5_check"
  "$tmp/t5_check" 5 5

  echo "[4/5] rooted-tree posets on 8 vertices over F_2"
  (cd "$ev" && python3 "$here/generate_rooted_trees.py" \
      --output rooted_trees8.txt \
      --metadata rooted_trees8_meta.json \
      --max-radical-dim 24)
  g++ -O3 -std=c++17 "$here/check_posets_f2.cpp" -o "$tmp/check_posets_f2"
  "$tmp/check_posets_f2" "$ev/rooted_trees8.txt" "$ev/rooted_trees8_f2_results.txt"

  echo "[5/5] offline literature and metadata checks"
  pdftotext -layout "$here/literature/deseguins-pazzis-2107.04273.pdf" "$tmp/dsp.txt"
  cmp "$here/literature/deseguins-pazzis-2107.04273.txt" "$tmp/dsp.txt"
  pdftotext -layout "$here/literature/slowik-2019.pdf" "$tmp/slowik.txt"
  cmp "$here/literature/slowik-2019.txt" "$tmp/slowik.txt"
  python3 "$here/literature/verify_literature.py"
} | tee "$out"

python3 "$here/verify_output.py" "$out" "$ev/tn_four_certificates.json" \
    "$ev/rooted_trees8_meta.json" "$ev/rooted_trees8_f2_results.txt"
echo "ALL BD41 PART5 CHECKS PASSED" | tee -a "$out"
