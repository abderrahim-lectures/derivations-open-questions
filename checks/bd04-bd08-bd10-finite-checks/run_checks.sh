#!/usr/bin/env bash
# One reproduction command for the finite checks of BD-04, BD-08 and BD-10.
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS

rm -rf .scratch
mkdir -p .scratch

echo "== BD-10: Lie derivations of M_n(F_p) and subrings of M_2(F_p) =="
python3 -I research/p2/run_bd10.py > .scratch/bd10.txt
diff -u outputs/bd10.txt .scratch/bd10.txt

echo "== BD-71: M_2(F_2) counterexample to Herstein's Problem 3 =="
python3 -I research/bd71/check_bd71.py > .scratch/bd71.txt
diff -u outputs/bd71.txt .scratch/bd71.txt

echo "== BD-04: commuting traces on M_k(F_p) =="
python3 -I research/p2/run_bd04.py > .scratch/bd04.txt
diff -u outputs/bd04.txt .scratch/bd04.txt

echo "== BD-08: M_3(F_2) exhaustive search =="
g++ -O3 -std=c++17 research/p2/search_m3f2.cpp -o .scratch/search_m3f2
.scratch/search_m3f2 > .scratch/search_m3f2.txt
grep -q "noncommuting nonzero pairs with image all nilpotent: 1344" .scratch/search_m3f2.txt

echo "== BD-08: base example, small full matrices, T_2(F) =="
python3 -I research/p2/run_bd08.py > .scratch/bd08.txt
diff -u outputs/bd08.txt .scratch/bd08.txt

echo "== Lean native finite checks =="
lean -c .scratch/p2_finite_checks.c research/p2/Lean/p2_finite_checks.lean > .scratch/lean-eval.txt
diff -u outputs/lean-eval.txt .scratch/lean-eval.txt
leanc -O2 .scratch/p2_finite_checks.c -o .scratch/p2_finite_checks

rm -rf .scratch
sha256sum -c SHA256SUMS --quiet
echo "ALL BD04-BD08-BD10 FINITE CHECKS PASSED"
