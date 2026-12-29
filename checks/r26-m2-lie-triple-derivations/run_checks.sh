#!/usr/bin/env bash
# One reproduction command for the R-26 nonstandard Lie triple derivation.
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS

rm -rf .scratch
mkdir -p .scratch

echo "== Independent pure-Python check =="
python3 -I independent_check.py > .scratch/independent.txt
diff -u outputs/independent-check.txt .scratch/independent.txt

echo "== Exterior algebra F_3 checker =="
python3 -I research/r26/verify_ext3.py > .scratch/exterior.txt
diff -u outputs/r26-exterior-f3-output.txt .scratch/exterior.txt

echo "== Hypothesis checks =="
python3 -I research/r26/b_hypotheses.py > .scratch/hyp.txt
diff -u outputs/r26-b-exterior-hypotheses.txt .scratch/hyp.txt

echo "== Integer formula check =="
python3 -I research/r26/integer_formula_check.py > .scratch/int.txt
diff -u outputs/r26-integer-formula-check.txt .scratch/int.txt

echo "== Alternative witness Phi =="
python3 -I research/r26/phi_check.py > .scratch/phi.txt
diff -u outputs/r26-phi-check.txt .scratch/phi.txt

echo "== C++ cross-check =="
g++ -O3 -std=c++17 research/r26/r26.cpp -o .scratch/r26
{
  .scratch/r26 ext3
  .scratch/r26 ext5
  .scratch/r26 ext7
  .scratch/r26 free3
} > .scratch/cpp.txt
diff -u outputs/r26-cpp-crosscheck.txt .scratch/cpp.txt

rm -rf .scratch
sha256sum -c SHA256SUMS --quiet
echo "ALL R26 CHECKS PASSED"
