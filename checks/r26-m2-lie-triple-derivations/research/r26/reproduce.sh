#!/usr/bin/env bash
# Regenerate every number in results/r26-m2-lie-triple-derivations.md.
set -euo pipefail
cd "$(dirname "$0")/../.."

python3 research/r26/verify_ext3.py > results/r26-exterior-f3-output.txt
python3 research/r26/b_hypotheses.py > results/r26-b-exterior-hypotheses.txt
python3 research/r26/integer_formula_check.py > results/r26-integer-formula-check.txt
python3 research/r26/phi_check.py > results/r26-phi-check.txt

g++ -O3 -std=c++17 -o research/r26/r26 research/r26/r26.cpp
{
  ./research/r26/r26 ext3
  ./research/r26/r26 ext5
  ./research/r26/r26 ext7
  ./research/r26/r26 free3
} > results/r26-cpp-crosscheck.txt

echo "R-26 reproduction complete:"
echo "  results/r26-exterior-f3-output.txt"
echo "  results/r26-b-exterior-hypotheses.txt"
echo "  results/r26-integer-formula-check.txt"
echo "  results/r26-phi-check.txt"
echo "  results/r26-cpp-crosscheck.txt"
