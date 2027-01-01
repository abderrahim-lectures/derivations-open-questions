#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
mkdir -p .scratch/bd36 results
gcc -O3 -o .scratch/bd36/decide research/bd36/decide_fp.c
python3 research/bd36/build_tables.py > results/bd36-exact-output.txt
python3 research/bd36/verify_witnesses.py > results/bd36-witness-output.txt
python3 research/bd36/verify_char2_R5.py > results/bd36-char2-R5-output.txt
grep -q "All 42 incidence algebra cases are zpd and zJpd" results/bd36-exact-output.txt
grep -q "A2(F_3).*zpd=Y.*zJpd=N.*DIFF" results/bd36-exact-output.txt
grep -q "B4(F_3).*zpd=N.*zJpd=Y.*DIFF" results/bd36-exact-output.txt
grep -q "C4(F_3).*zpd=Y.*zJpd=N.*DIFF" results/bd36-exact-output.txt
grep -q "F4 .*zpd=N.*zJpd=Y.*DIFF" results/bd36-exact-output.txt
grep -q "F_2: 28 labeled associative tables" results/bd36-exact-output.txt
grep -q "F_3: 121 labeled associative tables" results/bd36-exact-output.txt
grep -q "F_2: 76 labeled associative unital tables" results/bd36-exact-output.txt
grep -q "F_3: 801 labeled associative unital tables" results/bd36-exact-output.txt
grep -q "VERDICT: M_2(R_5) is zpd" results/bd36-char2-R5-output.txt
echo "ALL BD36 CHECKS PASSED"
