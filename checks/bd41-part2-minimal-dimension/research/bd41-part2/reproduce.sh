#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."

echo "[1/5] exhaustive unital monomial scan dim<=9 over F2 and F3"
python3 -u research/bd41-part2/monomial_scan.py 9 > results/bd41-part2-monomial-scan.txt
cp research/bd41-part2/monomial_scan_result.json results/bd41-part2-monomial-scan.json
tail -3 results/bd41-part2-monomial-scan.txt
grep -q "TOTAL counterexamples: 0" results/bd41-part2-monomial-scan.txt

echo "[2/5] 6-dimensional skew-polynomial certificates over F2 and F3"
python3 -u research/bd41-part2/skew_certificate.py > results/bd41-part2-skew-output.txt
cp research/bd41-part2/skew_certificates.json results/bd41-part2-skew-certificates.json
cat results/bd41-part2-skew-output.txt
grep -q "q 2 dim 6 assoc True" results/bd41-part2-skew-output.txt
grep -q "q 3 dim 6 assoc True" results/bd41-part2-skew-output.txt

echo "[3/5] strict nonunital F2 dim-7 certificate"
python3 -u research/bd41-part2/verify_f2_strict7.py > results/bd41-part2-f2-strict7-output.txt
cat results/bd41-part2-f2-strict7-output.txt
grep -q "N=infinity" results/bd41-part2-f2-strict7-output.txt

echo "[4/5] exact filtered split-local dim-6 UNSAT over F2"
python3 -u research/bd41-part2/filtered_local_f2.py kissat404 > results/bd41-part2-filtered-local-f2.txt
cat results/bd41-part2-filtered-local-f2.txt
grep -q "result False" results/bd41-part2-filtered-local-f2.txt

echo "[5/5] exact filtered split-local dim-6 UNSAT over F3"
python3 -u research/bd41-part2/filtered_local_f3.py kissat404 > results/bd41-part2-filtered-local-f3.txt
cat results/bd41-part2-filtered-local-f3.txt
grep -q "result False" results/bd41-part2-filtered-local-f3.txt

if [ "${FULL_SAT:-0}" = "1" ]; then
  echo "[optional] SAT UNSAT for all unital F2 algebras of dim 5 (both phi(1) cases)"
  python3 -u research/bd41-part2/sat_unital_f2.py 5 0 kissat404 > results/bd41-part2-sat-unital-f2-m5-mode0.txt
  cat results/bd41-part2-sat-unital-f2-m5-mode0.txt
  grep -q "m=5 result=UNSAT" results/bd41-part2-sat-unital-f2-m5-mode0.txt
  python3 -u research/bd41-part2/sat_unital_f2.py 5 1 kissat404 > results/bd41-part2-sat-unital-f2-m5-mode1.txt
  cat results/bd41-part2-sat-unital-f2-m5-mode1.txt
  grep -q "m=5 result=UNSAT" results/bd41-part2-sat-unital-f2-m5-mode1.txt
fi

echo "ALL BD41 PART2 CHECKS PASSED"
