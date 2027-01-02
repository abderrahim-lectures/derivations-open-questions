#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
echo "=== BD-63 families and higher-n exact checks ==="
echo "-- Draisma sl3 on Sym^6 (N=28) and Sym^3 (N=10): tangent certificates --"
g++ -O3 -std=c++17 verify_draisma.cpp -o verify_draisma
./verify_draisma 6 cert_draisma_k6.txt
./verify_draisma 3 cert_draisma_k3.txt
echo "-- F_2 small checks: Pare n=4 counterexample, Alt_3(F_2), Alt_5(F_2) --"
g++ -O3 -std=c++17 verify_small.cpp -o verify_small
./verify_small
echo "-- Alt_3(F_4) exhaustive check --"
python3 verify_gf4_alt3.py
echo "-- Cyclic Pare tangent support over F_1000003 for n=3..7 --"
python3 verify_parre.py
echo "-- Finite-field non-geometric maximal examples (m6 checker) --"
python3 bd63_ff_checker.py | sed '/^elapsed_seconds /d'
echo "ALL FAMILY CHECKS PASSED"
