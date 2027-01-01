#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE"

echo "=== 0. Part-1 strong pair templates (copied exact checker) ==="
python3 verify_m3_d5_templates.py

echo
echo "=== 1. Exact all-five-support scan (C++17, O3) ==="
g++ -O3 -std=c++17 scan5.cpp -o scan5
./scan5 templates_m3_d5.tsv | tee scan5.out

echo
echo "=== 2. Kernel support bound and 1440 exceptional supports ==="
python3 verify_part2.py

echo
echo "=== 3. Independent C++ kernel-support search (k=7 none, k=8 found) ==="
g++ -O3 -std=c++17 minsupport.cpp -o minsupport
./minsupport 7
./minsupport 8

echo
echo "=== ALL BD-14 PART2 M5 CHECKS PASSED ==="
