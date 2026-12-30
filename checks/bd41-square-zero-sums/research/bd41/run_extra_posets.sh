#!/usr/bin/env bash
# Second-pass supplementary exact checks: all 318 six-point posets over F2 and F3,
# and all 207 seven-point posets containing a 5-chain over F2.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
work="$root/.scratch/bd41-extra-posets"
rm -rf "$work"; mkdir -p "$work"
cp "$here/extra_posets/posets6.txt" "$here/extra_posets/posets7_height5.txt" "$work/"
cp "$here/extra_posets/check_posets6_f2.py" "$work/"
g++ -O3 -std=c++17 "$here/extra_posets/check_posets6_f3.cpp" -o "$work/check_posets6_f3"
g++ -O3 -std=c++17 "$here/extra_posets/check_posets7_f2.cpp" -o "$work/check_posets7_f2"
( cd "$work" && python3 check_posets6_f2.py > check6_f2.out 2>&1 && ./check_posets6_f3 > check6_f3.out 2> check6_f3.err && ./check_posets7_f2 > check7_f2.out 2> check7_f2.err )
cp "$work/posets6_f2_results.json" "$root/results/bd41-posets6-f2-results.json"
cp "$work/posets6_f3_results.txt" "$root/results/bd41-posets6-f3-results.txt"
cp "$work/posets7_height5_f2_results.txt" "$root/results/bd41-posets7-height5-f2-results.txt"
echo "EXTRA POSET CHECKS DONE"
