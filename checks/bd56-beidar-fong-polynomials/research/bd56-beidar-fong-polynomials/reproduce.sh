#!/usr/bin/env bash
# Exact reproduction script for BD-56 (Beidar--Fong arbitrary polynomials).
# All arithmetic is exact integer or finite-field arithmetic; no network access.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
cd "$ROOT"
mkdir -p "$ROOT/.scratch/bd56"

echo "=============================================================="
echo "BD-56 EXACT REPRODUCTION: coordinator checkers"
echo "=============================================================="

echo "--- 1. Symbolic polarization / derivative / first-slot checks ---"
python3 "$HERE/verify_polarization.py"

echo "--- 2. Exhaustive additive maps on T_2(F_2), T_2(F_3), M_2(F_2) ---"
python3 "$HERE/verify_finite_rings.py"

echo "--- 3. Benkovic--Eremita Example 3.4 finite-field exact table ---"
python3 "$HERE/verify_finite_fields.py"

echo "--- 4. M_4(F_2) visibility counterexample and standard-form census ---"
python3 "$HERE/verify_counterexamples.py"

echo "=============================================================="
echo "Swarm member checkers"
echo "=============================================================="

echo "--- m1: f-Jordan maps and f-biderivations ---"
( cd "$HERE/members/m1" && python3 check_f_biderivations.py && python3 check_jordan_maps.py )

echo "--- m11: M_2(F_2) sharpness census and s_4 obstruction ---"
( cd "$HERE/members/m11" && python3 checker.py )

echo "--- m12: one-variable polarization and characteristic-2 examples ---"
( cd "$HERE/members/m12" && python3 checker.py && python3 checks/recompute.py )

echo "--- m5: multidegree polarization and exact counterexamples ---"
( cd "$HERE/members/m5" && python3 check.py )

echo "--- m3: coefficient-gcd transfer and M_4(F_2) counterexample ---"
( cd "$HERE/members/m3" && python3 checker_counterexample.py )

echo "--- m4: exact left one-sided freeness calibration ---"
( cd "$HERE/members/m4" && python3 certify_bd56_left_freeness.py && python3 gf2_l3_m2.py )
g++ -O3 -std=c++17 "$HERE/members/m4/gf_analyze.cpp" -o "$ROOT/.scratch/bd56/gf_analyze"
"$ROOT/.scratch/bd56/gf_analyze" 3 20000 1

echo "--- m7: recovery theorem and M_4(F_4) / F_4 counterexamples ---"
( cd "$HERE/members/m7" && python3 f4_m4_counterexample.py && python3 recompute.py )

echo "=============================================================="
echo "ALL BD-56 EXACT REPRODUCTION CHECKS PASSED"
echo "=============================================================="
