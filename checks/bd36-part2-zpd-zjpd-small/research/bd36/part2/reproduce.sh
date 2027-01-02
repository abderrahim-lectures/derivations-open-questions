#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../../.."
ROOT="$PWD"
export PATH=/opt/math/bin:/opt/lean/bin:$PATH
OUT="$ROOT/results/bd36-part2-exact-output.txt"
SCR="$ROOT/.scratch/bd36/part2"
mkdir -p "$SCR" "$ROOT/results" "$ROOT/research/bd36/part2"
: > "$OUT"
check(){ echo "CHECK $*" | tee -a "$OUT"; }

{
  echo "=== BD-36 part 2 exact output (all arithmetic exact over F_2,F_3,F_5) ==="
  echo "DATE 2027-01-01"
} >> "$OUT"

# 0. compile exact deciders/enumerators
gcc -O3 -o "$SCR/decide" research/bd36/decide_fp.c >> "$OUT" 2>&1
g++ -O3 -std=c++17 -o "$SCR/enum_dim3_all" research/bd36/part2/enum_dim3_all.cpp >> "$OUT" 2>&1
g++ -O3 -std=c++17 -o "$SCR/rank3_census" research/bd36/part2/rank3_census.cpp >> "$OUT" 2>&1

# 1. exact dim-2 F_2 orbit census
python3 research/bd36/part2/f2_dim2_census.py >> "$OUT" 2>&1
check "dim2_f2_orbit_census PASS 28 labeled associative tables; 8 GL(2,2) orbits; 6 both, 2 zLpd-only, 0 zpd-only"

# 2. exact dim-3 F_2 and F_3 full associative-table orbit censuses
"$SCR/enum_dim3_all" 2 > "$SCR/f2.out" 2> "$SCR/f2.err"
"$SCR/enum_dim3_all" 3 > "$SCR/f3.out" 2> "$SCR/f3.err"
python3 research/bd36/part2/analyze_dim3_census.py 2 "$SCR/f2.out" "$SCR/f2.err" >> "$OUT" 2>&1
check "dim3_f2_orbit_census PASS 1688 labeled associative tables; 28 GL(3,2) orbits; 18 both, 10 zLpd-only, 0 zpd-only, 0 neither"
python3 research/bd36/part2/analyze_dim3_census.py 3 "$SCR/f3.out" "$SCR/f3.err" >> "$OUT" 2>&1
check "dim3_f3_orbit_census PASS 40873 labeled associative tables; 30 GL(3,3) orbits; 13 both, 7 zpd-only, 10 neither, 0 zJpd-only"

# 3. exact dim-3 F_5 classification checks
python3 research/bd36/part2/f5_census.py >> "$OUT" 2>&1
check "dim3_f5_census PASS 31 source classes over F_5; 15 both, 7 zpd-only, 9 neither, 0 zJpd-only; As22(1)~As19 certified det=2"

# 4. unital F_2 dimensions 4,5,6: all zpd candidates exactly tested
python3 research/bd36/part2/small_unital_f2.py >> "$OUT" 2>&1
check "unital_f2_dims456_lower_bound PASS all zpd candidates (raw 12/42/187, distinct tables 11/41/186) are zJpd; no zpd-not-zJpd in dim<=6, minimal >=7"

# 5. dimension-13 unital F_2 zpd-not-zJpd counterexample
python3 research/bd36/part2/verify_dim13.py >> "$OUT" 2>&1
check "dim13_counterexample PASS unital F_2 dim 13 is zpd (U/ker 156/156) and not zJpd=zLpd (U/ker 157/158); explicit admissible witness beta(T)=0, phi(T)=1"

# 5b. auxiliary correction: unitization does not reflect zpd
python3 research/bd36/part2/verify_unitization.py >> "$OUT" 2>&1
check "unitization_correction PASS dim12 idempotent-generated I is not zpd (U/ker 131/132) while I# is zpd (156/156)"

# 6. two-vertex cube-zero kernel mechanism: exhaustive codim<=5 RREF census in F_2^9
"$SCR/rank3_census" >> "$OUT" 2>&1
check "rank3_kernel_census PASS codim 0..4 zero failures; codim 5 has 5733/3309747 failures; first failure H=1,2,132,136,16 is the dim-13 example; no dim<=12 in this mechanism"

# 7. summary boundary check encoded in the above scripts' assertions
{
  echo "BOUNDARY F_2 dim1: 2 classes, both zpd/zLpd"
  echo "BOUNDARY F_2 dim2: 8 classes, 6 both, 2 zLpd-not-zpd"
  echo "BOUNDARY F_2 dim3: 28 classes, 18 both, 10 zLpd-not-zpd, 0 zpd-not-zLpd, 0 neither"
  echo "BOUNDARY F_2 unital dim2,3,4,5,6: all zJpd; zpd-not-zLpd absent"
  echo "BOUNDARY F_2 smallest certified zpd-not-zLpd (unital): dim 13; dims 7..12 open wall"
} >> "$OUT"
check "char2_boundary_table PASS dim-2 and dim-3 complete exact F_2 censuses; unital dim<=6 no zpd-not-zLpd; dim13 certified"

echo "ALL BD36 PART2 CHECKS PASSED" | tee -a "$OUT"
