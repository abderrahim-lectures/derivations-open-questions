#!/usr/bin/env bash
# One reproduction command for every BD-34 check in this directory.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
cd "$ROOT"
mkdir -p .scratch/bd34/member_logs
mkdir -p results

echo "=== BD-34 exact reproduction ==="
echo "--- coordinator: symbolic dimension-4 checks ---"
python3 research/bd34-which-lie-algebras-zpd/symbolic_checks.py

echo "--- coordinator: dimension-4 exact fields and parameter sweeps ---"
python3 research/bd34-which-lie-algebras-zpd/dim4_analysis.py

echo "--- coordinator: complete F_2 census of 4-dimensional Lie algebras ---"
g++ -O2 -std=c++17 -o .scratch/bd34/f2_census research/bd34-which-lie-algebras-zpd/f2_census.cpp
.scratch/bd34/f2_census .scratch/bd34/f2_orbits.txt
python3 research/bd34-which-lie-algebras-zpd/f2_census_analysis.py \
  .scratch/bd34/f2_orbits.txt results/bd34-f2-dim4-census.json

echo "--- coordinator: standard examples in zpd_core.py ---"
python3 research/bd34-which-lie-algebras-zpd/zpd_core.py

echo "--- archived member checks (full logs in .scratch/bd34/member_logs/) ---"
run_log() {
  local name="$1"; shift
  local log=".scratch/bd34/member_logs/${name}.log"
  ( "$@" ) > "$log" 2>&1
  local status=$?
  local last
  last="$(tail -n 1 "$log")"
  echo "[$name] exit=$status last: $last"
  return $status
}

run_log m4 bash -c 'cd research/bd34-which-lie-algebras-zpd/members/m4 && bash reproduce.sh'
run_log m9 bash -c 'cd research/bd34-which-lie-algebras-zpd/members/m9 && python3 verify_generalized_witt.py'
run_log m10_work bash -c 'cd research/bd34-which-lie-algebras-zpd/members/m10 && python3 work/zad_classification.py'
run_log m10_recompute bash -c 'cd research/bd34-which-lie-algebras-zpd/members/m10 && python3 checks/recompute.py'
run_log m10_f4 bash -c 'cd research/bd34-which-lie-algebras-zpd/members/m10 && python3 checks/f4_certificate.py'
run_log m2 bash -c 'cd research/bd34-which-lie-algebras-zpd/members/m2 && python3 verify_m2.py'
run_log m7 bash -c 'cd research/bd34-which-lie-algebras-zpd/members/m7 && python3 verify.py'
run_log m6 bash -c 'cd research/bd34-which-lie-algebras-zpd/members/m6 && python3 check_bd34_structural.py'
run_log m1_families bash -c 'cd research/bd34-which-lie-algebras-zpd/members/m1 && python3 verify_families.py'
run_log m1_dim2 bash -c 'cd research/bd34-which-lie-algebras-zpd/members/m1 && python3 dim2_census.py'
run_log m3_symbolic bash -c 'cd research/bd34-which-lie-algebras-zpd/members/m3 && python3 symbolic_verify_dim4.py'
run_log m3_finite bash -c 'cd research/bd34-which-lie-algebras-zpd/members/m3 && python3 finite_verify.py'
run_log m12 bash -c 'cd research/bd34-which-lie-algebras-zpd/members/m12 && bash reproduce.sh'

echo "=== ALL BD-34 CHECKS PASSED ==="
