#!/usr/bin/env bash
# One reproduction command for BD-84 exact computations.
# Usage: bash research/bd84/reproduce.sh   (from the repository root)
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
B="$ROOT/.scratch/bd84_build"
mkdir -p "$B" results .scratch
echo "== compiling exact checkers =="
g++ -O2 -std=c++17 -o "$B/scan_m2_f3_deg3" research/bd84/scan_m2_f3_deg3.cpp
g++ -O2 -std=c++17 -o "$B/scan_deg3_f2_pairs" research/bd84/scan_deg3_f2_pairs.cpp
g++ -O2 -std=c++17 -o "$B/scan_deg3_generic" research/bd84/scan_deg3_generic.cpp
g++ -O2 -std=c++17 -o "$B/scan_m2_f2_deg4" research/bd84/scan_m2_f2_deg4.cpp
echo "== python exact scans =="
python3 research/bd84/check_deg2.py > results/bd84-degree2-scans-output.txt
python3 research/bd84/scan_m2_f2.py > results/bd84-m2-f2-deg3-output.txt
for q in 2 3 4 5 7; do
  python3 research/bd84/gen_orbit_reps.py "$q" > ".scratch/bd84_reps_q${q}.txt"
done
echo "== C++ exact scans =="
"$B/scan_m2_f3_deg3" > results/bd84-m2-f3-deg3-output.txt 2>/dev/null
"$B/scan_deg3_f2_pairs" 2 > results/bd84-m2-f2-deg3-pairs.txt 2>/dev/null
"$B/scan_deg3_f2_pairs" 3 > results/bd84-m3-f2-deg3-output.txt 2>/dev/null
for q in 2 3 4 5; do
  if [ "$q" = "2" ]; then out="results/bd84-m2-f2-deg3-orbit-output.txt"
  elif [ "$q" = "3" ]; then out="results/bd84-m2-f3-deg3-orbit-output.txt"
  else out="results/bd84-m2-f${q}-deg3-output.txt"; fi
  "$B/scan_deg3_generic" "$q" ".scratch/bd84_reps_q${q}.txt" > "$out" 2>/dev/null
done
"$B/scan_m2_f2_deg4" > results/bd84-m2-f2-deg4-output.txt 2>/dev/null
echo "== M_3(F_3) degree 3 certificate verification (m5 certificate, independent checkers) =="
python3 research/bd84/m5_verify_m3f3.py results/bd84-m5-m3f3-certificate.json > results/bd84-m5-m3f3-verification.txt
python3 research/bd84/flatten_m5_certificate.py results/bd84-m5-m3f3-certificate.json .scratch/bd84_m5_cert_flat.txt >/dev/null
g++ -O2 -std=c++17 -o "$B/verify_m5_m3f3_certificate" research/bd84/verify_m5_m3f3_certificate.cpp
"$B/verify_m5_m3f3_certificate" .scratch/bd84_m5_cert_flat.txt > results/bd84-m5-m3f3-cpp-verification.txt
echo "== verifying all outputs =="
python3 research/bd84/verify_outputs.py
echo "BD84 REPRODUCTION PASSED"
