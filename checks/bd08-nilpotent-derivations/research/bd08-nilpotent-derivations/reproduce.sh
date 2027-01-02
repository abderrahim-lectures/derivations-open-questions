#!/usr/bin/env bash
# One-command reproduction of every BD-08 checker in this directory.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
mkdir -p .scratch/bd08-build
{
  echo "=== BD-08 reproduction (exact arithmetic only) ==="
  echo "--- source, identities, base example, T2 counterexample, M2 censuses ---"
  python3 research/bd08-nilpotent-derivations/verify_basics.py
  echo "--- rank-one implementing operator theorem (m10) symbolic checks ---"
  python3 research/bd08-nilpotent-derivations/verify_rank_one.py
  echo "--- diagonalizable outer operator theorem (m8) symbolic checks ---"
  python3 research/bd08-nilpotent-derivations/verify_diagonal.py
  echo "--- M_5(C) repaired symbolic proof checks ---"
  python3 research/bd08-nilpotent-derivations/verify_m5c_repaired.py
  echo "--- compiling exhaustive finite-field checkers ---"
  g++ -O2 -std=c++17 research/bd08-nilpotent-derivations/search_m3_fp.cpp -o .scratch/bd08-build/search_m3_fp
  g++ -O2 -std=c++17 research/bd08-nilpotent-derivations/search_m4_f2.cpp -o .scratch/bd08-build/search_m4_f2
  echo "--- exhaustive M_3(F_3) ---"
  .scratch/bd08-build/search_m3_fp 3
  echo "--- exhaustive M_3(F_5) ---"
  .scratch/bd08-build/search_m3_fp 5
  echo "--- exhaustive M_4(F_2) ---"
  .scratch/bd08-build/search_m4_f2
  echo "=== ALL BD-08 REPRODUCTION CHECKS PASSED ==="
} 2>&1 | tee results/bd08-nilpotent-derivations-exact-output.txt
