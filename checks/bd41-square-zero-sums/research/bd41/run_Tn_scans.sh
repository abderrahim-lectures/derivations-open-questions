#!/usr/bin/env bash
# Compile and run exact FWT checks: for T_n(F_p), p=2,3, does S+S = radical J?
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
mkdir -p "$root/.scratch"
g++ -O3 -std=c++17 "$here/check_triangular_fwt.cpp" -o "$root/.scratch/check_tri_f2"
g++ -O3 -std=c++17 "$here/check_triangular_f3.cpp" -o "$root/.scratch/check_tri_f3"
{
  echo "Exact F2 checks (Walsh-Hadamard XOR convolution, exact int64):"
  for n in 2 3 4 5 6 7; do
    echo "$ $root/.scratch/check_tri_f2 $n 2"
    "$root/.scratch/check_tri_f2" "$n" 2
  done
  echo
  echo "Exact F3 checks (ternary DFT modulo P=1000000009, exact):"
  for n in 2 3 4 5 6; do
    echo "$ $root/.scratch/check_tri_f3 $n"
    "$root/.scratch/check_tri_f3" "$n"
  done
}
