#!/usr/bin/env bash
# Exact finite-field checks for the parabolic zpd theorem.
# All arithmetic is exact modulo a prime; the grid enumeration is deterministic.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p work
g++ -O2 -std=c++17 -o work/parabolic_zpd parabolic_zpd.cpp
run() { echo "== $*"; ./work/parabolic_zpd "$@"; }

# sl_n standard trace-zero parabolics
run sl 2 1
run sl 2 2
run sl 2 1 1
run sl 2 3
run sl 2 2 1
run sl 2 1 1 1
run sl 2 2 1 1
run sl 2 1 2 1
run sl 2 2 2
run sl 2 3 1
run sl 2 1 1 1 1
run sl 2 1 1 1 1 1

run sl 3 2
run sl 3 1 1
run sl 3 3
run sl 3 2 1
run sl 3 1 2
run sl 3 1 1 1
run sl 3 2 1 1
run sl 3 2 2
run sl 3 3 1
run sl 3 1 1 1 1

run sl 5 2 1
run sl 5 1 1 1
run sl 5 3

# gl_n standard parabolics (no trace-zero constraint)
run gl 2 1
run gl 2 2
run gl 2 1 1
run gl 2 3
run gl 2 2 1
run gl 2 1 1 1
run gl 2 2 1 1
run gl 2 2 2
run gl 2 3 1
run gl 2 1 1 1 1

run gl 3 2
run gl 3 1 1
run gl 3 3
run gl 3 2 1
run gl 3 1 1 1
run gl 3 2 1 1
run gl 3 2 2

run gl 5 2 1
run gl 5 1 1 1
