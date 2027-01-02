#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
TMP="$ROOT/.scratch/bd18-reproduce"
mkdir -p "$TMP"
g++ -O2 -std=c++17 "$ROOT/research/bd18-symmetric-biderivation-lie/check_bd18.cpp" -o "$TMP/check_bd18"
"$TMP/check_bd18"
python3 "$ROOT/research/bd18-symmetric-biderivation-lie/verify_theory.py"
