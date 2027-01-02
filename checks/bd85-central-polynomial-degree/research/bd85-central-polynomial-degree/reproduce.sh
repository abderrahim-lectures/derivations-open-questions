#!/usr/bin/env bash
# One-command exact reproduction of all BD-85 checks delivered here.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
BASE="research/bd85-central-polynomial-degree"
BUILD=".scratch/bd85-build"
mkdir -p "$BUILD"

echo "=== BD-85 exact reproduction ==="
echo "--- 1. m_2 = 4 over every field (integer rank certificate + degree-4 polynomial) ---"
python3 "$BASE/m2_all_fields/verify_m2.py"

echo "--- 2. m_3 <= 8 over every field (1440-term degree-8 central polynomial) ---"
g++ -O2 -std=c++17 -Wall -Wextra -pedantic "$BASE/m3_degree8_upper/verify_m3_degree8.cpp" -o "$BUILD/verify_m3_degree8"
sha256sum "$BASE/m3_degree8_upper/w_terms.tsv" "$BASE/m3_degree8_upper/c_terms.tsv"
( cd "$BASE/m3_degree8_upper" && "$ROOT/$BUILD/verify_m3_degree8" )

echo "--- 3. m_3(F_2) = 7 (support-decomposition lower bound + 28-term degree-7 example) ---"
g++ -O3 -std=c++17 -Wall -Wextra -pedantic "$BASE/m3_f2_exact/verify_f2_m3.cpp" -o "$BUILD/verify_f2_m3"
( cd "$BASE/m3_f2_exact" && sha256sum -c SHA256SUMS && "$ROOT/$BUILD/verify_f2_m3" )

echo "--- 4. independent degree-7 example check over M_3(F_2) ---"
g++ -O2 -std=c++17 -Wall -Wextra -pedantic "$BASE/m3_f2_degree7/verify_m3_f2_degree7.cpp" -o "$BUILD/verify_m3_f2_degree7"
( cd "$BASE/m3_f2_degree7" && "$ROOT/$BUILD/verify_m3_f2_degree7" )

echo "--- 5. one-variable finite-field M_3 checks (F_2 threshold 10, F_3 through 8) ---"
python3 "$BASE/finite_fields_m3/verify_minimal_classes.py"

echo "--- 6. multilinear AL degree-4 uniqueness for M_2 and degree-7 rank audit ---"
( cd "$BASE/supplement" && python3 verify_al_d2.py && python3 audit_degree7.py )

echo "--- 7. external Schutzer (2026) tables: offline integrity and quoted summary ---"
python3 "$BASE/external_schutzer/summarize_schutzer.py"

echo "=== ALL BD-85 REPRODUCTION CHECKS PASSED ==="
