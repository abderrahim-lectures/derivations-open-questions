#!/usr/bin/env bash
# One-command exact reproduction for BD-47 (symmetric n-linear functionals).
# Uses exact integers / rationals / finite fields only; no floating point, no randomness.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
OUT="results/bd47-symmetric-n-linear-exact-output.txt"
python3 research/bd47-symmetric-n-linear/verify_bd47.py
echo
echo "===== Orthogonality / (9.7) exhaustive checks (F_5, F_3) ====="
python3 research/bd47-symmetric-n-linear/orthogonality_checks/certificate.py
echo
echo "===== Obstruction-module checks in characteristic 0 ====="
python3 research/bd47-symmetric-n-linear/obstruction_checks/obstruction.py
python3 research/bd47-symmetric-n-linear/obstruction_checks/certificates.py
echo
echo "===== Finite-characteristic diagonal checks ====="
python3 research/bd47-symmetric-n-linear/finite_char_checks/finite_char_diagonal.py
python3 research/bd47-symmetric-n-linear/finite_char_checks/finite_char_census.py
echo
echo "===== C(K) / Q^2 / C^2 exact certificates ====="
python3 research/bd47-symmetric-n-linear/cstar_checks/verify_all.py
echo
echo "===== Minimal F_5^2 counterexample certificate ====="
(cd research/bd47-symmetric-n-linear/census_checks && python3 certificate_97.py)
echo
echo "===== M_2(K) condition (9.6) classification and char 2/3 certificates ====="
(cd research/bd47-symmetric-n-linear/matrix_checks && python3 m2_certificate.py)
echo
echo "ALL BD-47 REPRODUCTION CHECKS COMPLETED"
