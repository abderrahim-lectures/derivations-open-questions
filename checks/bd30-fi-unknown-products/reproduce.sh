#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
echo "=== BD-30 reproduction: product-separated functional identities ==="
echo
echo "--- coordinator exact verification (m=2 dims, F2 m=3 census, torus ranks) ---"
python3 verify_bd30.py
echo
echo "--- m=3 commutative field classification (F2/F3 exhaustive torus + families) ---"
python3 m3_field_checker.py
echo
echo "--- m=3 commutative domain checker (F2/F3 normal forms) ---"
python3 m3_commutative_checker.py
echo
echo "--- normalized m=3 three-term identity on prime rings (F2 exhaustive + F2xF2 counterexample) ---"
python3 m3_prime_normalized_checker.py
echo
echo "--- m=3 two-term identities on M_2(F_2) (nonadditive examples) ---"
python3 m3_twoterm_checker.py
echo
echo "--- m=2 scalar arbitrary-function theorem (F2/F3 exhaustive) ---"
python3 m2_scalar_arbitrary_check.py
echo
echo "--- m=2 non-prime exact linear systems (F2/F3) ---"
python3 m2_nonprime_finite.py
echo
echo "--- m=2 non-prime explicit counterexample certificates ---"
python3 m2_nonprime_certificates.py
echo
echo "--- overlapping-variable construction f(x)xg(x)=0 (M_2..M_3 checks) ---"
python3 bc_overlap_construction_check.py
echo
echo "--- central-valued F2 census (zero-valued m=3 identity) ---"
python3 m4_central_f2_checker.py
echo
echo "--- division-ring m=4 families: exact rational quaternion sanity ---"
python3 m4_division_quaternion_check.py
echo
echo "--- m=6 torus elementary-pair formula check over F_5 ---"
python3 m6_torus_pairs_check.py
echo
echo "--- overlapping-variable f(x)xg(x)=0 on M_2(F_2): full certificate ---"
python3 overlap_m2f2_certificate.py verify
echo
echo "--- direct evaluation of all 149323 certified pairs ---"
python3 overlap_m2f2_exhaustive_check.py
echo
echo "=== ALL BD-30 REPRODUCTION CHECKS PASSED ==="
