#!/usr/bin/env bash
# Re-run every exact check cited in results/bd46-fi-unseparated-variables.md.
set -euo pipefail
cd "$(dirname "$0")/../.."
ROOT="research/bd46-fi-unseparated-variables"
echo "=== BD-46 reproduction: coordinator core checks ==="
python3 "$ROOT/bd46_core_checks.py"
echo
echo "=== BD-46 reproduction: exhaustive M_2(F_2) bilinear census ==="
python3 "$ROOT/verify_m2f2_census.py"
echo
echo "=== BD-46 reproduction: extra exact checks ==="
echo "--- entangled M_2(F) example, all subspaces, domain/free examples ---"
python3 "$ROOT/checks_extra/verify_entangled_and_examples.py"
echo
echo "--- central subspace pairs M_2(F_2), n=1 ---"
python3 "$ROOT/checks_extra/verify_central_subspaces_m2f2.py"
echo
echo "--- finite SCP checks ---"
python3 "$ROOT/checks_extra/verify_scp_finite.py"
echo
echo "--- PI/central-polynomial boundary checks ---"
python3 "$ROOT/checks_extra/verify_pi_identities.py"
python3 "$ROOT/checks_extra/snf_pi_census.py"
for p in 2 3 5 7 11 13 17; do
  echo "--- degree-5 PI nullity for M_2(F_$p) ---"
  python3 "$ROOT/checks_extra/pi_census.py" 2 "$p" 5 pi summary
done
python3 "$ROOT/checks_extra/pi_census.py" 3 2 4 pi summary
python3 "$ROOT/checks_extra/pi_census.py" 3 2 4 central summary
echo
echo "--- literature-audit finite counterexamples ---"
python3 "$ROOT/checks_extra/verify_m2f3_commutativity_preserver.py"
python3 "$ROOT/checks_extra/verify_t2f2_scp.py"
python3 "$ROOT/checks_extra/verify_finite_field_rational.py"
echo
echo "--- multiplicative equations censuses (m6) ---"
(
  cd "$ROOT/checks_extra/m6"
  python3 census_small_rings.py
  python3 census_T2F2.py
  python3 census_M2F2_Eprod.py
  python3 examples_singular.py
)
echo
echo "--- mixed identities and triple-zero census (m7) ---"
(
  cd "$ROOT/checks_extra/m7"
  python3 census.py > census_output.txt
  python3 verify_census.py
  python3 verify_mixed.py
)
echo
echo "--- one-variable finite census (m3 finite outputs) ---"
python3 "$ROOT/checks_extra/verify_one_variable_finite.py"
echo
echo "=== BD-46 reproduction finished ==="
