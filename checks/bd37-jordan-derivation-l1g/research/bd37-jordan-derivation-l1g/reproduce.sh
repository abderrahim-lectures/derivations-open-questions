#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 check_semigroup_counterexample.py
echo
python3 check_finite_group_algebras.py
echo
python3 finite_dual_check.py
echo
python3 character_defect_check.py
echo
python3 augmentation_squares.py
echo
python3 exterior_zero_product_certificate.py
echo
python3 quasimorphism_search.py
echo
echo "ALL BD37 REPRODUCTION CHECKS PASSED"
