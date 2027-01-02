#!/usr/bin/env bash
# BD-35 reproduction: re-runs every exact checker used in the report.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
echo "=== BD-35 finite building blocks (coordinator) ==="
python3 research/bd35-infinite-lie-zpd/finite_blocks.py --quick
echo "=== BD-35 central reduction / finite core checks (coordinator) ==="
python3 research/bd35-infinite-lie-zpd/central_reduction_checks.py
echo "=== BD-35 m10 positive-characteristic Witt ==="
python3 research/bd35-infinite-lie-zpd/members/m10/verify_witt_charp.py
echo "=== BD-35 m11 field-dependent 5-dimensional Lie algebra ==="
python3 research/bd35-infinite-lie-zpd/members/m11/verify.py
echo "=== BD-35 m4 semidirect criterion and G_m/G_infinity ==="
python3 research/bd35-infinite-lie-zpd/members/m4/check_non_zpd.py
echo "=== BD-35 m5 non-unital current counterexample ==="
python3 research/bd35-infinite-lie-zpd/members/m5/check_certificate.py
echo "=== BD-35 m2 standard parabolic subalgebras (exact C++ grid) ==="
( cd research/bd35-infinite-lie-zpd/members/m2 && bash reproduce.sh )
echo "=== BD-35 m3 codimension-4 Plucker reduction and L_K certificates ==="
python3 research/bd35-infinite-lie-zpd/members/m3/check.py
echo "=== BD-35 m8 codimension-two bivector theorem / derived rank <=2 ==="
python3 research/bd35-infinite-lie-zpd/members/m8/verify.py
echo "=== BD-35 m6 indecomposable 6-dimensional nilpotent ==="
python3 research/bd35-infinite-lie-zpd/members/m6/check_6dim_nilpotent.py
echo "=== BD-35 m1 directed-union finite building blocks ==="
python3 research/bd35-infinite-lie-zpd/members/m1/verify_finite_building_blocks.py
echo "=== BD-35 m12 filtered-colimit exact checks ==="
python3 research/bd35-infinite-lie-zpd/members/m12/exact_checks.py
echo "ALL BD-35 CHECKS PASSED"
