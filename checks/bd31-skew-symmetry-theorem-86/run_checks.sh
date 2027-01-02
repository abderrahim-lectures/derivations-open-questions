#!/usr/bin/env bash
# One reproduction command for BD-31 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

for c in check_n2_identity check_n2_matrix check_n3_m2 check_n3_structured check_weyl_dim; do echo "=== $c.py ==="; python3 -I "$c.py"; done

echo "BD31 SKEW SYMMETRY THEOREM 86 CHECKS DONE"
