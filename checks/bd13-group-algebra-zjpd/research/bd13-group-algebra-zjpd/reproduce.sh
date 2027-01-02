#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
echo "=== BD-13: exact checks ==="
python3 research/bd13-group-algebra-zjpd/verify_cyclotomic.py
python3 research/bd13-group-algebra-zjpd/verify_finite_groups.py
python3 research/bd13-group-algebra-zjpd/verify_group_certificates.py
python3 research/bd13-group-algebra-zjpd/verify_double_coset.py
python3 research/bd13-group-algebra-zjpd/verify_magnus.py
echo "ALL BD13 CHECKS PASSED"
