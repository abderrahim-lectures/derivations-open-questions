#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
export PYTHONDONTWRITEBYTECODE=1
echo "=== BD-45 audit: symbolic constraint rank vs direct evaluation ==="
python3 research/bd45-banning-mathieu/audit_direct_rank.py
echo
echo "=== BD-45 exact finite semisimple algebra check ==="
python3 research/bd45-banning-mathieu/finite_semisimple.py
echo
echo "=== BD-45 characteristic-2 exact counterexample on M_2(F_2) ==="
python3 research/bd45-banning-mathieu/char2_m2f2.py
echo
echo "=== ALL BD-45 CHECKS PASSED ==="
