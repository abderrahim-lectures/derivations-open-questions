#!/usr/bin/env bash
# One-command reproduction for BD-22 deliverables.
set -euo pipefail
cd "$(dirname "$0")"
ROOT=$(cd ../.. && pwd)
python3 verify_all.py | tee "$ROOT/results/bd22-idempotent-generation-exact-output.txt"
grep -q "ALL BD22 CHECKS PASSED" "$ROOT/results/bd22-idempotent-generation-exact-output.txt"
