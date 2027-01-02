#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
python3 research/bd57-span-cl-kl-ml/check_examples.py
python3 research/bd57-span-cl-kl-ml/check_two_step.py
python3 research/bd57-span-cl-kl-ml/check_f2_dim4_census.py
python3 research/bd57-span-cl-kl-ml/check_small_fields.py
echo "=== ALL BD-57 CHECKS PASSED ==="
