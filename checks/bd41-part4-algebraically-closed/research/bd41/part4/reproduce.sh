#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../../.."
mkdir -p results
{
  python3 research/bd41/part4/verify_a9.py
  python3 research/bd41/part4/verify_peirce.py
  python3 research/bd41/part4/verify_local_cases.py
  python3 research/bd41/part4/verify_base_change.py
  echo "ALL BD41 PART4 CHECKS PASSED"
} | tee results/bd41-part4-exact-output.txt
