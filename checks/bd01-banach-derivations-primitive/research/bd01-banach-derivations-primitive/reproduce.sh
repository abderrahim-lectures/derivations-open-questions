#!/usr/bin/env bash
# Re-run every exact check for BD-01 (Python) and the algebraic Lean certificate.
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 research/bd01-banach-derivations-primitive/verify_bd01.py \
  | tee results/bd01-banach-derivations-primitive-exact-output.txt
# Algebraic Lean certificate (core unitization/inner-phi identities only; not BD-01).
lean research/bd01-banach-derivations-primitive/BD01Algebraic.lean \
  | tee research/bd01-banach-derivations-primitive/lean-output.txt
if rg -n 'sorryAx|error:' research/bd01-banach-derivations-primitive/lean-output.txt; then
  echo 'Unexpected sorryAx or Lean error' >&2
  exit 1
fi
echo 'LEAN ALGEBRAIC CERTIFICATE PASSED'
