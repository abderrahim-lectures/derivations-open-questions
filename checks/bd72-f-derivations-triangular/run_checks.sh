#!/usr/bin/env bash
# One reproduction command for the BD-72 checks.
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

rm -rf .scratch
mkdir -p .scratch
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"

python3 research/bd72/run_all.py \
  | sed -E 's/^(ALL BD-72 EXACT CHECKS COMPLETED) in [0-9.]+s$/\1/' \
  > .scratch/bd72-exact-output.txt
diff -u outputs/bd72-exact-output.txt .scratch/bd72-exact-output.txt

python3 research/bd72/symbolic_t2.py > .scratch/bd72-symbolic-t2.txt
diff -u outputs/bd72-symbolic-t2.txt .scratch/bd72-symbolic-t2.txt

lean -c .scratch/bd72_checks.c research/bd72/Lean/bd72_checks.lean
leanc -O2 .scratch/bd72_checks.c -o .scratch/bd72_checks
.scratch/bd72_checks > .scratch/bd72-lean-output.txt
diff -u outputs/bd72-lean-output.txt .scratch/bd72-lean-output.txt
if grep -q ' = false' .scratch/bd72-lean-output.txt; then
  echo "LEAN CERTIFICATE FAILURE" >&2
  exit 1
fi

rm -rf .scratch
sha256sum -c SHA256SUMS --quiet
echo "ALL BD72 CHECKS PASSED"
