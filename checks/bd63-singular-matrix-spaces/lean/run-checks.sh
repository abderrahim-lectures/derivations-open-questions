#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
output="exact-output.txt"
tmp="exact-output.txt.tmp"
trap 'rm -f "$tmp"' EXIT

{
  echo "BD-63 library audit: exact reproduction output"
  echo "== Toolchain =="
  lean --version
  sed -n 's/^Snapshot: /Mathlib snapshot: /p' /opt/nucleus/docs/PROVENANCE.md
  echo
  echo "== API signature checks (Api.lean) =="
  lean Api.lean
  echo
  echo "== Proof build and axiom audit (BD63.lean) =="
  lean BD63.lean
} >"$tmp" 2>&1

cat "$tmp"
mv "$tmp" "$output"
trap - EXIT
