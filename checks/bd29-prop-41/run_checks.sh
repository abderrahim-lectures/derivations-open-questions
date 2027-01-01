#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS
out="$(mktemp)"
trap 'rm -f "$out"' EXIT
python3 research/bd29/verify_counterexample.py | tee "$out"
tail -n 1 "$out" | grep -q 'BD-29 COUNTEREXAMPLE VERIFIED\.$'
