#!/usr/bin/env bash
# Re-run every exact finite check for BD-06 and write the exact output file.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
mkdir -p results
python3 research/bd06-strong-degree/verify_bd06.py | tee results/bd06-strong-degree-exact-output.txt
echo "BD06 REPRODUCTION OK"
