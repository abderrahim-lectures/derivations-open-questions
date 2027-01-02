#!/usr/bin/env bash
# Re-run every BD-48 check and write the exact output.
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 research/bd48-cyclic-jordan-derivation/verify_bd48.py | tee results/bd48-cyclic-jordan-derivation-exact-output.txt

