#!/usr/bin/env bash
# Re-run every BD-49 exact check and write the exact output.
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 research/bd49-cyclic-derivation-inner/verify_bd49.py | tee results/bd49-cyclic-derivation-inner-exact-output.txt
