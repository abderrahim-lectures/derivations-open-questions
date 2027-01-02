#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
python3 research/bd39-invertible-range/verify_bd39.py | tee results/bd39-invertible-range-exact-output.txt
