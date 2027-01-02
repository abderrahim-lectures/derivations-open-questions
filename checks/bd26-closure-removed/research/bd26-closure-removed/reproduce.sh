#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
mkdir -p results
python3 research/bd26-closure-removed/verify_counterexample.py | tee results/bd26-closure-removed-exact-output.txt
