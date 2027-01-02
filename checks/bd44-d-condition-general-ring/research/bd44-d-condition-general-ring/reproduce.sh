#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 research/bd44-d-condition-general-ring/check_bd44.py | tee results/bd44-d-condition-general-ring-exact-output.txt
