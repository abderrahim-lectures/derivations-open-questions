#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 research/bd74-larson-reflexive/check_bd74.py | tee results/bd74-larson-reflexive-exact-output.txt
