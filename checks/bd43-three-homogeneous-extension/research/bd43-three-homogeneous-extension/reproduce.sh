#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 research/bd43-three-homogeneous-extension/check_bd43.py | tee results/bd43-three-homogeneous-extension-exact-output.txt
