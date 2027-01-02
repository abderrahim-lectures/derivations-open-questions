#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../../.."
mkdir -p .scratch/bd14-part6-build
python3 research/bd14/part6/verify_part6.py
