#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../../.."
mkdir -p .scratch/bd14-part7-build
python3 research/bd14/part7/verify_part7.py
(cd research/bd14/part7 && sha256sum -c SHA256SUMS)
