#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 research/bd25-two-results-common/check_m2_symbolic.py
python3 research/bd25-two-results-common/check_bd25.py
echo "BD-25 REPRODUCTION COMPLETE"
