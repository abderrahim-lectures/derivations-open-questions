#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 research/bd07-3-free-theorem/check_example29_degree3_fi.py
python3 research/bd07-3-free-theorem/check_m3_critical_fi.py
