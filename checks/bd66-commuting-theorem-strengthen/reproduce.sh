#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 research/bd66-commuting-theorem-strengthen/check_bd66.py
