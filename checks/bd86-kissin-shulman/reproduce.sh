#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 research/bd86-kissin-shulman/check_bd86.py
