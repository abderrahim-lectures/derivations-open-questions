#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 research/bd02-phi-derivations-radical/verify_bd02.py | tee results/bd02-phi-derivations-radical-exact-output.txt
