#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 research/bd73-vukman-conjecture/check_bd73.py | tee results/bd73-vukman-conjecture-exact-output.txt
