#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 research/bd55-lie-derivations-cstar/verify_bd55.py > .scratch/bd55/verify_now.txt
cat .scratch/bd55/verify_now.txt
diff -u results/bd55-lie-derivations-cstar-exact-output.txt .scratch/bd55/verify_now.txt
echo REPRODUCE_OK
