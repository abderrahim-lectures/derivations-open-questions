#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
mkdir -p .scratch
python3 research/bd88-mathieu-norm/verify_bd88.py > .scratch/bd88-mathieu-norm-output.txt
cat .scratch/bd88-mathieu-norm-output.txt
diff -u results/bd88-mathieu-norm-exact-output.txt .scratch/bd88-mathieu-norm-output.txt
echo "BD-88 REPRODUCE_OK"
