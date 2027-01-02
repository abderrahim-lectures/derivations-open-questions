#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../../.." && pwd)"
cd "$ROOT"
OUT="$ROOT/results/bd14-part8-exact-output.txt"
PYTHONHASHSEED=0 python3 -u "$HERE/verify_part8.py" > "$OUT"
PYTHONHASHSEED=0 python3 -u "$HERE/verify_c34.py" >> "$OUT"
(cd "$HERE" && sha256sum -c SHA256SUMS) >> "$OUT"
