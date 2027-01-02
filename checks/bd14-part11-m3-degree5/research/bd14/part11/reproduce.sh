#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../../.." && pwd)"
cd "$ROOT"
OUT="$ROOT/results/bd14-part11-exact-output.txt"
{
  echo "=== BD-14 m11 inherited certificates: c=1,2 sizes 35..37 and c=1 size 33 ==="
  PYTHONHASHSEED=0 python3 -u "$HERE/m11/rebuild_graph.py"
  PYTHONHASHSEED=0 python3 -u "$HERE/m11/verify_certificates.py"
  PYTHONHASHSEED=0 python3 -u "$HERE/verify_part11.py"
} > "$OUT" 2>&1
(cd "$HERE" && sha256sum -c SHA256SUMS) >> "$OUT"
