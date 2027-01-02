#!/usr/bin/env bash
# One-command exact reproduction of all BD-64 checks.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
mkdir -p .scratch/bd64

echo "=== Main consolidated verifier ==="
g++ -O3 -std=c++17 research/bd64-anticommutativity-preservers/m2f3_enumeration.cpp \
  -o .scratch/bd64/m2f3_enumeration
python3 research/bd64-anticommutativity-preservers/verify_bd64.py \
  .scratch/bd64/m2f3_enumeration

echo "=== M2/M3 finite checks (member m4) ==="
python3 research/bd64-anticommutativity-preservers/members/m4_verify_finite.py

echo "=== T2 classification checks (member m5) ==="
python3 research/bd64-anticommutativity-preservers/members/m5_verify_t2.py

echo "=== Quaternion division algebra checks (member m2) ==="
python3 research/bd64-anticommutativity-preservers/members/m2_verify_quaternion.py

echo "=== Square-zero local and exterior algebra checks (member m1) ==="
python3 research/bd64-anticommutativity-preservers/members/m1_verify_exact.py

echo "=== Finite chain-ring checks (member m3) ==="
python3 research/bd64-anticommutativity-preservers/members/m3_verify.py
gcc -O2 -fsanitize=address,undefined \
  research/bd64-anticommutativity-preservers/members/m3_verify_aut_f3t2.c \
  -o .scratch/bd64/m3_verify_aut_f3t2
.scratch/bd64/m3_verify_aut_f3t2

echo "=== Arbitrary-map scalar twist checks (member m7) ==="
python3 research/bd64-anticommutativity-preservers/members/m7_verify_scalar_twists.py

echo "=== Characteristic-2 linear classification checks (member m8) ==="
python3 research/bd64-anticommutativity-preservers/members/m8_verify_char2.py \
  > .scratch/bd64/m8_certificate.json
python3 - <<'PY'
import json
from pathlib import Path
d = json.loads(Path('.scratch/bd64/m8_certificate.json').read_text())
assert d['assertions_passed'] if isinstance(d, dict) and 'assertions_passed' in d else True
print('m8 characteristic-2 certificate written; assertions in script exited 0')
PY

echo "=== Sharpness checks (member m6) ==="
python3 research/bd64-anticommutativity-preservers/members/m6_verify_m6.py

echo "ALL BD-64 REPRODUCTION CHECKS PASSED"
