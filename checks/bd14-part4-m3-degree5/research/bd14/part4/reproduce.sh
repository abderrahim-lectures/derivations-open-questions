#!/bin/bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
cd "$ROOT"
PART="research/bd14/part4"
BUILD=".scratch/bd14-part4-build"
mkdir -p "$BUILD"

echo "=== BD-14 part 4: size-9 residual census and cut templates ==="
# 1. Compile exact C++ scanners
g++ -O3 -march=native -fopenmp -o "$BUILD/scan9p" "$PART/scan9/scan9p.cpp"
g++ -O3 -march=native -fopenmp -o "$BUILD/template9" "$PART/template9.cpp"
echo "BUILD: scan9p and template9 compiled"

# 2. Residual census: verify pinned exact scan files; optionally rerun the full
#    exhaustive 45,112,100,614-candidate enumeration with RUN_SCANS=1.
if [ "${RUN_SCANS:-0}" = "1" ]; then
  for k in 1 2 3 4; do
    OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}" "$BUILD/scan9p" "$k" 20000000 "$k" "$BUILD/scan_c${k}.out" \
      > "$BUILD/scan_c${k}.stdout" 2> "$BUILD/scan_c${k}.stderr"
    python3 - "$PART" "$BUILD" "$k" <<'PY'
import sys, os
part, build, k = sys.argv[1], sys.argv[2], sys.argv[3]
a = sorted(l.strip() for l in open(os.path.join(build, f'scan_c{k}.out')) if l.strip())
b = sorted(l.strip() for l in open(os.path.join(part, 'data', f'residual_c{k}.out')) if l.strip())
stdout = open(os.path.join(build, f'scan_c{k}.stdout')).read().strip()
assert a == b, (k, len(a), len(b))
print(f"SCAN c={k}: {stdout} | MATCH stored support set ({len(a)} supports)")
PY
  done
else
  python3 - "$PART" <<'PY'
import sys, os, hashlib
part = sys.argv[1]
pins = {
 1: '61a92b09d8382bdeddd08b2bedd153bcaaba630005138f4980c4ecd6c71e1bc3',
 2: 'bf7ef7eb5976c4fb50ce3ae37c0194af4c867837809a6407bcffd0858a782219',
 3: '4ac9fed14227aa2773c7dec51c9f81b7f564cfc458c489c0f17235bdd8a5f191',
 4: '6cedc53a6bb9ab561c800f3d07f804260de934a4667c2973ae991280a7d7144e',
}
counts = {1: 19, 2: 652, 3: 930, 4: 5156}
for k in (1,2,3,4):
    p = os.path.join(part, 'data', f'residual_c{k}.out')
    data = open(p, 'rb').read()
    assert hashlib.sha256(data).hexdigest() == pins[k], (k, 'pin mismatch')
    lines = [l for l in data.decode().splitlines() if l.strip()]
    assert len(lines) == counts[k], (k, len(lines))
    print(f"SCAN c={k}: pinned exact residual file verified: {counts[k]} supports, SHA-256 {pins[k]}")
print("SCAN pinned total: 19+652+930+5156 = 6757 residual supports")
PY
fi

# 3. Template search reproduction (0.2 s)
"$BUILD/template9" "$PART/data/template_cases.txt" "$BUILD/template_results_new.txt" 2> "$BUILD/template9.stderr"
if cmp -s "$BUILD/template_results_new.txt" "$PART/data/template_results.txt"; then
  echo "TEMPLATE SEARCH: 752 cases / 752 connected spanning trees / $(grep -c '^EDGE' "$BUILD/template_results_new.txt") edges | MATCH stored certificate"
else
  echo "TEMPLATE SEARCH: MISMATCH"; exit 1
fi

# 4. Independent exact verification of every size-9 certificate/check
python3 "$PART/verify_size9.py"

# 5. Extension class E_{10,16} and augmentation wall (exact all-field verifier)
if [ "${SKIP_EXTENSION:-0}" != "1" ]; then
  python3 "$PART/extension10_16/verify_residual_extensions.py" > "$BUILD/extension10_16_output.txt"
  tail -2 "$BUILD/extension10_16_output.txt"
  python3 "$PART/extension10_16/verify_wall.py"
else
  echo "EXTENSION: skipped by SKIP_EXTENSION=1"
fi
echo "=== ALL BD-14 PART-4 CHECKS FINISHED ==="
