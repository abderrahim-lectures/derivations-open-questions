#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
cd "$ROOT"
BUILD="$ROOT/.scratch/bd84-part2"
mkdir -p "$BUILD" "$ROOT/results"
OUT="$ROOT/results/bd84-part2-exact-output.txt"
: > "$OUT"

g++ -O2 -std=c++17 research/bd84/part2/m3f4/m12_m3f4_verify.cpp \
    -o "$BUILD/m3f4_verify" >"$BUILD/m3f4_compile.log" 2>&1
"$BUILD/m3f4_verify" research/bd84/part2/m3f4/m12_m3f4_certificate.txt 2>&1 | tee -a "$OUT"

cd "$ROOT/research/bd84/part2/m4f2"
python3 verify_m4f2.py rank_witnesses_m4f2.txt 2>&1 | tee -a "$OUT"
python3 verify_double_cover.py double_commutator_cover_m4f2.txt 2>&1 | tee -a "$OUT"
python3 verify_symbolic.py 2>&1 | tee -a "$OUT"
python3 verify_mask10.py 2>&1 | tee -a "$OUT"
python3 classify_m4f2.py "$BUILD/classification_m4f2.txt" 2>&1 | tee -a "$OUT"
diff -q "$BUILD/classification_m4f2.txt" classification_m4f2.txt
echo "CLASSIFICATION_BYTES_MATCH" | tee -a "$OUT"

cd "$ROOT"
python3 research/bd84/part2/exact_counts.py 2>&1 | tee -a "$OUT"

for pat in \
  "M12_M3F4_VERIFY_OK field=F4 char=2 d=3 degree=3" \
  "DOUBLE_COMMUTATOR_COVER_PASS" \
  "SYMBOLIC_CUBIC_CHECKS_PASS" \
  "MASK10_RANK_NORMAL_FORM_CHECKS_PASS" \
  "CLASSIFICATION_M4F2_PASS" \
  "CLASSIFICATION_BYTES_MATCH" \
  "EXACT_COUNTS_PASS"; do
  grep -Fq "$pat" "$OUT"
done
echo "ALL BD84 PART2 CHECKS PASSED" | tee -a "$OUT"
