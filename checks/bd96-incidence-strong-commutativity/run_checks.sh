#!/usr/bin/env bash
# One reproduction command for the core BD-96 checks.
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

rm -rf .scratch
mkdir -p .scratch

norm_json() { python3 -B normalize.py json "$1" > "$2"; }

echo "== T_2 over F_2: all bijective strong preservers =="
python3 -B research/bd96/t2_exact.py 2 > .scratch/bd96-t2-f2.json
norm_json .scratch/bd96-t2-f2.json .scratch/bd96-t2-f2.norm.json
diff -u outputs/bd96-t2-f2.json .scratch/bd96-t2-f2.norm.json

echo "== T_2 over F_3: all bijective strong preservers =="
python3 -B research/bd96/t2_exact.py 3 > .scratch/bd96-t2-f3.json
norm_json .scratch/bd96-t2-f3.json .scratch/bd96-t2-f3.norm.json
diff -u outputs/bd96-t2-f3.json .scratch/bd96-t2-f3.norm.json

echo "== V over F_2: all strong maps =="
python3 -B research/bd96/v_f2_exact.py > .scratch/bd96-v-f2.txt
diff -u outputs/bd96-v-f2.txt .scratch/bd96-v-f2.txt

echo "== Height-one constructor on V and the crown K_{2,2} over F_2 =="
python3 -B research/bd96/height_one_check.py > .scratch/bd96-height-one-constructor.json
norm_json .scratch/bd96-height-one-constructor.json .scratch/bd96-height-one-constructor.norm.json
diff -u outputs/bd96-height-one-constructor.json .scratch/bd96-height-one-constructor.norm.json

echo "== T_3 over F_2 and F_3, and the crown K_{2,2} over F_2: spectrum scans =="
python3 -B research/bd96/spectrum_scan.py T3 2 --output .scratch/bd96-t3-f2-spectrum.json
norm_json .scratch/bd96-t3-f2-spectrum.json .scratch/bd96-t3-f2-spectrum.norm.json
diff -u outputs/bd96-t3-f2-spectrum.json .scratch/bd96-t3-f2-spectrum.norm.json

python3 -B research/bd96/spectrum_scan.py T3 3 --output .scratch/bd96-t3-f3-spectrum.json
norm_json .scratch/bd96-t3-f3-spectrum.json .scratch/bd96-t3-f3-spectrum.norm.json
diff -u outputs/bd96-t3-f3-spectrum.json .scratch/bd96-t3-f3-spectrum.norm.json

python3 -B research/bd96/spectrum_scan.py Crown22 2 --output .scratch/bd96-crown22-f2-spectrum.json
norm_json .scratch/bd96-crown22-f2-spectrum.json .scratch/bd96-crown22-f2-spectrum.norm.json
diff -u outputs/bd96-crown22-f2-spectrum.json .scratch/bd96-crown22-f2-spectrum.norm.json

echo "== Nonlinear strong bijections over F_2: T_2 and V =="
python3 -B research/bd96/verify_nonlinear_f2.py > .scratch/bd96-nonlinear-f2-t2-v.txt
diff -u outputs/bd96-nonlinear-f2-t2-v.txt .scratch/bd96-nonlinear-f2-t2-v.txt

echo "== Four-point connected posets over F_2: all commuting-graph automorphism orbits of D =="
python3 -B verify_orbits.py > .scratch/bd96-nonlinear-f2-all4.txt
diff -u outputs/bd96-nonlinear-f2-all4.txt .scratch/bd96-nonlinear-f2-all4.txt

rm -rf .scratch
sha256sum -c SHA256SUMS --quiet
echo "ALL BD96 CORE CHECKS PASSED"
