#!/usr/bin/env bash
# One-command exact reproduction for BD-41 deliverables.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
cd "$root"
mkdir -p results .scratch

echo "[1/7] consolidated exact table and witness certificates"
python3 research/bd41/verify_all.py > results/bd41-exact-run-log.txt
test -s results/bd41-exact-table.json
test -s results/bd41-exact-output.txt

echo "[2/7] 10-dimensional monomial counterexample certificate"
python3 research/bd41/counterexample.py > results/bd41-counterexample-output.txt

echo "[3/7] exact FWT/DFT scans for T_n (F2 n<=7, F3 n<=6)"
bash research/bd41/run_Tn_scans.sh > results/bd41-Tn-scans.txt

echo "[4/7] all 5-point incidence algebras over F2 and F3"
python3 research/bd41/scan_posets5.py > results/bd41-posets5-output.txt

echo "[5/7] supplementary 6-point and 7-point incidence checks"
bash research/bd41/run_extra_posets.sh

echo "[6/7] exact T8(F2) FWT scan (modular, 2^28 elements)"
g++ -O3 -std=c++17 research/bd41/check_triangular_f2_mod.cpp -o .scratch/check_tri_f2_mod
.scratch/check_tri_f2_mod 8 > results/bd41-T8-F2-check.txt 2>&1

echo "[7/7] assertion checks on generated outputs"
python3 - <<'PY'
import json, pathlib, sys
root = pathlib.Path('.')
d = json.load(open(root/'results/bd41-exact-table.json'))
assert len(d) == 64, len(d)
assert all(r['comm_in_spanS'] for r in d)
expected = {
 'M2(F2)': 3, 'M3(F2)': 3, 'M3(F3)': 4, 'M2(F3)': 2,
 'T2(F2)': 1, 'T2(F3)': 1, 'T3(F2)': 2, 'T3(F3)': 2,
}
for r in d:
    if r['label'] in expected:
        assert r['N'] == expected[r['label']], (r['label'], r['N'])
# Check every witness has explicit square-zero summands and preimage.
for r in d:
    if r['N'] == 0:
        continue
    assert 'x_ambient' in r and 'y_ambient' in r and len(r['summands_ambient']) == r['N']
ce = (root/'results/bd41-counterexample-output.txt').read_text()
assert 'p=2' in ce and 'p=3' in ce and 'c in span(S)=False' in ce
tn = (root/'results/bd41-Tn-scans.txt').read_text()
assert 'missing=0' in tn
assert 'T8(F2): |S+S|=268435456 / 268435456 missing=0' in (root/'results/bd41-T8-F2-check.txt').read_text()
p5 = json.load(open(root/'results/bd41-posets5-scan.json'))
assert len(p5) == 126
assert all((r['maxdist_J'] == 2) == r['has3'] for r in p5)
p6 = json.load(open(root/'results/bd41-posets6-f2-results.json'))
assert len(p6) == 318 and sum(x['missing'] for x in p6) == 0
f63 = (root/'results/bd41-posets6-f3-results.txt').read_text().splitlines()
assert len(f63) == 318 and all('missing=0' in l for l in f63)
f75 = (root/'results/bd41-posets7-height5-f2-results.txt').read_text().splitlines()
assert len(f75) == 207 and all('missing=0' in l for l in f75)
print("ALL BD41 CHECKS PASSED")
PY
