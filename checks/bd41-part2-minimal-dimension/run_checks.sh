#!/usr/bin/env bash
# One reproduction command for the BD-41 part 2 checks.
# Run from this directory: bash run_checks.sh   (FULL_SAT=1 adds the SAT runs)
# Needs Python 3 with numpy and python-sat; SymPy enables the optional audit.
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

rm -rf .scratch
mkdir -p .scratch/root/research .scratch/root/results
cp -r research/bd41-part2 .scratch/root/research/bd41-part2
cp outputs/bd41-part2-f2-strict7.json .scratch/root/results/
( cd .scratch/root && bash research/bd41-part2/reproduce.sh > reproduce-log.txt 2>&1 )
tail -n 1 .scratch/root/reproduce-log.txt | grep -q 'ALL BD41 PART2 CHECKS PASSED'

python3 - <<'PY'
import json
import os
import pathlib
import re

root = pathlib.Path('.scratch/root/results')
pub = pathlib.Path('outputs')


def norm(text):
    text = re.sub(r'"sec":\s*[0-9.eE+-]+', '"sec": 0', text)
    text = re.sub(r'(?<=sec )\d+(\.\d+)?(e[+-]?\d+)?', '0', text)
    text = re.sub(r'(?<=time )\d+(\.\d+)?(e[+-]?\d+)?', '0', text)
    text = re.sub(r'(?<=elapsed )\d+(\.\d+)?', '0', text)
    text = re.sub(r'(?<=done )\d+(\.\d+)?', '0', text)
    text = re.sub(r'(?<=time=)\d+(\.\d+)?', '0', text)
    return text


TEXT = [
    'bd41-part2-monomial-scan.txt',
    'bd41-part2-skew-output.txt',
    'bd41-part2-f2-strict7-output.txt',
    'bd41-part2-filtered-local-f2.txt',
    'bd41-part2-filtered-local-f3.txt',
]
JSON = [
    'bd41-part2-monomial-scan.json',
    'bd41-part2-skew-certificates.json',
    'bd41-part2-f2-strict7.json',
]
extra = []
if os.environ.get('FULL_SAT') == '1':
    extra = [
        'bd41-part2-sat-unital-f2-m5-mode0.txt',
        'bd41-part2-sat-unital-f2-m5-mode1.txt',
    ]

for name in JSON:
    a = norm((pub / name).read_text())
    b = norm((root / name).read_text())
    if json.loads(a) != json.loads(b):
        raise SystemExit(f'output mismatch: {name}')
for name in TEXT + extra:
    a = norm((pub / name).read_text())
    b = norm((root / name).read_text())
    if a != b:
        raise SystemExit(f'output mismatch: {name}')
print('regenerated outputs match outputs/ modulo timing fields')
PY

if python3 -c 'import sympy' 2>/dev/null; then
  ( cd .scratch/root && PYTHONPATH=research/bd41-part2 python3 research/bd41-part2/characteristic_audit.py > characteristic-audit.txt 2>&1 )
  diff -q .scratch/root/characteristic-audit.txt outputs/bd41-part2-m11-characteristic-audit-output.txt
  echo 'characteristic audit matches outputs/'
else
  echo 'skipped characteristic audit (SymPy is not installed)'
fi

rm -rf .scratch
sha256sum -c SHA256SUMS --quiet
echo 'ALL BD41 PART2 CHECKS PASSED'
