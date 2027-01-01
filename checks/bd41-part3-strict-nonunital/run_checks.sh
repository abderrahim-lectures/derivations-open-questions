#!/usr/bin/env bash
# One reproduction command for the BD-41 part 3 checks.
# Run from this directory: bash run_checks.sh
# Needs Python 3 with python-sat (solver names kissat404 and cadical195).
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

rm -rf .scratch
mkdir -p .scratch/root/research .scratch/root/results
cp -r research/bd41-part3 .scratch/root/research/bd41-part3
( cd .scratch/root && bash research/bd41-part3/reproduce.sh > reproduce-log.txt 2>&1 )
tail -n 1 .scratch/root/reproduce-log.txt | grep -q 'ALL BD41 PART3 CHECKS PASSED'

python3 - <<'PY'
import json
import pathlib
import re

root = pathlib.Path('.scratch/root/results')
pub = pathlib.Path('outputs')


def norm(text):
    text = re.sub(r'"build_seconds":\s*[0-9.eE+-]+', '"build_seconds": 0', text)
    text = re.sub(r'"seconds":\s*[0-9.eE+-]+', '"seconds": 0', text)
    text = re.sub(r'\([0-9]+\.[0-9]+s\)', '(0s)', text)
    return text


TEXT = [
    'bd41-part3-strict7-output.txt',
    'bd41-part3-local-dim7-output.txt',
    'bd41-part3-quaternion-output.txt',
    'bd41-part3-filtered-output.txt',
    'bd41-part3-peirce-output.txt',
]
JSON = [
    'bd41-part3-strict7-certificates.json',
    'bd41-part3-filtered-output.json',
    'bd41-part3-peirce-output.json',
]

for name in JSON:
    a = norm((pub / name).read_text())
    b = norm((root / name).read_text())
    if json.loads(a) != json.loads(b):
        raise SystemExit(f'output mismatch: {name}')
for name in TEXT:
    a = norm((pub / name).read_text())
    b = norm((root / name).read_text())
    if a != b:
        raise SystemExit(f'output mismatch: {name}')
print('regenerated outputs match outputs/ modulo timing fields')
PY

rm -rf .scratch
sha256sum -c SHA256SUMS --quiet
echo 'ALL BD41 PART3 CHECKS PASSED'
