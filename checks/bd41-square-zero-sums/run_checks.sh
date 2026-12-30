#!/usr/bin/env bash
# One reproduction command for the BD-41 checks.
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

rm -rf .scratch
mkdir -p .scratch/root/research
cp -r research/bd41 .scratch/root/research/bd41
( cd .scratch/root && bash research/bd41/reproduce.sh > reproduce-log.txt 2>&1 )
tail -n 1 .scratch/root/reproduce-log.txt | grep -q 'ALL BD41 CHECKS PASSED'

python3 - <<'PY'
import json
import pathlib
import re

root = pathlib.Path('.scratch/root/results')
pub = pathlib.Path('outputs')

TIME_KEYS = ('time', 'time_s', 'elapsed', 'elapsed_seconds')


def strip(obj):
    if isinstance(obj, dict):
        return {k: strip(v) for k, v in obj.items() if k not in TIME_KEYS}
    if isinstance(obj, list):
        return [strip(v) for v in obj]
    return obj


def norm_tn(text):
    return re.sub(r'^\$ \S*/check_tri_f', '$ check_tri_f', text, flags=re.M)


def norm_p5(text):
    text = re.sub(r'"time": [0-9.eE+-]+', '"time": 0', text)
    return re.sub(r'time [0-9.]+', 'time 0', text)


JSONS = ['bd41-exact-table.json', 'bd41-posets5-scan.json']
texts = {
    'bd41-counterexample-output.txt': lambda t: t,
    'bd41-exact-output.txt': lambda t: t,
    'bd41-posets5-output.txt': norm_p5,
    'bd41-posets6-f2-results.json': lambda t: t,
    'bd41-posets6-f3-results.txt': lambda t: t,
    'bd41-posets7-height5-f2-results.txt': lambda t: t,
    'bd41-T8-F2-check.txt': lambda t: t,
    'bd41-Tn-scans.txt': norm_tn,
}
for name in JSONS:
    a = strip(json.load(open(pub / name)))
    b = strip(json.load(open(root / name)))
    if a != b:
        raise SystemExit(f'output mismatch: {name}')
for name, fn in texts.items():
    a = fn((pub / name).read_text())
    b = fn((root / name).read_text())
    if a != b:
        raise SystemExit(f'output mismatch: {name}')
print('regenerated outputs match outputs/ modulo timing fields')
PY

python3 independent_check.py > .scratch/independent.txt 2>&1
tail -n 1 .scratch/independent.txt | grep -q 'INDEPENDENT BD41 CHECKS PASSED'
echo 'independent_check: INDEPENDENT BD41 CHECKS PASSED'

rm -rf .scratch
sha256sum -c SHA256SUMS --quiet
echo 'ALL BD41 CHECKS PASSED'
