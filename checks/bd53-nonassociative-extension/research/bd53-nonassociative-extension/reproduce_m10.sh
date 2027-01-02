#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 verify.py > exact-output.txt
grep -q '^ALL EXACT CHECKS PASSED$' exact-output.txt
printf '%s\n' 'Reproduction passed: exact-output.txt contains ALL EXACT CHECKS PASSED'
