#!/bin/sh
# Deterministic exact reproduction for m12's BD-34 nilpotent report.
# Run from this directory.  Requires Python 3 and SymPy; no network access.
set -eu
python3 -m py_compile zpd_exact.py verify_l5.py verify_l7.py \
    plucker_subspace_census.py test_zpd_exact.py
python3 test_zpd_exact.py
python3 verify_l5.py
python3 verify_l7.py
python3 plucker_subspace_census.py 2
python3 plucker_subspace_census.py 3
printf '%s\n' 'ALL BD-34 REPRODUCTION CHECKS PASSED'
