#!/usr/bin/env python3
"""Run all exact verification scripts (integer/rational arithmetic only) and print outputs.

Usage:  python3 verify_all.py
"""
import subprocess, sys, os

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = ["finite_census.py", "q2_certificate.py", "c01_certificate.py"]

for s in SCRIPTS:
    print(f"$ python3 {s}")
    r = subprocess.run([sys.executable, os.path.join(HERE, s)], text=True)
    if r.returncode != 0:
        raise SystemExit(f"{s} failed with exit code {r.returncode}")
    print()
print("ALL EXACT VERIFICATIONS PASSED")
