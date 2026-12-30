#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 research/bd92/verify_a10.py > results/bd92-main-output.txt
python3 research/bd92/census_examples.py > results/bd92-census-output.txt
python3 research/bd92/census_incidence.py 3 4 > results/bd92-incidence-census.txt
echo "OK: wrote results/bd92-main-output.txt results/bd92-census-output.txt results/bd92-incidence-census.txt"
