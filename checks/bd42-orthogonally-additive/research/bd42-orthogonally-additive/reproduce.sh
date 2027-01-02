#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 research/bd42-orthogonally-additive/verify_counterexamples.py
python3 research/bd42-orthogonally-additive/verify_2dim_classification.py
python3 research/bd42-orthogonally-additive/verify_dual_numbers.py
python3 research/bd42-orthogonally-additive/verify_T2_positive.py
mkdir -p .scratch/bd42-build
g++ -O2 -o .scratch/bd42-build/t3_n4_rank research/bd42-orthogonally-additive/t3_n4_rank.cpp
.scratch/bd42-build/t3_n4_rank
echo "ALL BD42 CHECKS PASSED"
