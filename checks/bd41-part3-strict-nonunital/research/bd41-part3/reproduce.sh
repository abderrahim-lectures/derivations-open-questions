#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 research/bd41-part3/strict_product_certificate.py
python3 research/bd41-part3/verify_f3_local_dim7.py
python3 research/bd41-part3/quaternion_strict5.py
python3 research/bd41-part3/run_filtered.py
python3 research/bd41-part3/run_peirce.py
echo "ALL BD41 PART3 CHECKS PASSED"
