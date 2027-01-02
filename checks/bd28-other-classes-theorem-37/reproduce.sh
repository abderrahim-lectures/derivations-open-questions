#!/usr/bin/env bash
# Re-run every check for BD-28 from the repository root.
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 research/bd28-other-classes-theorem-37/check_sources.py
python3 research/bd28-other-classes-theorem-37/verify.py
