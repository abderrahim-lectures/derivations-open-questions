#!/usr/bin/env bash
# One reproduction command for BD-66 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd66-commuting-theorem-strengthen/reproduce.sh

echo "BD66 COMMUTING THEOREM STRENGTHEN CHECKS DONE"
