#!/usr/bin/env bash
# One reproduction command for BD-73 (verified 2027-01-02).
# Run from this directory: bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

bash research/bd73-vukman-conjecture/reproduce.sh

echo "BD73 VUKMAN CONJECTURE CHECKS DONE"
