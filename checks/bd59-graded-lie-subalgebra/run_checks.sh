#!/usr/bin/env bash
# One reproduction command for BD-59 (verified 2027-01-02).
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

( cd research/bd59-graded-lie-subalgebra && bash reproduce.sh )

echo "BD59 GRADED LIE SUBALGEBRA CHECKS DONE"
