#!/usr/bin/env bash
# One reproduction command for BD-64 (verified 2027-01-02).
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS --quiet

( cd research/bd64-anticommutativity-preservers && bash reproduce.sh )

echo "BD64 ANTICOMMUTATIVITY PRESERVERS CHECKS DONE"
