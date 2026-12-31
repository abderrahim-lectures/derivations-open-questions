#!/usr/bin/env bash
# Rebuild the derivations-open-questions program site.
# Usage: bash tools/update_site.sh [--no-sync] [--push]
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
LEDGER="${BRESAR_LEDGER:-/home/adrabi/dev/research-ideas/ledger/projects/bresar-derivations}"
cd "$REPO"

if [ "${1:-}" != "--no-sync" ]; then
  if [ ! -d "$LEDGER" ]; then
    echo "update_site: ledger directory not found: $LEDGER (set BRESAR_LEDGER)" >&2
    exit 1
  fi
  python3 -I tools/sync_data.py "$LEDGER"
fi

python3 -I tools/axiom-path.py build data
mv data/axiom-path.html docs/axiom-path.html
python3 -I tools/make_site.py
python3 -I tools/make_readme.py
node tools/check-page-layout.mjs docs/index.html

if [ "${1:-}" = "--push" ]; then
  bash "$REPO/tools/update_report.sh" --publish || echo "update_site: programme report update failed" >&2
  if [ -n "$(git status --porcelain)" ]; then
    git add README.md docs data tools report pdf
    if ! git diff --cached --quiet; then
      git -c user.name="Abderrahim Adrabi" \
          -c user.email="184391033+abderrahim-lectures@users.noreply.github.com" \
          commit -m "site: rebuild program page"
      git push origin main
    fi
  fi
fi

if [ "${1:-}" != "--push" ]; then
  bash "$REPO/tools/update_report.sh" || echo "update_site: programme report update failed" >&2
fi
