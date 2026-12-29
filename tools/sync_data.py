#!/usr/bin/env python3
"""Copy the bresar-derivations ledger data into data/ and build data/sources.tsv.

Usage: python3 -I tools/sync_data.py [LEDGER_DIR]

LEDGER_DIR is a checkout of the research ledger entry
ledger/projects/bresar-derivations (default: the local research-ideas tree).
The public files carry no local machine paths; the public name is
derivations-open-questions.
"""
from __future__ import annotations

import csv
import json
import os
import re
import sys
import unicodedata
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
DATA = REPO / "data"
PUBLIC_NAME = "derivations-open-questions"
DEFAULT_LEDGER = Path(os.environ.get(
    "BRESAR_LEDGER",
    "/home/adrabi/dev/research-ideas/ledger/projects/bresar-derivations"))
DEFAULT_INDEX = Path(os.environ.get(
    "CORPUS_INDEX",
    "/home/adrabi/dev/research-ideas/corpus/index.md"))

COPY_MD = [
    "conjectures.md", "hub.md", "big-picture.md",
    "special-algebras-strategy.md", "lean-coverage.md",
]
COPY_TSV = [
    ("citation-network.tsv", "citation-network.tsv"),
    ("author-graph-nodes.tsv", "author-graph-nodes.tsv"),
    ("author-graph-edges.tsv", "author-graph-edges.tsv"),
    ("author-candidates.tsv", "author-candidates.tsv"),
    ("bresar-bibliography.tsv", "bibliography.tsv"),
]


def norm(text: str) -> str:
    text = unicodedata.normalize("NFKD", text).encode("ascii", "ignore").decode()
    return re.sub(r"[^a-z0-9]", "", text.lower())


def read_tsv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def corpus_titles(index: Path) -> dict[str, str]:
    titles: dict[str, str] = {}
    if not index.exists():
        return titles
    for line in index.read_text(encoding="utf-8").splitlines():
        parts = [p.strip() for p in line.strip().strip("|").split("|")]
        if len(parts) >= 2 and len(parts[0]) == 64:
            titles[parts[0]] = parts[1]
    return titles


def strip_pdf(name: str) -> tuple[str, str]:
    """Return (title, year) from a library file name like 'Title (2002).pdf'."""
    name = name.rsplit("/", 1)[-1]
    year = ""
    m = re.search(r"\((\d{4})\)", name)
    if m:
        year = m.group(1)
    name = re.sub(r"\.pdf$|\.txt$", "", name, flags=re.I)
    name = re.sub(r"\s*\(\d{4}\)\s*$", "", name)
    return name.strip(), year


def main() -> int:
    ledger = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_LEDGER
    if not ledger.is_dir():
        print(f"sync_data: ledger directory not found: {ledger}", file=sys.stderr)
        return 1
    DATA.mkdir(exist_ok=True)

    for name in COPY_MD:
        src = ledger / name
        if not src.exists():
            print(f"sync_data: missing {src}", file=sys.stderr)
            return 1
        text = src.read_text(encoding="utf-8")
        (DATA / name).write_text(text.replace("bresar-derivations", PUBLIC_NAME),
                                 encoding="utf-8")
    for src_name, dst_name in COPY_TSV:
        src = ledger / src_name
        if not src.exists():
            print(f"sync_data: missing {src}", file=sys.stderr)
            return 1
        (DATA / dst_name).write_bytes(src.read_bytes())

    sources = {r[0]: r[1] for r in
               csv.reader((ledger / "sources.tsv").open(encoding="utf-8"), delimiter="\t")
               if r and len(r) >= 2}
    refmap = {r[1]: r[2] for r in
              csv.reader((ledger / "references-map.tsv").open(encoding="utf-8"), delimiter="\t")
              if r and len(r) >= 3 and r[0].isdigit()}
    titles = corpus_titles(DEFAULT_INDEX)
    bib_list = [(norm(r["title"]), r) for r in
                read_tsv(ledger / "bresar-bibliography.tsv") if r.get("title")]
    bib = dict(bib_list)

    def bib_row(title: str):
        key = norm(title)
        if key in bib:
            return bib[key]
        hits = [(k, r) for k, r in bib_list if len(k) > 12 and
                (key.startswith(k) or k.startswith(key))]
        return max(hits, key=lambda pair: len(pair[0]))[1] if hits else None

    path_json = json.loads((ledger / "axiom-path.json").read_text(encoding="utf-8"))
    path_json["project"] = PUBLIC_NAME
    ref_nodes = {n["key"]: n for n in path_json["nodes"] if n.get("kind") == "reference"}

    def resolve_base(key: str) -> str:
        raw = sources.get(key, "")
        if raw.startswith("corpus/text/"):
            return titles.get(Path(raw).stem, "")
        if raw:
            return Path(raw).name
        return ""

    entries: dict[str, str] = {}
    for key in sorted(set(sources) | set(ref_nodes)):
        node = ref_nodes.get(key)
        node_title = (node or {}).get("title", "")
        if node and node_title and node_title != key and "(" in node_title:
            cite = node_title
        else:
            base = Path(refmap[key]).name if key in refmap else resolve_base(key)
            title, year = strip_pdf(base)
            if not title:
                title = node_title or key
            row = bib_row(title)
            rowauthors, rowyear, rowtitle = "", "", ""
            if row:
                rowauthors = (row.get("coauthors") or "").strip()
                rowyear = (row.get("year") or "").strip()
                rowtitle = (row.get("title") or "").strip()
            if rowtitle and norm(rowtitle)[:20] == norm(title)[:20]:
                title = rowtitle
            if not year:
                year = rowyear
            if not year:
                m = re.search(r"(19|20)\d{2}$", key)
                year = m.group(0) if m else ""
            if rowauthors:
                cite = f"M. Brešar {rowauthors}, {title} ({year})"
            elif key.startswith("Bresar") or "bresar" in key.lower():
                cite = f"M. Brešar, {title} ({year})"
            else:
                cite = f"{title} ({year})"
        entries[key] = cite.strip()

    # Reference nodes carry a title, not a path.
    for node in path_json["nodes"]:
        if node.get("kind") == "reference":
            node["source"] = entries.get(node["key"], node.get("title", ""))
    (DATA / "axiom-path.json").write_text(
        json.dumps(path_json, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")

    with (DATA / "sources.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["no", "key", "cite"])
        for i, key in enumerate(sorted(entries, key=lambda k: (entries[k].lower(), k)), 1):
            writer.writerow([i, key, entries[key]])
    print(f"sync_data: {len(entries)} references, data written to {DATA}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
