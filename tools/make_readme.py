#!/usr/bin/env python3
"""Write README.md from the same data as the site. Run with python3 -I tools/make_readme.py."""
from __future__ import annotations

import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import site_data as D

REPO = D.REPO
SITE = D.SITE_URL


def bullets(items: list[str]) -> str:
    return "\n".join(f"- {x}" for x in items) + "\n"


def table(headers: list[str], rows: list[list[str]]) -> str:
    out = ["| " + " | ".join(headers) + " |",
           "|" + "|".join("---" for _ in headers) + "|"]
    for row in rows:
        out.append("| " + " | ".join(row) + " |")
    return "\n".join(out) + "\n"


def register_line(item: dict) -> str:
    return (f"- **{item['id']}** ({item['state']}). {item['question']} "
            f"Source: {item['source'].rstrip('.')}. Needed: {item['needed']}")


def build() -> str:
    reg = D.parse_register()
    big = D.parse_big_picture()
    hub = D.parse_hub()
    lean = D.parse_lean()
    strategy = D.parse_strategy()
    ap = D.load_axiom_path()
    sources = D.load_sources()
    graph = D.load_author_graph()
    biblio = D.load_bibliography_count()
    bd, r, sd = reg["bd"], reg["r"], reg["sd"]
    bd_cls = Counter(i["cls"] for i in bd)
    r_cls = Counter(i["cls"] for i in r)
    rel = graph["relations"]

    out: list[str] = []
    out.append(f"# {D.TITLE}\n")
    out.append("Author: Abderrahim Adrabi.\nYear: 2026.\n")
    out.append(f"Website: <{SITE}>\n")
    out.append("Site development: see [DEVELOPMENT.md](DEVELOPMENT.md) for the "
               "generator modules, build commands, and tests.\n")
    out.append("Supported by the Open Math Model (OMM) platform, team 1337_M4th.\n")
    out.append("The program uses the Open Math OS project `derivations-open-questions` "
               "and a question register built from the literature on derivations.\n")

    out.append("## Problem and notation\n")
    out.append(
        "This program searches and registers the open questions and conjectures on "
        "derivations and related topics from the research literature: "
        "derivations of rings and algebras, Lie and Jordan derivations, local and "
        "2-local derivations, biderivations, higher and generalized derivations, "
        "functional identities, $d$-free sets, commuting maps and zero product "
        "determined algebras. Everything rests on located sources: every item "
        "carries a source, its state and what is needed to close it.\n")
    out.append(
        "The deepest live question of the register is the noncommutative "
        "Singer--Wermer conjecture (BD-01): every (possibly discontinuous) "
        "derivation of a Banach algebra leaves every primitive ideal invariant.\n")
    out.append("### The objects\n")
    out.append(bullets(big["objects"]))
    out.append("### Main known results\n")
    out.append(bullets(big["results"]))

    out.append("## Timeline of discoveries\n")
    for date, title, text in D.TIMELINE:
        out.append(f"- **{date}.** {title}. {text}")
    out.append("")

    out.append("## Results in simple terms\n")
    out.append(
        "The program is a search program: its current result is the question "
        "register. No new theorem is proved yet. The boards below list every "
        "register item by its state; the SD list holds the questions that later "
        "work settles, with the paper that settles each one.\n")
    out.append(table(["Board", "Items"], [
        ["Settled in the literature", str(len(sd) + bd_cls.get("settled", 0) + r_cls.get("settled", 0))],
        ["Refuted", str(bd_cls.get("refuted", 0) + r_cls.get("refuted", 0))],
        ["Partly settled", str(bd_cls.get("partly", 0) + r_cls.get("partly", 0))],
        ["Still open", str(bd_cls.get("open", 0) + r_cls.get("open", 0))],
    ]))
    out.append("### Settled in the literature\n")
    for s in sd:
        out.append(f"- **{s['id']}. {s['lead']}.** {s['body']}")
    out.append("")
    for i in bd + r:
        if i["cls"] == "settled":
            out.append(register_line(i))
    out.append("")
    out.append("### Refuted\n")
    for i in bd + r:
        if i["cls"] == "refuted":
            out.append(register_line(i))
    out.append("")
    out.append("### Partly settled\n")
    for i in bd + r:
        if i["cls"] == "partly":
            out.append(register_line(i))
    out.append("")
    out.append("### Still open\n")
    for i in bd + r:
        if i["cls"] == "open":
            out.append(register_line(i))
    out.append("")
    out.append("### Conflicts and checks\n")
    out.append(bullets(reg["conflicts"]))

    out.append("## Questions and conjectures by author\n")
    out.append(
        "The questions and conjectures of the authors are kept in one hub. "
        "Fifteen come from the open-problem list of the Handbook of Derivations "
        "of Rings and Algebras; seven come from the Consensus search of "
        "2026-12-28; six come from the papers of Benkovič and Khrypchenko. "
        "The hub groups 28 items of the register (BD-69 to BD-96) by theme and "
        "names the author of each one.\n")
    out.append("### Named hub items\n")
    out.append(table(["Author", "Question", "Hub item", "State"], hub["named"]))
    for g in hub["groups"]:
        out.append(f"### {g['title']}\n")
        out.append(table(["ID", "Author", "Question", "State"], g["rows"]))
    out.append("### The hub in numbers\n")
    out.append(bullets(hub["numbers"]))

    out.append("## Progress\n")
    out.append("### Numbers\n")
    progress = [
        f"**{biblio}** papers and **6** books on Brešar's homepage.",
        "64 papers matched to local text (similarity at least 0.92) and 30 read "
        "for open-problem wording.",
        f"**{len(sources)}** sources in the reference list; 43 mapped library files.",
        "Papergraph database: 167 Brešar records, 2,761 citing edges from 1,381 "
        "works and 1,303 reference edges to 773 references.",
        f"Author graph: **{graph['nodes']:,}** canonical authors and "
        f"**{graph['edges']:,}** edges ({rel.get('cites-bresar', 0)} cites-bresar, "
        f"{rel.get('cited-by-bresar', 0)} cited-by-bresar, {rel.get('coauthor', 0)} "
        f"coauthor).",
        "Citation network: the top 60 citing authors and the top 60 referenced "
        "authors. The full data are in `data/citation-network.tsv`, "
        "`data/author-graph-nodes.tsv` and `data/author-graph-edges.tsv`.",
        f"Register: {len(bd) + len(r)} BD items and {len(sd)} SD items; "
        f"states: {bd_cls.get('open', 0) + r_cls.get('open', 0)} open, "
        f"{bd_cls.get('partly', 0) + r_cls.get('partly', 0)} partly settled, "
        f"{bd_cls.get('settled', 0) + r_cls.get('settled', 0)} settled in the "
        f"register, {bd_cls.get('refuted', 0) + r_cls.get('refuted', 0)} refuted, "
        f"plus {len(sd)} settled items in the literature.",
        f"Axiom path: {ap['total']} nodes; kinds "
        + ", ".join(f"{k} {v}" for k, v in sorted(ap["kinds"].items())) + "; status "
        + ", ".join(f"{k} {v}" for k, v in sorted(ap["statuses"].items())) + ".",
        f"Lean: {ap['checked']} of {ap['conjecture_total']} results and conjectures "
        f"naming a Lean check.",
    ]
    out.append(bullets(progress))
    out.append("### Search log\n")
    out.append(bullets([
        "Brešar's homepage: 183 papers and 6 books. The list is parsed into "
        "`data/bibliography.tsv`.",
        "Local library and corpus: 9,881 titles in the corpus index; 64 Brešar "
        "papers matched; 30 papers with open-problem wording read with their "
        "printed page numbers.",
        "Papergraph database: 167 Brešar records; cached edges read directly "
        "(2,761 citing edges from 1,381 works; 1,303 reference edges to 773 "
        "references).",
        "Consensus: 24 queries (2026-12-28). The key is set, and the hybrid search "
        "returns up to 300 results per query.",
        "Fetches: five citing papers have no local copy and stay recorded as leads; "
        "the rest of the recent citers are leads in the citation network.",
    ]))
    out.append("### Special-algebra proof strategy\n")
    out.append("Owner directive (2026-12-29): when a proof or a disproof of a "
               "general item is stuck, start with these algebras and families:\n")
    out.append(bullets(strategy["families"]))
    out.append(strategy["first_candidate"] + "\n")
    out.append("### Phase log\n")
    for date, phase, text in D.PHASE_LOG:
        out.append(f"- **{date}, {phase}.** {text}")
    out.append("")

    out.append("## Axiom path\n")
    out.append(
        "Every definition, result and conjecture of the register has a node in the "
        "axiom path of the program. The path runs from the Mathlib foundations and "
        "eleven definitions to the conjectures.\n")
    out.append(bullets([
        f"**{ap['total']}** nodes: "
        + ", ".join(f"{k} {v}" for k, v in sorted(ap["kinds"].items())) + ".",
        "Status: " + ", ".join(f"{k} {v}" for k, v in sorted(ap["statuses"].items())) + ".",
        f"Results and conjectures naming a Lean check: {ap['checked']} of "
        f"{ap['conjecture_total']}.",
    ]))
    out.append("Open the interactive debugger: "
               "<https://abderrahim-lectures.github.io/derivations-open-questions/axiom-path.html> "
               "(source: `docs/axiom-path.html`).\n")

    out.append("## Lean checks\n")
    out.append("### Existing declarations\n")
    out.append(bullets(lean["declarations"]))
    out.append("### Coverage of the register\n")
    out.append(table(["Node", "Statement", "Lean declaration", "Status"],
                     lean["coverage"]))
    out.append("### Counts\n")
    out.append(bullets(lean["counts"]))
    out.append(lean["next_step"] + "\n")

    out.append("## References\n")
    out.append(f"{len(sources)} sources of the register, the hub and the axiom path "
               "(`data/sources.tsv`).\n")
    for s in sources:
        out.append(f"{s['no']}. {s['cite']}")
    out.append("")

    out.append("## Cite\n")
    out.append("```bibtex")
    out.append("@misc{AdrabiDerivationsOpenQuestions,")
    out.append("  author = {Adrabi, Abderrahim},")
    out.append("  title = {Open Questions and Conjectures on Derivations},")
    out.append("  year = {2026},")
    out.append("  howpublished = {\\url{https://github.com/abderrahim-lectures/derivations-open-questions}}")
    out.append("}")
    out.append("```\n")

    out.append("## Repository layout\n")
    out.append("- `data/` — the register (`conjectures.md`), the hub (`hub.md`), the "
               "big picture, the strategy, the Lean coverage, the axiom path "
               "(`axiom-path.json`), the references (`sources.tsv`), the citation "
               "network and the author graph.")
    out.append("- `docs/` — the built site: `index.html` and the axiom-path "
               "debugger `axiom-path.html`.")
    out.append("- `tools/` — `sync_data.py`, `make_site.py`, `make_readme.py`, "
               "`site_data.py`, `site_render.py`, `site_assets.py`, "
               "`axiom-path.py`, the layout checker and the vendored KaTeX.")
    out.append("")

    out.append("## Build\n")
    out.append("```bash")
    out.append("python3 -I tools/sync_data.py        # copy the ledger data")
    out.append("python3 -I tools/axiom-path.py build data && mv data/axiom-path.html docs/")
    out.append("python3 -I tools/make_site.py        # rebuild docs/index.html")
    out.append("python3 -I tools/make_readme.py      # rebuild README.md")
    out.append("node tools/check-page-layout.mjs docs/index.html")
    out.append("bash tools/update_site.sh            # all of the above")
    out.append("bash tools/update_site.sh --push     # rebuild, commit and push")
    out.append("```")
    out.append("")
    return "\n".join(out)


def main() -> int:
    (REPO / "README.md").write_text(build(), encoding="utf-8")
    print("make_readme: wrote README.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
