#!/usr/bin/env python3
"""Build the LaTeX program report for the derivations-open-questions program.

Reads the same data as the public page (data/ through tools/site_data.py) and
writes report/derivations-open-questions-report.tex.  Run with --update to
bump the version when the content changed, compile the PDF and, with
--publish, upload a new version on alphaXiv.  Run through update_report.sh.
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))

import report_tex as T  # noqa: E402
import report_publish as P  # noqa: E402
import site_data as D  # noqa: E402

KEY = "derivations-open-questions"
REPORT_TITLE = "Open Questions and Conjectures on Derivations: program report"
REPORT_SLUG = "derivations-open-questions-programme-report"
AUTHORS = ["Abderrahim Adrabi"]
SOURCE_URL = D.GITHUB
REPORT_BIBTEX = """@misc{AdrabiDerivationsOpenQuestionsReport,
  author = {Adrabi, Abderrahim},
  title = {Open Questions and Conjectures on Derivations: program report},
  year = {2026},
  howpublished = {\\url{https://github.com/abderrahim-lectures/derivations-open-questions}}
}"""


def _r(text: str, refs=None) -> str:
    return T.render_mixed(T.strip_internal(text), refs)


def _register_item(item: dict, notes: dict) -> str:
    note = notes.get(item["id"])
    needed = _r(item["needed"]).strip()
    if not needed.endswith((".", "?", "!")):
        needed += "."
    text = ("\\textbf{" + T.escape_text(item["id"]) + "} (\\emph{" + _r(item["state"]) + "}). "
            + _r(item["question"]) + " \\emph{Source:} " + _r(item["source"].rstrip(".")) + ". "
            + "\\emph{Needed:} " + needed)
    if note:
        text += " " + _r(note)
    return text


def _abstract(reg: dict, ap: dict, sources: list) -> str:
    bd = reg["bd"]
    cls = Counter(i["cls"] for i in bd)
    st = ap["statuses"]
    statuses = ", ".join(f"{k} {st[k]}" for k in sorted(st))
    return (
        "This report records the state of the program that registers the open questions and "
        "conjectures on derivations, and its progress. The register has "
        f"{len(bd)} questions and conjectures (BD-01 to BD-{len(bd):02d}) and "
        f"{len(reg['sd'])} questions settled in the literature (SD-01 to SD-{len(reg['sd']):02d}). "
        f"This version lists {cls.get('open', 0)} open items, {cls.get('partly', 0)} partly settled items, "
        f"{cls.get('settled', 0)} settled items and {cls.get('refuted', 0)} refuted item in the register, "
        f"the related-author hub, the special-algebra strategy, the progress of the search, the "
        f"Lean coverage, and {len(sources)} references. "
        f"The axiom path has {ap['total']} nodes: {statuses}. "
        f"The program website {D.SITE_URL} holds the live version of this content."
    )


def _problem(big: dict) -> str:
    intro = (
        "This program searches and registers the open questions and conjectures on "
        "derivations and related topics from the research literature: derivations of rings and "
        "algebras, Lie and Jordan derivations, local and 2-local derivations, biderivations, "
        "higher and generalized derivations, functional identities, $d$-free sets, commuting "
        "maps and zero product determined algebras. Every item carries a located source, its "
        "state and what is needed to close it."
    )
    intro2 = (
        "The deepest live question of the register is the noncommutative Singer--Wermer "
        "conjecture (BD-01): every (possibly discontinuous) derivation of a Banach algebra leaves "
        "every primitive ideal invariant."
    )
    return "\n".join([
        r"\section{The problem and notation}",
        r"\noindent " + T.escape_text(D.SUBTITLE),
        "",
        _r(intro),
        "",
        _r(intro2),
        "",
        r"\subsection*{The objects}",
        T.items([_r(t) for t in big["objects"]]),
        "",
        r"\subsection*{Main known results}",
        T.items([_r(t) for t in big["results"]]),
    ])


def _timeline() -> str:
    rows = []
    for date, title, text in D.TIMELINE:
        rows.append("\\textbf{" + T.escape_text(date) + " --- " + _r(title) + ".} " + _r(text))
    return "\n".join([
        r"\section{Timeline of discoveries}",
        r"\noindent The papers and events behind the register, in order.",
        "",
        T.items(rows, "enumerate"),
    ])


def _results(reg: dict) -> str:
    bd = reg["bd"]
    by = {"settled": [], "refuted": [], "partly": [], "open": []}
    for item in bd:
        by[item["cls"]].append(item)
    notes = reg["notes"]
    sd_items = ["\\textbf{" + T.escape_text(s["id"]) + ". " + _r(s["lead"]) + "} " + _r(s["body"])
                for s in reg["sd"]]
    settled = sd_items + [_register_item(i, notes) for i in by["settled"]]
    intro = (
        "The program is a search program: its current result is the question register. "
        "No new theorem is proved yet. Each item gives the question, its located source and "
        "what is needed to close it. The SD list holds the questions that later work settles, "
        "with the paper that settles each one."
    )
    return "\n".join([
        r"\section{Results in simple terms}",
        r"\noindent " + _r(intro),
        "",
        r"\subsection*{Settled in the literature (" + str(len(settled)) + ")}",
        T.items(settled),
        "",
        r"\subsection*{Refuted (" + str(len(by["refuted"])) + ")}",
        T.items([_register_item(i, notes) for i in by["refuted"]]),
        "",
        r"\subsection*{Partly settled (" + str(len(by["partly"])) + ")}",
        T.items([_register_item(i, notes) for i in by["partly"]]),
        "",
        r"\subsection*{Still open (" + str(len(by["open"])) + ")}",
        T.items([_register_item(i, notes) for i in by["open"]]),
        "",
        r"\subsection*{Conflicts and checks}",
        T.items([_r(c) for c in reg["conflicts"] if "claude --resume" not in c]),
    ])


def _hub(hub: dict) -> str:
    intro = (
        "The questions and conjectures of the authors are kept in one hub. Fifteen come from "
        "the open-problem list of the Handbook of Derivations of Rings and Algebras; seven come "
        "from the Consensus search of 2026-12-28; six come from the papers of Benkovič and "
        "Khrypchenko. The hub groups 28 items of the register (BD-69 to BD-96) by theme and "
        "names the author of each one."
    )
    named_rows = [[_r(c) for c in row[:4]] for row in hub["named"]]
    named = T.longtable(
        ["Author", "Question", "Hub item", "State"], named_rows,
        r">{\raggedright\arraybackslash}p{2.2cm} "
        r">{\raggedright\arraybackslash}p{5.5cm} "
        r">{\raggedright\arraybackslash}p{1.8cm} "
        r">{\raggedright\arraybackslash}p{3.0cm}")
    parts = [
        r"\section{Questions and conjectures by author}",
        r"\noindent The questions of the authors, by author and by theme.",
        "",
        _r(intro),
        "",
        r"\subsection*{Named hub items}",
        r"{\small",
        named,
        r"}",
    ]
    for group in hub["groups"]:
        rows = [[_r(c) for c in row[:4]] for row in group["rows"]]
        table = T.longtable(
            ["ID", "Author", "Question", "State"], rows,
            r">{\raggedright\arraybackslash}p{1.2cm} "
            r">{\raggedright\arraybackslash}p{2.4cm} "
            r">{\raggedright\arraybackslash}p{5.9cm} "
            r">{\raggedright\arraybackslash}p{2.9cm}")
        parts += ["", r"\subsection*{" + _r(group["title"]) + "}", r"{\small", table, r"}"]
    parts += ["", r"\subsection*{The hub in numbers}",
              T.items([_r(t) for t in hub["numbers"]])]
    return "\n".join(parts)


def _progress(reg: dict, hub: dict, lean: dict, strategy: dict, ap: dict,
              sources: list, graph: dict, biblio: int) -> str:
    bd = reg["bd"]
    bd_cls = Counter(i["cls"] for i in bd)
    rel = graph["relations"]
    numbers = [
        f"**{biblio}** papers and **6** books on Brešar's homepage.",
        "64 papers matched to local text (similarity at least 0.92) and 30 read for "
        "open-problem wording.",
        f"**{len(sources)}** sources in the reference list; 43 mapped library files.",
        "Papergraph database: 167 Brešar records, 2,761 citing edges from 1,381 works and "
        "1,303 reference edges to 773 references.",
        f"Author graph: **{graph['nodes']:,}** canonical authors and **{graph['edges']:,}** edges "
        f"({rel.get('cites-bresar', 0)} cites-bresar, {rel.get('cited-by-bresar', 0)} "
        f"cited-by-bresar, {rel.get('coauthor', 0)} coauthor).",
        "Citation network: the top 60 citing authors and the top 60 referenced authors.",
        f"Register: {len(bd)} BD items and {len(reg['sd'])} SD items; states: "
        f"{bd_cls.get('open', 0)} open, {bd_cls.get('partly', 0)} partly settled, "
        f"{bd_cls.get('settled', 0)} settled in the register, {bd_cls.get('refuted', 0)} refuted, "
        f"plus {len(reg['sd'])} settled items in the literature.",
        f"Axiom path: {ap['total']} nodes; kinds "
        + ", ".join(f"{k} {v}" for k, v in sorted(ap["kinds"].items())) + "; status "
        + ", ".join(f"{k} {v}" for k, v in sorted(ap["statuses"].items())) + ".",
        f"Lean: {ap['checked']} of {ap['conjecture_total']} results and conjectures naming a "
        f"Lean check.",
    ]
    search_log = [
        "Brešar's homepage: 183 papers and 6 books. The list is parsed into "
        "`data/bibliography.tsv`.",
        "Local library and corpus: 9,881 titles in the corpus index; 64 Brešar papers matched; "
        "30 papers with open-problem wording read with their printed page numbers.",
        "Papergraph database: 167 Brešar records; cached edges read directly (2,761 citing "
        "edges from 1,381 works; 1,303 reference edges to 773 references).",
        "Consensus: 24 queries (2026-12-28). The key is set, and the hybrid search returns up "
        "to 300 results per query.",
        "Fetches: five citing papers have no local copy and stay recorded as leads; the rest "
        "of the recent citers are leads in the citation network.",
    ]
    phase_rows = ["\\textbf{" + T.escape_text(date) + " --- " + T.escape_text(phase) + ".} "
                  + _r(text) for date, phase, text in D.PHASE_LOG]
    return "\n".join([
        r"\section{Progress}",
        r"\noindent What the search has covered, the numbers and the log.",
        "",
        r"\subsection*{Numbers}",
        T.items([_r(t) for t in numbers]),
        "",
        r"\subsection*{Search log}",
        T.items([_r(t) for t in search_log]),
        "",
        r"\subsection*{Special-algebra proof strategy}",
        _r("When a proof or a disproof of a general item is stuck, start with these algebras "
           "and families:"),
        T.items([_r(t) for t in strategy["families"]]),
        _r(strategy["first_candidate"]),
        "",
        r"\subsection*{Phase log}",
        T.items(phase_rows, "enumerate"),
    ])


def _axiom_path(ap: dict) -> str:
    kinds = ", ".join(f"{k} {v}" for k, v in sorted(ap["kinds"].items()))
    statuses = ", ".join(f"{k} {v}" for k, v in sorted(ap["statuses"].items()))
    return "\n".join([
        r"\section{Axiom path}",
        r"\noindent Every definition, result and conjecture of the register has a node in the "
        r"axiom path of the program. The path runs from the Mathlib foundations and eleven "
        r"definitions to the conjectures.",
        "",
        f"The axiom path has {ap['total']} nodes: {kinds}. "
        f"The status is: {statuses}. "
        f"Results and conjectures naming a Lean check: {ap['checked']} of "
        f"{ap['conjecture_total']}.",
        "",
        r"The interactive axiom-path page is at \url{" + D.SITE_URL + "axiom-path.html}.",
    ])


def _lean(lean: dict) -> str:
    rows = [[_r(c) for c in row[:4]] for row in lean["coverage"]]
    table = T.longtable(
        ["Node", "Statement", "Lean declaration", "Status"], rows,
        r">{\raggedright\arraybackslash}p{2.3cm} "
        r">{\raggedright\arraybackslash}p{3.5cm} "
        r">{\raggedright\arraybackslash}p{4.9cm} "
        r">{\raggedright\arraybackslash}p{2.2cm}")
    return "\n".join([
        r"\section{Lean checks}",
        r"\noindent The Lean declarations that exist and the gaps of the register.",
        "",
        r"\subsection*{Existing declarations}",
        T.items([_r(t) for t in lean["declarations"]]),
        "",
        r"\subsection*{Coverage of the register}",
        r"{\small",
        table,
        r"}",
        "",
        r"\subsection*{Counts}",
        T.items([_r(t) for t in lean["counts"]]),
        "",
        _r(lean["next_step"]),
    ])


def _references(sources: list) -> str:
    entries = [(s["key"], _r(s["cite"]) + ".") for s in sources]
    return "\n".join([
        r"\section{References}",
        r"\noindent " + str(len(sources)) + " sources of the register, the hub and the axiom "
        r"path.",
        "",
        T.bibliography(entries),
    ])


def _cite() -> str:
    return "\n".join([
        r"\section{Cite this work}",
        r"\noindent Please cite the program page; each paper carries its own bib entry in its "
        r"LaTeX source.",
        "",
        r"\begin{lstlisting}",
        REPORT_BIBTEX,
        r"\end{lstlisting}",
        "",
        r"\noindent This report is version \reportversion, compiled \reportdate. "
        r"It mirrors the program page at \url{" + D.SITE_URL + r"}.",
    ])


def build_document() -> dict:
    reg = D.parse_register()
    big = D.parse_big_picture()
    hub = D.parse_hub()
    lean = D.parse_lean()
    strategy = D.parse_strategy()
    ap = D.load_axiom_path()
    sources = D.load_sources()
    graph = D.load_author_graph()
    biblio = D.load_bibliography_count()
    body = "\n\n".join([
        _problem(big), _timeline(), _results(reg), _hub(hub),
        _progress(reg, hub, lean, strategy, ap, sources, graph, biblio),
        _axiom_path(ap), _lean(lean), _references(sources), _cite(),
    ])
    abstract = _abstract(reg, ap, sources)
    T.assert_us_english(abstract)
    T.assert_us_english(body)
    return {
        "title": REPORT_TITLE,
        "slug": REPORT_SLUG,
        "authors": AUTHORS,
        "author_tex": "Abderrahim Adrabi",
        "affil_tex": T.escape_text(D.AFFILIATION) + "\\\\\n\\url{" + D.ORCID + "}",
        "abstract_tex": T.escape_text(abstract),
        "abstract_plain": abstract,
        "body_tex": body,
        "website": D.SITE_URL,
        "source": SOURCE_URL,
        "pdf_title": REPORT_TITLE,
        "pdf_author": "Abderrahim Adrabi",
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--update", action="store_true", help="write the report when changed and build it")
    ap.add_argument("--publish", action="store_true", help="publish a new alphaXiv version when needed")
    ap.add_argument("--force", action="store_true", help="write a new version even without a change")
    args = ap.parse_args()
    doc = build_document()
    if args.update:
        out = P.update(REPO, KEY, doc, publish=args.publish, force=args.force)
    else:
        out = {"programme": KEY, "content_sha256": P.content_hash(doc)}
    print(json.dumps(out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
