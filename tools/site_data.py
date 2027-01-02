"""Content and parsing for the derivations-open-questions site."""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
DATA = REPO / "data"
KATEX_JS = REPO / "tools" / "vendor" / "katex.min.js"

TITLE = "Open Questions and Conjectures on Derivations"
SITE_URL = "https://abderrahim-lectures.github.io/derivations-open-questions/"
META_DESC = ("Open questions and conjectures on derivations from the research "
             "literature: 96 sourced questions with their state, a related-author "
             "hub, 74 references, an author graph and Lean coverage.")
SUBTITLE = ("A research program that registers the open questions and conjectures on "
            "derivations and related topics from the research literature, each with "
            "a located source, its state and what is needed to close it.")
AUTHORS = "Abderrahim Adrabi"
ORCID = "https://orcid.org/0000-0001-5003-4047"
AFFILIATION = ("Faculty of Sciences, Mohammed V University in Rabat · "
               "Faculty of Educational Sciences, Mohammed V University in Rabat")
GITHUB = "https://github.com/abderrahim-lectures/derivations-open-questions"
KEYWORDS = ("derivations, open questions, conjectures, Lie derivations, Jordan "
            "derivations, local derivations, 2-local derivations, biderivations, "
            "functional identities, commuting maps, zero product determined "
            "algebras, Matej Brešar, Lean")

MATH_RE = re.compile(r"\$\$(.+?)\$\$|\$([^$]+?)\$", re.S)


def read_text(name: str) -> str:
    return (DATA / name).read_text(encoding="utf-8")


def split_row(line: str) -> list[str]:
    """Split a markdown table row; protect the escaped pipe of LaTeX norms."""
    protected = line.strip().replace(r"\|", "\u0001")
    return [c.strip().replace("\u0001", r"\|")
            for c in protected.strip("|").split("|")]


def classify_state(state: str) -> str:
    s = state.lower()
    if s.startswith("settled for") or s.startswith("settled when"):
        return "partly"
    if s.startswith("refuted"):
        return "refuted"
    if s.startswith("settled"):
        return "settled"
    if "partly settled" in s or "mostly settled" in s:
        return "partly"
    return "open"


def table_rows(text: str, prefix: str | None = None) -> list[list[str]]:
    rows = []
    for line in text.splitlines():
        if not line.strip().startswith("|"):
            continue
        cells = split_row(line)
        if not cells or set(cells[0]) <= set("-: "):
            continue
        if prefix is not None and not cells[0].startswith(prefix):
            continue
        rows.append(cells)
    return rows


def slice_between(text: str, start: str, end: str | None) -> str:
    i = text.find(start)
    if i < 0:
        return ""
    i += len(start)
    j = text.find(end, i) if end else -1
    return text[i:j] if j >= 0 else text[i:]


def parse_register() -> dict:
    text = read_text("conjectures.md")
    part_a = slice_between(text, "## Part A", "## Part B")
    part_b = ""
    part_c = slice_between(text, "## Part B", "## Conflicts and checks")
    conflicts = slice_between(text, "## Conflicts and checks", None)

    def items(part: str, prefix: str) -> list[dict]:
        out = []
        for row in table_rows(part, prefix):
            if len(row) != 5:
                raise ValueError(
                    f"register row {row[0]} has {len(row)} cells, expected 5; "
                    "a raw | in math splits the markdown table. "
                    "Use \\lvert ... \\rvert or escape the pipe as \\|."
                )
            out.append(dict(id=row[0], question=row[1], source=row[2],
                            state=row[3], needed=row[4],
                            cls=classify_state(row[3])))
        return out

    bd = items(part_a, "BD-")
    r = items(part_b, "BD-")
    sd = []
    for line in part_c.splitlines():
        m = re.match(r"- \*\*(SD-\d+)\.\s*(.+?)\*\*\s*(.*)$", line.strip())
        if m:
            body = re.sub(r";\s*id \d+, local", "", m.group(3))
            sd.append(dict(id=m.group(1), lead=m.group(2).rstrip("."), body=body))
    notes = {}
    for line in part_a.splitlines():
        m = re.match(r"- \*\*(BD-\d+)\.\*\*\s*(.*)$", line.strip())
        if m:
            notes[m.group(1)] = m.group(2)
    return dict(bd=bd, r=r, sd=sd, notes=notes,
                conflicts=[l[2:].strip() for l in conflicts.splitlines()
                           if l.strip().startswith("- ")])


def parse_big_picture() -> dict:
    text = read_text("big-picture.md")
    obj = slice_between(text, "## 1. The objects", "## 2.")
    res = slice_between(text, "## 2. The main known results", "## 3.")
    return dict(objects=[l[2:].strip() for l in obj.splitlines()
                         if l.strip().startswith("- ")],
                results=[l[2:].strip() for l in res.splitlines()
                         if l.strip().startswith("- ")])


def parse_hub() -> dict:
    text = read_text("hub.md")
    named = slice_between(text, "## Named hub items", "## Group G1")
    named_rows = [row for row in table_rows(named) if len(row) >= 4][1:]
    groups = []
    for m in re.finditer(r"## (Group G\d\. [^\n]+)\n(.*?)(?=\n## |\Z)", text, re.S):
        rows = [row for row in table_rows(m.group(2)) if len(row) >= 4][1:]
        groups.append(dict(title=m.group(1).strip(), rows=rows))
    numbers = slice_between(text, "## The hub table in numbers", None)
    return dict(named=named_rows, groups=groups,
                numbers=[l[2:].strip() for l in numbers.splitlines()
                         if l.strip().startswith("- ")])


def parse_lean() -> dict:
    text = read_text("lean-coverage.md")
    decl = slice_between(text, "## Existing declarations", "## Coverage")
    coverage = slice_between(text, "## Coverage of the register", "## Counts")
    counts = slice_between(text, "## Counts", "## Next step")
    nxt = slice_between(text, "## Next step", None)
    cov_rows = [row for row in table_rows(coverage) if len(row) >= 4][1:]
    return dict(declarations=[l[2:].strip() for l in decl.splitlines()
                              if l.strip().startswith("- ")],
                coverage=cov_rows,
                counts=[l[2:].strip() for l in counts.splitlines()
                        if l.strip().startswith("- ")],
                next_step=" ".join(l.strip() for l in nxt.splitlines()
                                   if l.strip() and not l.strip().startswith("#")))


def parse_strategy() -> dict:
    text = read_text("special-algebras-strategy.md")
    top = slice_between(text, "start with these algebras and families:", "## Order of attack")
    first = slice_between(text, "## The first candidate", None)
    return dict(families=[l[2:].strip() for l in top.splitlines()
                          if l.strip().startswith("- ")],
                first_candidate=" ".join(l.strip() for l in first.splitlines()
                                         if l.strip() and not l.strip().startswith("#")))


def load_axiom_path() -> dict:
    data = json.loads((DATA / "axiom-path.json").read_text(encoding="utf-8"))
    nodes = data["nodes"]
    from collections import Counter
    kinds = Counter(n.get("kind") for n in nodes)
    statuses = Counter(n.get("status") for n in nodes)
    checked = sum(1 for n in nodes
                  if n.get("kind") in ("conjecture", "theorem", "proposition", "lemma",
                                       "corollary") and n.get("lean"))
    conjecture_total = sum(1 for n in nodes if n.get("kind") == "conjecture")
    return dict(total=len(nodes), kinds=dict(kinds), statuses=dict(statuses),
                checked=checked, conjecture_total=conjecture_total)


def load_sources() -> list[dict]:
    with (DATA / "sources.tsv").open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_citation_network() -> dict:
    with (DATA / "citation-network.tsv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    cites = [r for r in rows if r["role"] == "cites-bresar"]
    cited = [r for r in rows if r["role"] == "cited-by-bresar"]
    return dict(cites=cites, cited=cited)


def load_author_graph() -> dict:
    with (DATA / "author-graph-nodes.tsv").open(encoding="utf-8", newline="") as handle:
        nodes = list(csv.DictReader(handle, delimiter="\t"))
    with (DATA / "author-graph-edges.tsv").open(encoding="utf-8", newline="") as handle:
        edges = list(csv.DictReader(handle, delimiter="\t"))
    from collections import Counter
    rel = Counter(e["relation"] for e in edges)
    return dict(nodes=len(nodes), edges=len(edges), relations=dict(rel))


def load_bibliography_count() -> int:
    with (DATA / "bibliography.tsv").open(encoding="utf-8", newline="") as handle:
        return sum(1 for _ in csv.DictReader(handle, delimiter="\t"))


TIMELINE = [
    ("1684", "Leibniz: the product rule",
     "The product rule for differentiation appears in Leibniz 1684, p. 467."),
    ("1937", "Jacobson: derivations on an abstract algebra",
     "The definition of a derivation on an abstract algebra appears in Jacobson 1937, p. 206."),
    ("1957", "Herstein: Jordan derivations of prime rings",
     "Herstein 1957 proves that every Jordan derivation of a prime ring of "
     "characteristic not 2 is a derivation (p. 1104)."),
    ("1964", "Martindale: Lie derivations of primitive rings",
     "Martindale 1964 classifies the Lie derivations of primitive rings with a "
     "nontrivial idempotent (p. 183)."),
    ("1988", "Brešar: Jordan derivations on semiprime rings",
     "Brešar 1988 extends Herstein's theorem to semiprime rings (p. 1003)."),
    ("1990", "Kadison: local derivations",
     "Kadison 1990 introduces local derivations (p. 494); Brešar and Šemrl 1993 "
     "study local automorphisms and local derivations (p. 483)."),
    ("1991", "Brešar: the distance of a product of two derivations",
     "Brešar 1991 extends Posner's theorem to $C^*$-algebras and proves the "
     "$1/6$ bound for the composition of two derivations (p. 92)."),
    ("1993", "Brešar: commuting traces and the $S_4$ hypothesis",
     "Brešar 1993 classifies commuting traces of biadditive mappings and "
     "extends the Lie derivation classification to prime rings that do not "
     "satisfy $S_4$ (p. 528)."),
    ("2001–2002", "Herstein's Lie map conjectures solved",
     "Beidar, Brešar, Chebotar and Martindale solve Herstein's Lie map "
     "conjectures in three papers (2001, 2001, 2002)."),
    ("2002", "Brešar and Villena: the noncommutative Singer–Wermer conjecture",
     "Brešar and Villena 2002 state the noncommutative form of the "
     "Singer–Wermer conjecture without a continuity assumption (p. 710) and "
     "prove it equivalent to a statement about invertible values (Theorem 5.2, "
     "pp. 719–720)."),
    ("2007", "Functional Identities (book)",
     "Brešar, Chebotar and Martindale, Functional Identities, Birkhäuser, 2007."),
    ("2009", "Zero product determined algebras",
     "Brešar, Grašič and Sánchez Ortega define zero product determined "
     "algebras and prove the matrix algebra results (p. 1486, p. 1492)."),
    ("2016", "Finite-dimensional zpd algebras are generated by idempotents",
     "Brešar 2016 proves that a finite-dimensional unital algebra is zero "
     "product determined if and only if it is generated by idempotents "
     "(p. 130)."),
    ("2021", "Zero Product Determined Algebras (monograph)",
     "Brešar's monograph Zero Product Determined Algebras, Birkhäuser/Springer, 2021."),
    ("2023", "Functional identities and their applications (survey)",
     "Brešar's survey, Bulletin of Mathematical Sciences 13 (2023), 2330002."),
    ("2024", "f-zpd algebras and a multilinear Nullstellensatz",
     "Bajuk, Brešar, Fagundes and Ioppolo introduce $f$-zpd algebras and prove "
     "a multilinear Nullstellensatz (p. 618)."),
    ("2025–2026", "Recent answers to questions of the register",
     "Bajo et al. 2025 answer the symmetric biderivation question for "
     "finite-dimensional perfect Lie algebras; Nam 2026 removes the surjectivity "
     "hypothesis of Brešar and Zelmanov; Jia and Xiao 2026 prove the "
     "finite-dimensional zJpd converse; Gogić et al. 2026 and Aznay et al. 2026 "
     "give partial answers to Kaplansky's question."),
    ("2026-12-28", "The program starts",
     "The question register is built from Brešar's papers and the books: "
     "25 questions and 22 hub items, with SD-01 to SD-12 settled."),
    ("2026-12-29", "Hub, strategy and author graph",
     "The related-author hub, the special-algebra strategy and the full author "
     "graph (1,100 authors and 1,308 edges) are added. The Open Math OS project "
     "opens with three Ultramath chats."),
]

PHASE_LOG = [
    ("2026-12-28", "Phase 0",
     "The ledger skeleton. The register and the literature search start."),
    ("2026-12-28", "Phase 1",
     "Brešar's homepage parsed (183 papers and 6 books); 64 papers matched to "
     "local text and 30 read for open-problem wording; 58 sources; the "
     "papergraph citation network; the register of 25 questions, 22 hub items "
     "and SD-01 to SD-12."),
    ("2026-12-29", "Phase 1b",
     "The related-author hub page: 22 questions in six groups."),
    ("2026-12-29", "Phase 1c",
     "The special-algebra proof strategy. The full author graph: 1,100 "
     "canonical authors and 1,308 edges."),
    ("2026-12-29", "Phase 1d",
     "The program starts on Open Math OS: the standard files, the sources, "
     "the books and three Ultramath chats."),
]
