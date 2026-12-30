#!/usr/bin/env python3
"""Build the derivations-open-questions program site. Run with python3 -I tools/make_site.py."""
from __future__ import annotations

import html
import json
import sys
from collections import Counter
from datetime import date
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import site_data as D
from site_assets import CSS, THEME_JS
from site_render import (check_katex_output, collect_math, esc, md_text,
                         plain_text, render_all, render_mixed, table)

REPO = D.REPO
DOCS = REPO / "docs"

EXTRA_CSS = """
.badge.partly{color:var(--warn)}
.res-heading.partly .res-dot{background:var(--warn)}
.res-list.partly li::marker{color:var(--warn)}
"""


def schema_json(counts: dict, reg: dict) -> str:
    base = D.SITE_URL
    items = reg["bd"] + reg["r"]
    item_list = [
        {"@type": "ListItem", "position": i,
         "url": f"{base}#{item['id']}",
         "name": f"{item['id']}: {plain_text(item['question'])}"}
        for i, item in enumerate(items, 1)
    ]
    data = {
        "@context": "https://schema.org",
        "@graph": [
            {"@type": "WebSite", "@id": base + "#website", "url": base,
             "name": D.TITLE, "description": D.META_DESC,
             "author": {"@id": base + "#person"}},
            {"@type": "Person", "@id": base + "#person", "name": D.AUTHORS,
             "url": base,
             "sameAs": [D.ORCID, "https://github.com/abderrahim-lectures"],
             "affiliation": [
                 {"@type": "CollegeOrUniversity",
                  "name": "Faculty of Sciences, Mohammed V University in Rabat"},
                 {"@type": "CollegeOrUniversity",
                  "name": "Faculty of Educational Sciences, Mohammed V University in Rabat"}]},
            {"@type": "CollectionPage", "@id": base + "#page", "url": base,
             "name": D.TITLE, "description": D.META_DESC,
             "isPartOf": {"@id": base + "#website"},
             "about": {"@type": "Thing", "name": "Derivations"},
             "mainEntity": {"@type": "ItemList", "numberOfItems": len(item_list),
                            "itemListElement": item_list}},
        ],
    }
    return json.dumps(data, ensure_ascii=False).replace("</", "<\\/")


def head_html(schema: str = "") -> str:
    ld = (f'\n<script type="application/ld+json">{schema}</script>'
          if schema else "")
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="color-scheme" content="dark light">
<meta name="theme-color" content="#080c0a">
<title>{esc(D.TITLE)}</title>
<meta name="description" content="{esc(D.META_DESC)}">
<meta name="author" content="{esc(D.AUTHORS)}">
<meta name="keywords" content="{esc(D.KEYWORDS)}">
<meta name="robots" content="index,follow">
<link rel="canonical" href="{esc(D.SITE_URL)}">
<meta property="og:title" content="{esc(D.TITLE)}">
<meta property="og:description" content="{esc(D.META_DESC)}">
<meta property="og:type" content="website">
<meta property="og:url" content="{esc(D.SITE_URL)}">
<meta property="og:site_name" content="Derivations: open questions and conjectures">
<meta property="og:image" content="{esc(D.SITE_URL)}assets/og-image.png">
<meta property="og:image:width" content="1200">
<meta property="og:image:height" content="630">
<meta name="twitter:card" content="summary_large_image">
<meta name="twitter:title" content="{esc(D.TITLE)}">
<meta name="twitter:description" content="{esc(D.META_DESC)}">
<meta name="twitter:image" content="{esc(D.SITE_URL)}assets/og-image.png">
<link rel="stylesheet" href="assets/katex/katex.min.css">
<style>
{CSS}
{EXTRA_CSS}
</style>{ld}
</head>
<body>
"""


def nav_html() -> str:
    links = [
        ("#problem", "Problem"), ("#timeline", "Timeline"), ("#results", "Results"),
        ("#conjectures", "By author"), ("#progress", "Progress"),
        ("#axiom-path", "Axiom path"), ("#lean", "Lean"), ("#references", "References"),
    ]
    nav = "".join(f'<a href="{href}">{label}</a>' for href, label in links)
    return f"""<nav><div class="wrap">
  <a class="brand" href="#top"><span class="prompt">❯</span> derivations <span class="brand-dim">/ open questions</span></a>
  <div class="navlinks">
    {nav}
    <button class="theme-toggle" id="theme-toggle" type="button" aria-label="Switch to light theme">light</button>
    <a class="gh" href="{esc(D.GITHUB)}" target="_blank" rel="noopener">GitHub</a>
  </div>
</div></nav>
"""


def hero_html(counts: dict) -> str:
    return f"""<header class="hero" id="top"><div class="wrap">
  <span class="eyebrow">Research program · 2026</span>
  <h1>{esc(D.TITLE)}</h1>
  <p class="sub">{esc(D.SUBTITLE)}</p>
  <div class="authors">{esc(D.AUTHORS)} <span>· {esc(D.AFFILIATION)}</span></div>
  <div class="hero-actions">
    <a class="btn primary" href="#results">Question register</a>
    <a class="btn" href="#conjectures">Related-author hub</a>
    <a class="btn" href="{esc(D.GITHUB)}" target="_blank" rel="noopener">Source on GitHub</a>
  </div>
  <ul class="status-list">
    <li><strong>{counts["bd"] + counts["r"]} questions and conjectures</strong> (BD-01 to BD-{counts["bd"] + counts["r"]:02d}).</li>
    <li><strong>{counts["sd"]} questions settled in the literature</strong> (SD-01 to SD-{counts["sd"]:02d}).</li>
    <li><strong>{counts["graph_nodes"]:,} authors and {counts["graph_edges"]:,} edges</strong> in the citation graph.</li>
  </ul>
</div></header>
"""


def section(sec_id: str, title: str, sub: str, body: str) -> str:
    sub_html = f'\n  <p class="sec-sub">{sub}</p>' if sub else ""
    return (f'\n<section id="{sec_id}"><div class="wrap">\n'
            f'  <h2>{esc(title)}</h2>{sub_html}\n{body}\n</div></section>\n')


def bullets(items: list[str], cache: dict, cls: str = "bullet-list") -> str:
    lis = "".join(f"<li>{render_mixed(item, cache)}</li>" for item in items)
    return f'<ul class="{cls}">{lis}</ul>'


def register_item(item: dict, cache: dict, notes: dict) -> str:
    note = notes.get(item["id"])
    note_html = f' <span class="conc-ours">{render_mixed(note, cache)}</span>' if note else ""
    return (f'<li id="{esc(item["id"])}"><strong class="res-lead">{esc(item["id"])}</strong> '
            f'<span class="badge {item["cls"]}">{render_mixed(item["state"], cache)}</span> '
            f'{render_mixed(item["question"], cache)} '
            f'<span class="conc-who">Source: {render_mixed(item["source"].rstrip("."), cache)}.</span> '
            f'<span class="conc-ours">Needed: {render_mixed(item["needed"], cache)}</span>'
            f'{note_html}</li>')


def board(cls: str, label: str, items: list[str]) -> str:
    return (f'<div class="res-heading {cls}" id="board-{cls}"><span class="res-dot"></span>'
            f'{label}<span class="res-count">{len(items)}</span></div>'
            f'<ul class="res-list {cls}">' + "".join(items) + "</ul>")


def jump(entries: list[tuple[str, str, int]]) -> str:
    lis = "".join(f'<li><a href="#board-{cls}"><b>{label}</b></a> — {count}</li>'
                  for cls, label, count in entries)
    return f'<ul class="res-jump">{lis}</ul>'


def render_table(rows: list[list[str]], cache: dict, headers: list[str]) -> str:
    body = []
    for row in rows:
        body.append([render_mixed(c, cache) for c in row])
    return table(headers, body)


def build(cache: dict) -> str:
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
    for phrase in (f"{len(bd) + len(r)} sourced questions",
                   f"{len(sources)} references"):
        if phrase not in D.META_DESC:
            raise SystemExit(
                f"make_site: META_DESC is stale: expected '{phrase}' "
                "in tools/site_data.py")
    bd_cls = Counter(i["cls"] for i in bd)
    r_cls = Counter(i["cls"] for i in r)
    counts = dict(bd=len(bd), r=len(r), sd=len(sd),
                  graph_nodes=graph["nodes"], graph_edges=graph["edges"])

    parts = [head_html(schema_json(counts, reg)), nav_html(), hero_html(counts)]

    # Problem and notation
    intro = (
        "This program searches and registers the open questions and conjectures "
        "on derivations and related topics from the research literature: "
        "derivations of rings and algebras, Lie and Jordan derivations, "
        "local and 2-local derivations, biderivations, higher and generalized "
        "derivations, functional identities, $d$-free sets, commuting maps and "
        "zero product determined algebras. The topics follow the books, surveys "
        "and papers cited in the register. Every item carries a located source, "
        "its state and what is needed to close it."
    )
    intro2 = (
        "The deepest live question of the register is the noncommutative "
        "Singer--Wermer conjecture (BD-01): every (possibly discontinuous) "
        "derivation of a Banach algebra leaves every primitive ideal invariant. "
        "The register is the record of the program: "
        f"{len(bd) + len(r)} questions and conjectures (BD-01 to BD-{len(bd) + len(r):02d}), and "
        f"{len(sd)} questions that later work settles (SD-01 to SD-{len(sd):02d})."
    )
    problem_body = (
        f'<div class="prose"><p>{render_mixed(intro, cache)}</p>'
        f'<p>{render_mixed(intro2, cache)}</p></div>'
        '<h3>The objects</h3>'
        + bullets(big["objects"], cache)
        + '<h3>Main known results</h3>'
        + bullets(big["results"], cache)
    )
    parts.append(section("problem", "The problem and notation",
                         "The scope, the objects and the symbols used throughout the program.",
                         problem_body))

    # Timeline
    tl = []
    for date, title, text in D.TIMELINE:
        tl.append(f'<li><div class="tl-head"><span class="tl-date">{esc(date)}</span>'
                  f'<span class="tl-title">{render_mixed(title, cache)}</span></div>'
                  f'<div class="tl-text">{render_mixed(text, cache)}</div></li>')
    parts.append(section("timeline", "Timeline of discoveries",
                         "The papers and events behind the register, in order.",
                         '<ul class="timeline">' + "".join(tl) + "</ul>"))

    # Results: the register in simple terms
    settled_reg = [i for i in bd + r if i["cls"] == "settled"]
    refuted_reg = [i for i in bd + r if i["cls"] == "refuted"]
    partly_reg = [i for i in bd + r if i["cls"] == "partly"]
    open_reg = [i for i in bd + r if i["cls"] == "open"]
    sd_items = [
        f'<li id="{esc(s["id"])}"><strong class="res-lead">{esc(s["id"])}. '
        f'{render_mixed(s["lead"], cache)}</strong> {render_mixed(s["body"], cache)}</li>'
        for s in sd
    ]
    res_intro = (
        "The program is a search program: its current result is the question "
        "register. No new theorem is proved yet. The boards below list every "
        "register item by its state. Each item gives the question, its located "
        "source and what is needed to close it. The SD list holds the questions "
        "that later work settles, with the paper that settles each one."
    )
    res_body = (
        f'<div class="prose"><p>{render_mixed(res_intro, cache)}</p></div>'
        + jump([("proved", "Settled in the literature", len(sd) + len(settled_reg)),
                ("refuted", "Refuted", len(refuted_reg)),
                ("partly", "Partly settled", len(partly_reg)),
                ("open", "Still open", len(open_reg))])
        + board("proved", "Settled in the literature", sd_items
                + [register_item(i, cache, reg["notes"]) for i in settled_reg])
        + board("refuted", "Refuted",
                [register_item(i, cache, reg["notes"]) for i in refuted_reg])
        + board("partly", "Partly settled",
                [register_item(i, cache, reg["notes"]) for i in partly_reg])
        + board("open", "Still open",
                [register_item(i, cache, reg["notes"]) for i in open_reg])
        + '<h3>Conflicts and checks</h3>'
        + bullets(reg["conflicts"], cache)
    )
    # jump() uses (cls, label, count); board() ids use the class name.
    parts.append(section("results", "Results in simple terms",
                         "What the search has established so far: the question "
                         "register of the program, in plain words.",
                         res_body))

    # Questions and conjectures by author (hub)
    named = render_table(hub["named"], cache, ["Author", "Question", "Hub item", "State"])
    group_blocks = []
    for g in hub["groups"]:
        group_blocks.append(f'<h3>{render_mixed(g["title"], cache)}</h3>'
                            + render_table(g["rows"], cache, ["ID", "Author", "Question", "State"]))
    hub_body = (
        '<div class="prose"><p>'
        + render_mixed(
            "The questions and conjectures of the authors are kept in one hub. "
            "Fifteen come from the open-problem list of the Handbook of Derivations "
            "of Rings and Algebras; seven come from the Consensus search of "
            "2026-12-28; six come from the papers of Benkovič and Khrypchenko. "
            "The hub groups 28 items of the register (BD-69 to BD-96) by theme and "
            "names the author of each one.", cache)
        + '</p></div>'
        + '<h3>Named hub items</h3>' + named
        + "".join(group_blocks)
        + '<h3>The hub in numbers</h3>' + bullets(hub["numbers"], cache)
    )
    parts.append(section("conjectures", "Questions and conjectures by author",
                         "The questions of the authors, by author and by theme.",
                         hub_body))

    # Progress
    rel = graph["relations"]
    progress_items = [
        f"<strong>{biblio}</strong> papers and <strong>6</strong> books on Brešar's homepage.",
        "64 papers matched to local text (similarity at least 0.92) and 30 read for "
        "open-problem wording.",
        f"<strong>{len(sources)}</strong> sources in the reference list; 43 mapped library files.",
        "Papergraph database: 167 Brešar records, 2,761 citing edges from 1,381 works "
        "and 1,303 reference edges to 773 references.",
        f"Author graph: <strong>{graph['nodes']:,}</strong> canonical authors and "
        f"<strong>{graph['edges']:,}</strong> edges "
        f"({rel.get('cites-bresar', 0)} cites-bresar, {rel.get('cited-by-bresar', 0)} "
        f"cited-by-bresar, {rel.get('coauthor', 0)} coauthor).",
        f"Citation network: the top 60 citing authors and the top 60 referenced authors.",
        f"Register: {len(bd) + len(r)} BD items and {len(sd)} SD items; "
        f"states: {bd_cls.get('open', 0) + r_cls.get('open', 0)} open, "
        f"{bd_cls.get('partly', 0) + r_cls.get('partly', 0)} partly settled, "
        f"{bd_cls.get('settled', 0) + r_cls.get('settled', 0)} settled in the register, "
        f"{bd_cls.get('refuted', 0) + r_cls.get('refuted', 0)} refuted, "
        f"plus {len(sd)} settled items in the literature.",
        f"Axiom path: {ap['total']} nodes; kinds "
        + ", ".join(f"{k} {v}" for k, v in sorted(ap["kinds"].items())) + "; status "
        + ", ".join(f"{k} {v}" for k, v in sorted(ap["statuses"].items())) + ".",
        f"Lean: {ap['checked']} of {ap['conjecture_total']} results and conjectures "
        f"naming a Lean check.",
    ]
    phase_tl = "".join(
        f'<li><div class="tl-head"><span class="tl-date">{esc(date)}</span>'
        f'<span class="tl-title">{esc(phase)}</span></div>'
        f'<div class="tl-text">{render_mixed(text, cache)}</div></li>'
        for date, phase, text in D.PHASE_LOG)
    progress_body = (
        '<h3>Numbers</h3>'
        '<ul class="progress-list">' + "".join(f"<li>{x}</li>" for x in progress_items) + "</ul>"
        + '<h3>Search log</h3>'
        + '<ul class="progress-list">'
        + "<li>Brešar's homepage: 183 papers and 6 books. The list is parsed into "
          "<code>data/bibliography.tsv</code>.</li>"
        + "<li>Local library and corpus: 9,881 titles in the corpus index; 64 Brešar "
          "papers matched; 30 papers with open-problem wording read with their "
          "printed page numbers.</li>"
        + "<li>Papergraph database: 167 Brešar records; cached edges read directly "
          "(2,761 citing edges from 1,381 works; 1,303 reference edges to 773 "
          "references).</li>"
        + "<li>Consensus: 24 queries (2026-12-28). The key is set, and the hybrid "
          "search returns up to 300 results per query.</li>"
        + "<li>Fetches: five citing papers have no local copy and stay recorded as "
          "leads; the rest of the recent citers are leads in the citation network.</li>"
        + "</ul>"
        + '<h3>Special-algebra proof strategy</h3>'
        + '<div class="prose"><p>' + render_mixed(
            "Owner directive (2026-12-29): when a proof or a disproof of a general "
            "item is stuck, start with these algebras and families:", cache)
        + '</p></div>' + bullets(strategy["families"], cache)
        + '<div class="prose"><p>' + render_mixed(strategy["first_candidate"], cache)
        + '</p></div>'
        + '<h3>Phase log</h3>'
        + '<ul class="timeline">' + phase_tl + "</ul>"
    )
    parts.append(section("progress", "Progress",
                         "What the search has covered, the numbers and the log.",
                         progress_body))

    # Axiom path
    ax_body = (
        '<div class="prose"><p>' + render_mixed(
            "Every definition, result and conjecture of the register has a node "
            "in the axiom path of the program. The path runs from the Mathlib "
            "foundations and eleven definitions to the conjectures.", cache)
        + '</p></div>'
        + '<ul class="progress-list">'
        + f"<li><strong>{ap['total']}</strong> nodes: "
          + ", ".join(f"{k} {v}" for k, v in sorted(ap["kinds"].items())) + ".</li>"
        + "<li>Status: " + ", ".join(f"{k} {v}" for k, v in sorted(ap["statuses"].items()))
        + ".</li>"
        + f"<li>Results and conjectures naming a Lean check: "
          f"{ap['checked']} of {ap['conjecture_total']}.</li>"
        + '</ul>'
        + f'<p><a class="btn primary" href="axiom-path.html">Open the axiom-path debugger</a></p>'
    )
    parts.append(section("axiom-path", "Axiom path",
                         "The graph from the axioms and the definitions to the conjectures.",
                         ax_body))

    # Lean checks
    cov = render_table(lean["coverage"], cache,
                       ["Node", "Statement", "Lean declaration", "Status"])
    lean_body = (
        '<h3>Existing declarations</h3>'
        + bullets(lean["declarations"], cache)
        + '<h3>Coverage of the register</h3>' + cov
        + '<h3>Counts</h3>' + bullets(lean["counts"], cache)
        + f'<p class="sec-sub">{render_mixed(lean["next_step"], cache)}</p>'
    )
    parts.append(section("lean", "Lean checks",
                         "The Lean declarations that exist and the gaps of the register.",
                         lean_body))

    # References
    ref_lis = "".join(
        f'<li class="ref-item" id="ref-{esc(s["key"])}">'
        f'<span class="ref-num">[{esc(s["no"])}]</span> '
        f'<span class="ref-cite">{render_mixed(s["cite"], cache)}</span></li>'
        for s in sources)
    ref_body = '<ol class="refs">' + ref_lis + "</ol>"
    parts.append(section("references", "References",
                         f"{len(sources)} sources of the register, the hub and the axiom path.",
                         ref_body))

    # Cite
    bib = (
        "@misc{AdrabiDerivationsOpenQuestions,\n"
        "  author = {Adrabi, Abderrahim},\n"
        "  title = {Open Questions and Conjectures on Derivations},\n"
        "  year = {2026},\n"
        "  howpublished = {\\url{https://github.com/abderrahim-lectures/derivations-open-questions}}\n"
        "}\n"
    )
    cite_body = (
        '<div class="prose"><p>Please cite the program page; each paper will carry '
        'its own bib entry in its LaTeX source.</p></div>'
        f'<pre class="bib"><code>{esc(bib)}</code></pre>'
    )
    parts.append(section("cite", "Cite this work", "", cite_body))

    footer = (
        '<footer><div class="wrap">'
        f'<span>Supported by Open Math Model (OMM) · team 1337_M4th</span>'
        f'<span><a href="{esc(D.GITHUB)}">github.com/abderrahim-lectures/derivations-open-questions</a></span>'
        '</div></footer>\n'
    )
    tail = f"<script>\n{THEME_JS}\n</script>\n</body>\n</html>\n"
    return "".join(parts) + footer + tail


def main() -> int:
    texts = [D.read_text(name) for name in
             ("conjectures.md", "hub.md", "big-picture.md",
              "special-algebras-strategy.md", "lean-coverage.md")]
    texts += [D.read_text("sources.tsv")]
    texts += [" ".join(t) for t in D.TIMELINE] + [" ".join(p) for p in D.PHASE_LOG]
    formulas = collect_math(texts)
    rendered = render_all(formulas)
    cache = {}
    for (tex, disp), h in zip(formulas, rendered):
        cache.setdefault((tex, disp), h)

    page = build(cache)
    check_katex_output(page, "index.html")
    DOCS.mkdir(exist_ok=True)
    (DOCS / "index.html").write_text(page, encoding="utf-8")
    (DOCS / "robots.txt").write_text(
        "User-agent: *\nAllow: /\nSitemap: " + D.SITE_URL + "sitemap.xml\n",
        encoding="utf-8")
    today = date.today().isoformat()
    (DOCS / "sitemap.xml").write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">'
        f'<url><loc>{D.SITE_URL}</loc><lastmod>{today}</lastmod></url>'
        f'<url><loc>{D.SITE_URL}axiom-path.html</loc><lastmod>{today}</lastmod></url>'
        '</urlset>\n', encoding="utf-8")
    print(f"make_site: wrote {DOCS / 'index.html'} ({len(page):,} bytes, "
          f"{len(formulas)} formulas)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
