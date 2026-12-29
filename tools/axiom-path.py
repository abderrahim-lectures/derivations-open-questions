#!/usr/bin/env python3
"""Axiom-path debugger: from the axioms, through the results, to the conjectures.

Owner directive 2026-12-20: "go deep into axioms then build/check them until you
reach the conjecture ... we will trace down like debugging maths ... record the
path from axioms to results to conjectures using a graph (html/js) and lean,
include references ... keep both [debugger and graph] for visualization".

Input: ledger/projects/<slug>/axiom-path.json (or a path to a JSON file):
  {
    "project": "wilf-conjecture",
    "title": "...",
    "repo_url": "https://github.com/<owner>/<repo>",        (optional)
    "lean_path_map": {"lean/": "lean-omm/"},                 (optional)
    "nodes": [
      {"id": "def_semigroup", "kind": "definition", "name": "Numerical semigroup",
       "statement": "S = N a_i ...", "lean": "lean/Basic.lean:IsNumericalSemigroup",
       "status": "checked", "depends_on": ["ax_nat"], "refs": []},
      {"id": "thm_C", "kind": "theorem", "name": "Conjecture 4.2 for (k,0,0)",
       "statement": "...", "lean": "lean-check/hilbert.lean", "status": "proved",
       "depends_on": ["lem_three", "prop45"], "refs": ["Eliahou2018"]},
      {"id": "ref_Eliahou2018", "kind": "reference", "key": "Eliahou2018",
       "title": "...", "source": "/path/to/file.pdf", "status": "read"},
      {"id": "conj42", "kind": "conjecture", "name": "Conjecture 4.2",
       "statement": "...", "lean": null, "status": "open",
       "depends_on": ["def_W0"], "refs": ["EliahouFromentin2019"]}
    ]
  }
Kinds: axiom, definition, lemma, proposition, theorem, corollary, example,
conjecture, reference.  Statuses: proved, checked, cited, open, refuted, missing.
A result node whose status is proved or checked must name its Lean check in
"lean"; a missing node must say what is missing in "task".

Commands:
  axiom-path.py check <json-or-project-dir>   validate; exit 1 on findings
  axiom-path.py build <json-or-project-dir>   write <name>.html next to the JSON
  axiom-path.py status <json-or-project-dir>  print the counts and the missing list
  axiom-path.py clean <json>                  rewrite the JSON with sources reduced
                                              to file names and chat ids removed

The HTML is self-contained (inline CSS and JS, no network requests): the
template (axiom-path-app.html), the app script (axiom-path-app.js) and the
pinned libraries in axiom-path-vendor/ (Cytoscape.js with dagre and fcose
layouts, node-html-label, KaTeX with its woff2 fonts) are inlined.  It offers
a search bar and facet filters (kind, status, has Lean, reference), results, a graph view (zoom, pan, layouts, minimap, neighbor focus, citation
edges linked to references) and a step-through Debugger view.  Mathematics is
typeset with KaTeX.  Lean is shown uniformly as a reference string
(`file.lean:declaration`), linked to the repository when the file is there.
"""
from __future__ import annotations

import base64
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
VENDOR = HERE / "axiom-path-vendor"
TEMPLATE = HERE / "axiom-path-app.html"
APP_JS = HERE / "axiom-path-app.js"

KINDS = ["axiom", "definition", "lemma", "proposition", "theorem", "corollary",
         "example", "conjecture", "reference"]
RESULT_KINDS = {"lemma", "proposition", "theorem", "corollary"}
STATUSES = ["proved", "checked", "cited", "open", "refuted", "missing"]

# Order matters: layout-base -> cose-base -> fcose, then cytoscape, then the
# extensions that register themselves on window.cytoscape, then KaTeX.
LIBS = ["layout-base.js", "cose-base.js", "cytoscape.min.js", "dagre.min.js",
        "cytoscape-dagre.min.js", "cytoscape-fcose.js", "node-html-label.min.js",
        "katex.min.js"]

CHAT_RE = re.compile(r"OMM chat-[0-9a-f]{6,};?\s*|chat-[0-9a-f]{6,}")
FONT_FACE_RE = re.compile(r"@font-face\{[^}]*\}")
SRC_RE = re.compile(r'src:[^;}]+;?')
WOFF2_RE = re.compile(r"url\(fonts/([^)]+\.woff2)\)")


def load(arg: str):
    p = Path(arg)
    if p.is_dir():
        p = p / "axiom-path.json"
    if not p.is_file():
        print(f"axiom-path: no file {p}", file=sys.stderr)
        sys.exit(2)
    try:
        d = json.loads(p.read_text(encoding="utf-8"))
    except json.JSONDecodeError as e:
        print(f"axiom-path: {p}: invalid JSON: {e}", file=sys.stderr)
        sys.exit(2)
    return p, d


def validate(d) -> list[str]:
    errs: list[str] = []
    if not isinstance(d, dict) or not isinstance(d.get("nodes"), list):
        return ["top level needs an object with a 'nodes' list"]
    nodes = d["nodes"]
    ids = {}
    for i, n in enumerate(nodes):
        if not isinstance(n, dict):
            errs.append(f"node #{i} is not an object")
            continue
        nid = n.get("id")
        if not nid:
            errs.append(f"node #{i} has no id")
            continue
        if nid in ids:
            errs.append(f"duplicate node id {nid}")
        ids[nid] = n
        kind = n.get("kind")
        if kind not in KINDS:
            errs.append(f"{nid}: unknown kind {kind!r} (use one of {', '.join(KINDS)})")
        st = n.get("status")
        if st not in STATUSES:
            errs.append(f"{nid}: unknown status {st!r} (use one of {', '.join(STATUSES)})")
        if kind == "axiom":
            lv = n.get("lean") or ""
            if not lv:
                errs.append(f"{nid}: an axiom node must name a Mathlib/TauCeti declaration in 'lean' (use the base, do not rewrite it)")
            elif not re.search(r"Mathlib|TauCeti|Init|Std", lv):
                errs.append(f"{nid}: axiom node names {lv!r}; the axiom level is Mathlib/TauCeti, not a rewritten definition")
        if kind == "reference":
            if not n.get("key"):
                errs.append(f"{nid}: reference node needs a 'key'")
            if not n.get("title"):
                errs.append(f"{nid}: reference node needs a 'title'")
            if not n.get("source") and not n.get("unverified"):
                errs.append(f"{nid}: reference needs 'source' (a file that opens) or 'unverified': true")
        else:
            if not n.get("name"):
                errs.append(f"{nid}: needs a 'name'")
            if not n.get("statement"):
                errs.append(f"{nid}: needs a 'statement'")
        if kind in RESULT_KINDS and st == "checked" and not n.get("lean"):
            errs.append(f"{nid}: a {kind} with status checked must name its Lean check in 'lean'")
        if kind in RESULT_KINDS and st == "cited" and not (n.get("refs") or []):
            errs.append(f"{nid}: a {kind} with status cited must name its source in 'refs'")
        if st == "missing" and not n.get("task"):
            errs.append(f"{nid}: status missing needs 'task' (what is missing)")
    refkeys = {n.get("key"): n.get("id") for n in nodes
               if isinstance(n, dict) and n.get("kind") == "reference"}
    for n in nodes:
        if not isinstance(n, dict) or not n.get("id"):
            continue
        nid = n["id"]
        for dep in n.get("depends_on", []) or []:
            if dep not in ids:
                errs.append(f"{nid}: depends_on unknown node {dep!r}")
            elif dep == nid:
                errs.append(f"{nid}: depends on itself")
        for r in n.get("refs", []) or []:
            if r not in refkeys and r not in ids:
                errs.append(f"{nid}: cites {r!r}, which has no reference node (key {r!r})")
    # cycle detection on depends_on
    state: dict[str, int] = {}

    def dfs(u: str, stack: list[str]):
        state[u] = 1
        for v in ids.get(u, {}).get("depends_on", []) or []:
            if v not in ids:
                continue
            if state.get(v) == 1:
                errs.append("cycle in depends_on: " + " -> ".join(stack + [u, v]))
            elif state.get(v) is None:
                dfs(v, stack + [u])
        state[u] = 2

    for nid in ids:
        if state.get(nid) is None:
            dfs(nid, [])
    return errs


def topo(d) -> list[dict]:
    nodes = {n["id"]: n for n in d["nodes"]}
    seen, out = set(), []

    def visit(u, stack):
        if u in seen or u in stack:
            return
        stack.add(u)
        for v in nodes[u].get("depends_on", []) or []:
            if v in nodes and nodes[v].get("kind") != "reference":
                visit(v, stack)
        stack.discard(u)
        seen.add(u)
        out.append(nodes[u])

    for n in d["nodes"]:
        if n.get("kind") != "reference":
            visit(n["id"], set())
    return out


def summary(d) -> str:
    nodes = d["nodes"]
    by_kind, by_status = {}, {}
    for n in nodes:
        by_kind[n.get("kind", "?")] = by_kind.get(n.get("kind", "?"), 0) + 1
        by_status[n.get("status", "?")] = by_status.get(n.get("status", "?"), 0) + 1
    missing = [n for n in nodes if n.get("status") == "missing"]
    lines = [f"project: {d.get('project', '?')} — {len(nodes)} nodes",
             "kinds: " + ", ".join(f"{k}={by_kind[k]}" for k in KINDS if k in by_kind),
             "status: " + ", ".join(f"{s}={by_status[s]}" for s in STATUSES if s in by_status)]
    res = [n for n in nodes if n.get("kind") in RESULT_KINDS | {"conjecture"}]
    withlean = [n for n in res if n.get("lean")]
    lines.append(f"results/conjectures naming a Lean check: {len(withlean)}/{len(res)}")
    for n in missing:
        lines.append(f"MISSING {n['id']}: {n.get('task', '')}")
    return "\n".join(lines)


def sanitize_text(s: str) -> str:
    return CHAT_RE.sub("", s)


def public_source(src: str) -> str:
    """A reference source reduced to its file name (no local absolute paths)."""
    if not src:
        return src
    if re.match(r"^[a-z]+://", src):
        return src
    return Path(src).name


def sanitize(d, base: Path | None = None) -> dict:
    """Copy of the path safe to publish: file names only, no chat ids, no
    embedded Lean code, and repository links for Lean files found under base."""
    out = json.loads(json.dumps(d))
    repo = (out.get("repo_url") or "").rstrip("/")
    pmap = out.get("lean_path_map") or {}
    for node in out.get("nodes", []):
        node.pop("lean_code", None)
        for k, v in list(node.items()):
            if isinstance(v, str):
                node[k] = sanitize_text(v)
        if node.get("source"):
            node["source"] = public_source(node["source"])
        lv = node.get("lean")
        if lv and repo and base is not None:
            rel = lv.split(":", 1)[0]
            if rel.endswith(".lean") and not rel.startswith(("Mathlib", "TauCeti")):
                candidates = []
                for pre, rep in pmap.items():
                    if rel.startswith(pre):
                        candidates.append(rep + rel[len(pre):])
                candidates.append(rel)
                for cand in candidates:
                    if (base / cand).is_file():
                        node["lean_url"] = f"{repo}/blob/main/{cand}"
                        break
    return out


def katex_css() -> str:
    css = (VENDOR / "katex.min.css").read_text(encoding="utf-8")

    def repl_block(m):
        block = m.group(0)
        w = WOFF2_RE.search(block)
        if not w:
            return block
        f = VENDOR / "katex-fonts" / w.group(1)
        if not f.is_file():
            return block
        data = base64.b64encode(f.read_bytes()).decode("ascii")
        return SRC_RE.sub(f'src:url(data:font/woff2;base64,{data}) format("woff2");', block, count=1)

    return FONT_FACE_RE.sub(repl_block, css)


def libs_js() -> str:
    parts = []
    for name in LIBS:
        p = VENDOR / name
        if not p.is_file():
            raise SystemExit(f"axiom-path: missing vendor file {p}")
        parts.append(p.read_text(encoding="utf-8"))
    js = "\n;\n".join(parts)
    return js.replace("</script", "<\\/script")


def script_safe(s: str) -> str:
    return s.replace("</script", "<\\/script")


def build(p: Path, d):
    base = p.parent
    clean = sanitize(d, base)
    title = clean.get("title") or clean.get("project") or p.stem
    html = TEMPLATE.read_text(encoding="utf-8")
    subs = {
        "__PROJECT__": str(clean.get("project", p.stem)),
        "__TITLE__": str(title).replace("<", "&lt;").replace(">", "&gt;"),
        "__REPO_URL__": clean.get("repo_url") or "#",
        "__KATEX_CSS__": katex_css(),
        "__LIBS__": libs_js(),
        "__DATA__": script_safe(json.dumps(clean, ensure_ascii=False)),
        "__APP__": APP_JS.read_text(encoding="utf-8"),
    }
    for k, v in subs.items():
        html = html.replace(k, v)
    out = p.with_suffix(".html")
    out.write_text(html, encoding="utf-8")
    nlinks = sum(1 for n in clean.get("nodes", []) if n.get("lean_url"))
    print(f"lean links attached to {nlinks} node(s)")
    print(f"wrote {out} ({out.stat().st_size / 1024:.0f} KB)")
    return out


def main() -> int:
    if len(sys.argv) != 3 or sys.argv[1] not in ("check", "build", "status", "clean"):
        print(__doc__.split("Commands:")[1].split("The HTML")[0].strip(), file=sys.stderr)
        return 2
    cmd, arg = sys.argv[1], sys.argv[2]
    p, d = load(arg)
    if cmd == "clean":
        c = sanitize(d, p.parent)
        p.write_text(json.dumps(c, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
        print(f"cleaned {p}")
        return 0
    errs = validate(d)
    if errs:
        for e in errs:
            print(f"axiom-path: {e}")
        return 1
    if cmd == "check":
        print(summary(d))
        print("ok: the path is acyclic and every node has its Lean check or its missing task")
        return 0
    if cmd == "status":
        print(summary(d))
        return 0
    build(p, d)
    print(summary(d))
    return 0


if __name__ == "__main__":
    sys.exit(main())
