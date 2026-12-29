# Site development guide

This guide covers the static site generator and the axiom-path debugger.
Run commands from the repository root.

## Build and test

Rebuild the data copy, the axiom-path debugger, the page and the README:

```bash
bash tools/update_site.sh
```

The individual steps:

```bash
python3 -I tools/sync_data.py        # copy the ledger data into data/
python3 -I tools/axiom-path.py build data
mv data/axiom-path.html docs/axiom-path.html
python3 -I tools/make_site.py        # rebuild docs/index.html
python3 -I tools/make_readme.py      # rebuild README.md
node tools/check-page-layout.mjs docs/index.html
```

`make_site.py` renders every formula with the vendored KaTeX
(`tools/vendor/katex.min.js`, node) and fails on a KaTeX error. The layout
checker opens the page in headless Chrome at widths 1280, 900, 640 and 390 px
and fails when the document scrolls sideways.

To rebuild, commit and push in one step:

```bash
bash tools/update_site.sh --push
```

## Sources of the content

- `data/conjectures.md` — the register: Part A (BD-01 to BD-25), Part B
  (R-01 to R-22), Part C (SD-01 to SD-12).
- `data/hub.md` — the related-author hub, by author and by theme.
- `data/big-picture.md` — the objects and the main known results.
- `data/special-algebras-strategy.md` — the special-algebra family list and the
  first candidate.
- `data/lean-coverage.md` — the Lean declarations that exist and the gaps.
- `data/axiom-path.json` — the node graph from the axioms to the conjectures;
  `tools/axiom-path.py build data` writes the debugger `docs/axiom-path.html`.
- `data/sources.tsv` — the numbered reference list.
- `data/citation-network.tsv`, `data/author-graph-nodes.tsv`,
  `data/author-graph-edges.tsv`, `data/bresar-bibliography.tsv` — the search data.

`sync_data.py` copies the ledger files into `data/` and builds
`data/sources.tsv` from the source keys and the reference titles. The public
files carry no local machine paths.

## Generator modules

- `tools/site_data.py` — content constants and parsers for the data files.
- `tools/site_render.py` — inline text, KaTeX and table rendering.
- `tools/site_assets.py` — the page CSS and the theme script.
- `tools/make_site.py` — builds `docs/index.html`, `robots.txt` and `sitemap.xml`.
- `tools/make_readme.py` — builds `README.md` from the same data.
- `tools/sync_data.py` — copies the ledger data and builds `data/sources.tsv`.
- `tools/axiom-path.py` — builds the interactive axiom-path debugger.
- `tools/check-page-layout.mjs` — the headless-Chrome layout check.
- `tools/vendor/katex.min.js` — vendored KaTeX for the server-side rendering.
