# Vendored browser libraries for the axiom-path page

These files are inlined into the generated `axiom-path.html` by
`tools/scripts/axiom-path.py`, so the page makes no network requests and works
from `file://` and from GitHub Pages.  Versions are pinned to the releases
listed below; each keeps its upstream licence file in this directory.

| File | Package | Version | Licence | Upstream |
|---|---|---|---|---|
| `cytoscape.min.js` | cytoscape | 3.34.5 | MIT | https://github.com/cytoscape/cytoscape.js |
| `dagre.min.js` | dagre | 0.8.5 | MIT | https://github.com/dagrejs/dagre |
| `cytoscape-dagre.min.js` | cytoscape-dagre | 4.1.0 | MIT | https://github.com/cytoscape/cytoscape.js-dagre |
| `layout-base.js` | layout-base | 2.0.1 | MIT | https://github.com/iVis-at-Bilkent/layout-base |
| `cose-base.js` | cose-base | 2.2.0 | MIT | https://github.com/iVis-at-Bilkent/cose-base |
| `cytoscape-fcose.js` | cytoscape-fcose | 2.2.0 | MIT | https://github.com/iVis-at-Bilkent/cytoscape.js-fcose |
| `node-html-label.min.js` | cytoscape-node-html-label | 1.2.2 | MIT | https://github.com/kaluginserg/cytoscape-node-html-label |
| `katex.min.js`, `katex.min.css`, `katex-fonts/*.woff2` | KaTeX | 0.19.1 | MIT | https://github.com/KaTeX/KaTeX |

The KaTeX stylesheet's `fonts/*.woff2` URLs are replaced by base64 data URIs
when the page is built; the woff2 files here are the source for that inlining.

Load order (set in `LIBS` in `axiom-path.py`): layout-base, cose-base,
cytoscape, dagre, cytoscape-dagre, cytoscape-fcose, node-html-label, katex.
`cytoscape-dagre`, `cytoscape-fcose` and `node-html-label` register themselves
on `window.cytoscape`; `cytoscape-fcose` reads `coseBase`, which reads
`layoutBase`.
