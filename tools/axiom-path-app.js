/* Axiom-path app: search, facets, graph (Cytoscape), result list, inspector, debugger. */
(function () {
  "use strict";
  var DATA = window.__AXIOM__ || { nodes: [] };
  var NODES = DATA.nodes || [];
  var RESULT_KINDS = { lemma: 1, proposition: 1, theorem: 1, corollary: 1 };
  var KIND_ORDER = ["axiom", "definition", "lemma", "proposition", "theorem", "corollary", "example", "conjecture", "reference"];
  var STATUS_ORDER = ["proved", "checked", "open", "missing", "refuted", "defined", "cited", "axiom"];
  var PALETTE = {
    light: { ok: ["#1c7c4a", "#e5f3e9"], open: ["#235f9c", "#e8f1fb"], bad: ["#b03a32", "#f9e7e5"], warn: ["#9a6b12", "#f7efdc"], ref: ["#6b4aa0", "#efe8fa"], def: ["#4c5a53", "#e8e4d8"], accent: "#1c7c4a", edge: "#8b948d", cite: "#6b4aa0" },
    dark: { ok: ["#7ee787", "#0d2b18"], open: ["#79c0ff", "#0c2238"], bad: ["#ff7b72", "#3a1514"], warn: ["#e3b341", "#33270d"], ref: ["#d2a8ff", "#2a1b3d"], def: ["#9aa8a0", "#1b2621"], accent: "#7ee787", edge: "#52635a", cite: "#d2a8ff" }
  };
  var THEME = "dark";
  var NARROW_MQ = window.matchMedia ? window.matchMedia("(max-width: 820px)") : null;
  var REDUCED_MOTION = !!(window.matchMedia && window.matchMedia("(prefers-reduced-motion: reduce)").matches);
  function isNarrow() { return !!(NARROW_MQ && NARROW_MQ.matches); }
  function debounce(fn, ms) {
    var t = null;
    return function () { var self = this, a = arguments; clearTimeout(t); t = setTimeout(function () { fn.apply(self, a); }, ms); };
  }
  function syncTopHeight() {
    var tb = document.querySelector(".topbar"), sb = document.getElementById("statsbar");
    var h = (tb ? tb.getBoundingClientRect().height : 0) + (sb ? sb.getBoundingClientRect().height : 0);
    if (h > 0) document.documentElement.style.setProperty("--top-h", Math.round(h) + "px");
  }
  function setFacets(open) {
    var f = document.getElementById("facets"), b = document.getElementById("facetBackdrop"), btn = document.getElementById("facetsBtn");
    if (!f) return;
    f.classList.toggle("open", !!open);
    if (b) b.hidden = !open;
    if (btn) btn.setAttribute("aria-expanded", open ? "true" : "false");
  }
  var byId = {};
  NODES.forEach(function (n) { byId[n.id] = n; });

  /* ---------- text and math ---------- */
  function esc(s) {
    return String(s == null ? "" : s).replace(/[&<>"']/g, function (c) {
      return { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c];
    });
  }
  function katexSafe(s, display) {
    try {
      if (window.katex) return window.katex.renderToString(String(s), { displayMode: !!display, throwOnError: false, strict: "ignore", trust: false });
    } catch (e) { /* fall through to plain text */ }
    return "<code>" + esc(s) + "</code>";
  }
  var MATH_RE = /\$\$([\s\S]+?)\$\$|\$([^$\n]+?)\$|\\\(([\s\S]+?)\\\)|\\\[([\s\S]+?)\\\]/g;
  function renderMath(text) {
    if (text == null) return "";
    text = String(text);
    if (text.indexOf("$") < 0 && text.indexOf("\\(") < 0 && text.indexOf("\\[") < 0) return esc(text);
    var out = "", last = 0, m;
    MATH_RE.lastIndex = 0;
    while ((m = MATH_RE.exec(text))) {
      out += esc(text.slice(last, m.index));
      if (m[1] !== undefined) out += katexSafe(m[1], true);
      else if (m[2] !== undefined) out += katexSafe(m[2], false);
      else if (m[3] !== undefined) out += katexSafe(m[3], false);
      else out += katexSafe(m[4], true);
      last = MATH_RE.lastIndex;
    }
    return out + esc(text.slice(last));
  }

  /* ---------- semantics ---------- */
  function dispStatus(n) {
    if (n.kind === "reference") return "cited";
    if (n.kind === "definition") return "defined";
    if (n.kind === "axiom") return "axiom";
    return n.status || "open";
  }
  function statusClass(s) {
    if (s === "proved" || s === "checked") return "ok";
    if (s === "refuted") return "bad";
    if (s === "missing") return "warn";
    if (s === "cited") return "ref";
    if (s === "open") return "open";
    return "def";
  }
  function statusTitle(n) {
    if (n.kind === "definition" || n.kind === "axiom") return "Lean-checked definition or base declaration; this is not a proved theorem.";
    if (n.kind === "reference") return "A source reference; it is not a proved result.";
    return "";
  }
  function isResult(n) { return !!RESULT_KINDS[n.kind] || n.kind === "conjecture"; }
  function deps(n) { return (n && n.depends_on ? n.depends_on : []).filter(function (d) { return byId[d]; }); }
  var dependents = {};
  NODES.forEach(function (n) { deps(n).forEach(function (d) { (dependents[d] = dependents[d] || []).push(n.id); }); });

  var refByKey = {};
  NODES.forEach(function (n) {
    if (n.kind !== "reference") return;
    if (n.key) refByKey[n.key] = n;
    refByKey[n.id] = n;
  });
  function refNodes(n) {
    var out = [], seen = {};
    (n && n.refs ? n.refs : []).forEach(function (r) {
      var rn = refByKey[r] || byId[r];
      if (rn && rn.kind === "reference" && !seen[rn.id]) { seen[rn.id] = 1; out.push(rn); }
    });
    return out;
  }
  var citersByRef = {};
  NODES.forEach(function (n) { refNodes(n).forEach(function (rn) { (citersByRef[rn.id] = citersByRef[rn.id] || []).push(n.id); }); });

  function ancestors(id, out) {
    out = out || {};
    deps(byId[id]).forEach(function (d) { if (!out[d]) { out[d] = 1; ancestors(d, out); } });
    return out;
  }
  function descendants(id, out) {
    out = out || {};
    (dependents[id] || []).forEach(function (d) { if (!out[d]) { out[d] = 1; descendants(d, out); } });
    return out;
  }
  function firstChain(id) {
    var p = [], cur = id, guard = 0;
    while (cur && byId[cur] && guard++ < 80) {
      p.push(byId[cur]);
      var ds = deps(byId[cur]);
      cur = ds.length ? ds[0] : null;
    }
    return p.reverse();
  }
  function topo() {
    var out = [], seen = {};
    function visit(id, st) {
      var n = byId[id];
      if (!n || seen[id] || st[id] || n.kind === "reference") return;
      st[id] = 1;
      deps(n).forEach(function (d) { visit(d, st); });
      delete st[id];
      seen[id] = 1;
      out.push(n);
    }
    NODES.forEach(function (n) { if (n.kind !== "reference") visit(n.id, {}); });
    return out;
  }
  var ORDER = topo();
  var ORDER_INDEX = {};
  ORDER.forEach(function (n, i) { ORDER_INDEX[n.id] = i; });

  function shortLabel(n) {
    var s = n.short || n.name || n.key || n.title || n.id;
    return String(s).replace(/^\s*(Missing|Closed gap)\s*:\s*/i, "");
  }
  function plainLen(s) {
    return String(s).replace(/\$([^$]*)\$/g, function (_, x) {
      return x.replace(/\\[a-zA-Z]+/g, "x").replace(/[{}^_\\]/g, "");
    }).length;
  }
  function nodeSize(n) {
    var L = Math.min(plainLen(shortLabel(n)), 30);
    return { w: Math.max(64, Math.min(220, 7.3 * L + 30)), h: 32 };
  }
  function baseName(p) { return String(p || "").split("/").pop(); }
  function refDisplay(n) { return n.name || n.key || n.title || n.id; }

  /* ---------- state ---------- */
  var state = {
    view: "graph", q: "", kinds: {}, statuses: {}, refs: {}, hasLean: false,
    layout: "layers", labels: true, citations: true, showRefs: true, sort: "topo", dbgQuery: "", node: null
  };
  try {
    var savedTheme = localStorage.getItem("axiom-theme");
    if (savedTheme === "dark" || savedTheme === "light") THEME = savedTheme;
  } catch (e) { /* storage unavailable */ }

  function readHash() {
    var h = (location.hash || "").replace(/^#/, "");
    if (!h) return;
    h.split("&").forEach(function (kv) {
      var i = kv.indexOf("=");
      if (i < 0) return;
      var k = decodeURIComponent(kv.slice(0, i)), v = decodeURIComponent(kv.slice(i + 1).replace(/\+/g, " "));
      if (k === "view" && (v === "graph" || v === "cards" || v === "debugger")) state.view = v;
      else if (k === "q") state.q = v;
      else if (k === "node" && byId[v]) state.node = v;
      else if (k === "layout" && v) state.layout = v;
      else if (k === "kinds") v.split(",").forEach(function (x) { if (x) state.kinds[x] = 1; });
      else if (k === "status") v.split(",").forEach(function (x) { if (x) state.statuses[x] = 1; });
      else if (k === "refs") v.split(",").forEach(function (x) { if (x) state.refs[x] = 1; });
      else if (k === "lean" && v === "1") state.hasLean = true;
      else if (k === "norefs" && v === "1") state.showRefs = false;
      else if (k === "sort" && v) state.sort = v;
      else if (k === "dbgq") state.dbgQuery = v;
    });
  }
  function syncHash() {
    var p = [];
    if (state.view !== "graph") p.push("view=" + encodeURIComponent(state.view));
    if (state.node) p.push("node=" + encodeURIComponent(state.node));
    if (state.q) p.push("q=" + encodeURIComponent(state.q));
    var ks = Object.keys(state.kinds); if (ks.length) p.push("kinds=" + encodeURIComponent(ks.join(",")));
    var ss = Object.keys(state.statuses); if (ss.length) p.push("status=" + encodeURIComponent(ss.join(",")));
    var rs = Object.keys(state.refs); if (rs.length) p.push("refs=" + encodeURIComponent(rs.join(",")));
    if (state.hasLean) p.push("lean=1");
    if (!state.showRefs) p.push("norefs=1");
    if (state.sort && state.sort !== "topo") p.push("sort=" + encodeURIComponent(state.sort));
    if (state.layout !== "layers") p.push("layout=" + encodeURIComponent(state.layout));
    try { history.replaceState(null, "", p.length ? "#" + p.join("&") : location.pathname + location.search); } catch (e) { /* ignore */ }
  }

  function matches(n) {
    if (Object.keys(state.kinds).length && !state.kinds[n.kind]) return false;
    if (Object.keys(state.statuses).length && !state.statuses[dispStatus(n)]) return false;
    if (state.hasLean && !n.lean) return false;
    var refSel = Object.keys(state.refs);
    if (refSel.length) {
      var ok = false;
      for (var i = 0; i < refSel.length; i++) {
        var r = refSel[i], rn = refByKey[r];
        if (n.kind === "reference" && (n.id === r || n.key === r)) { ok = true; break; }
        if (rn && refNodes(n).some(function (x) { return x.id === rn.id; })) { ok = true; break; }
      }
      if (!ok) return false;
    }
    if (state.q) {
      var hay = [n.id, n.name, n.statement, n.key, n.title, n.lean, n.task, (n.refs || []).join(" ")].join(" ").toLowerCase();
      var terms = state.q.toLowerCase().split(/\s+/).filter(Boolean);
      for (var j = 0; j < terms.length; j++) if (hay.indexOf(terms[j]) < 0) return false;
    }
    return true;
  }
  function topoIdx(n) { return ORDER_INDEX[n.id] == null ? 1e6 : ORDER_INDEX[n.id]; }
  function plainName(n) {
    return String(n.name || n.key || n.title || n.id).replace(/\$([^$]*)\$/g, function (_, x) { return x.replace(/\\[a-zA-Z]+/g, " ").replace(/[{}^_\\]/g, ""); }).toLowerCase();
  }
  function cmpSort(a, b) {
    var s = state.sort;
    if (s === "name") return plainName(a).localeCompare(plainName(b)) || topoIdx(a) - topoIdx(b);
    if (s === "kind") return (KIND_ORDER.indexOf(a.kind) - KIND_ORDER.indexOf(b.kind)) || topoIdx(a) - topoIdx(b);
    if (s === "cited") return ((dependents[b.id] || []).length - (dependents[a.id] || []).length) || topoIdx(a) - topoIdx(b);
    if (s === "refs") return (refNodes(b).length - refNodes(a).length) || topoIdx(a) - topoIdx(b);
    return topoIdx(a) - topoIdx(b);
  }
  function filteredNodes() {
    var out = NODES.filter(matches);
    if (state.q) {
      var q = state.q.toLowerCase();
      out.sort(function (a, b) {
        var sa = ((a.name || a.title || a.id).toLowerCase().indexOf(q) >= 0 ? 0 : 1);
        var sb = ((b.name || b.title || b.id).toLowerCase().indexOf(q) >= 0 ? 0 : 1);
        if (sa !== sb) return sa - sb;
        return topoIdx(a) - topoIdx(b);
      });
    } else {
      out.sort(cmpSort);
    }
    return out;
  }
  function activeFilterCount() {
    return Object.keys(state.kinds).length + Object.keys(state.statuses).length + Object.keys(state.refs).length + (state.hasLean ? 1 : 0) + (state.q ? 1 : 0);
  }

  /* ---------- graph elements and layout ---------- */
  var cy = null;
  var GRAPH_BUILT = false;
  function allElements() {
    var els = [], seen = {};
    NODES.forEach(function (n) {
      var sz = nodeSize(n);
      els.push({ group: "nodes", data: { id: n.id, kind: n.kind, dstatus: dispStatus(n), w: sz.w, h: sz.h, labelHtml: renderMath(shortLabel(n)), isRef: n.kind === "reference" } });
    });
    NODES.forEach(function (n) {
      deps(n).forEach(function (d) {
        var id = "dep:" + d + "->" + n.id;
        if (seen[id]) return; seen[id] = 1;
        els.push({ group: "edges", data: { id: id, source: d, target: n.id, kind: "dep" }, classes: "dep" });
      });
      refNodes(n).forEach(function (rn) {
        var id = "cite:" + rn.id + "->" + n.id;
        if (seen[id]) return; seen[id] = 1;
        els.push({ group: "edges", data: { id: id, source: rn.id, target: n.id, kind: "cite" }, classes: "cite" });
      });
    });
    return els;
  }
  function cyStyle() {
    var P = PALETTE[THEME];
    function col(k) { return function (ele) { return P[statusClass(ele.data("dstatus"))][0]; }; }
    function bg(k) { return function (ele) { return P[statusClass(ele.data("dstatus"))][1]; }; }
    return [
      { selector: "node", style: { "shape": "round-rectangle", "width": "data(w)", "height": "data(h)", "background-color": bg(), "border-color": col(), "border-width": 2, "label": "", "z-index": 10 } },
      { selector: 'node[isRef]', style: { "border-style": "dashed", "border-width": 2.2 } },
      { selector: 'node[kind="axiom"]', style: { "shape": "hexagon", "border-width": 2.4 } },
      { selector: 'node[kind="theorem"], node[kind="corollary"]', style: { "border-width": 2.6 } },
      { selector: 'node[kind="conjecture"]', style: { "border-width": 3.2 } },
      { selector: "edge", style: { "curve-style": "bezier", "target-arrow-shape": "triangle", "arrow-scale": 0.7, "width": 1.2, "opacity": 0.55, "line-color": P.edge, "target-arrow-color": P.edge } },
      { selector: "edge.cite", style: { "line-style": "dashed", "line-color": P.cite, "target-arrow-color": P.cite, "opacity": 0.5 } },
      { selector: "node.dim", style: { "opacity": 0.12 } },
      { selector: "edge.dim", style: { "opacity": 0.07 } },
      { selector: "edge.hl", style: { "opacity": 1, "width": 2.4, "line-color": P.accent, "target-arrow-color": P.accent } },
      { selector: "edge.cite.hl", style: { "line-color": P.cite, "target-arrow-color": P.cite, "opacity": 0.95, "width": 1.8 } },
      { selector: "node.sel", style: { "border-width": 4, "border-color": P.accent, "z-index": 30 } },
      { selector: "node.hover", style: { "border-width": 3.6 } },
      { selector: "edge.cite-off", style: { "display": "none" } }
    ];
  }
  function layersPositions(list) {
    var LAYER = { axiom: 0, reference: 0, definition: 1, lemma: 2, proposition: 2, example: 2, theorem: 3, corollary: 3, conjecture: 4 };
    var rows = 26, colW = 234, rowH = 46, gap = 80, x = 0, pos = {};
    var buckets = [[], [], [], [], []];
    list.forEach(function (n) {
      var l = LAYER[n.data("kind")];
      buckets[l == null ? 2 : l].push(n);
    });
    buckets.forEach(function (b, l) {
      if (!b.length) return;
      b.sort(function (a, c) {
        if (l === 0) {
          var ka = a.data("kind") === "axiom" ? 0 : 1, kc = c.data("kind") === "axiom" ? 0 : 1;
          if (ka !== kc) return ka - kc;
          if (ka === 1) return ((citersByRef[c.id()] || []).length - (citersByRef[a.id()] || []).length) || String(a.id()).localeCompare(String(c.id()));
        }
        return topoIdx(byId[a.id()] || { id: a.id() }) - topoIdx(byId[c.id()] || { id: c.id() });
      });
      var ncols = Math.ceil(b.length / rows);
      b.forEach(function (n, i) {
        var col = Math.floor(i / rows), row = i % rows;
        var inCol = Math.min(rows, b.length - col * rows);
        pos[n.id()] = { x: x + col * colW, y: (row - (inCol - 1) / 2) * rowH };
      });
      x += ncols * colW + gap;
    });
    return pos;
  }
  function layoutOpts(name) {
    if (name === "layers") return { name: "preset", fit: true, padding: 30 };
    if (name === "fcose") return { name: "fcose", quality: "default", animate: false, randomize: false, fit: true, padding: 34, nodeRepulsion: 9000, idealEdgeLength: 130, nodeSeparation: 100, packComponents: true };
    if (name === "breadthfirst") return { name: "breadthfirst", directed: true, spacingFactor: 1.15, padding: 34, circle: false, fit: true };
    if (name === "concentric") {
      var rank = { reference: 0, axiom: 0, definition: 1, lemma: 2, proposition: 2, example: 2, theorem: 3, corollary: 3, conjecture: 4 };
      return { name: "concentric", fit: true, padding: 34, minNodeSpacing: 26, concentric: function (n) { return 5 - (rank[n.data("kind")] || 0); }, levelWidth: function () { return 1; } };
    }
    return { name: "dagre", rankDir: "LR", nodeSep: 24, rankSep: 130, edgeSep: 10, padding: 34, fit: true, animate: false };
  }
  var layoutTimer = null;
  function runLayout(fit) {
    if (!cy || !cy.nodes().length) return;
    var name = state.layout;
    var msg = document.getElementById("layoutMsg");
    if (msg) { msg.style.display = "block"; msg.textContent = "Laying out…"; }
    clearTimeout(layoutTimer);
    layoutTimer = setTimeout(function () {
      try {
        var lo = layoutOpts(name);
        if (fit === false) lo.fit = false;
        if (REDUCED_MOTION) lo.animate = false;
        if (lo.name === "preset") {
          var pos = layersPositions(cy.nodes());
          cy.batch(function () { cy.nodes().forEach(function (nd) { var p = pos[nd.id()]; if (p) nd.position(p); }); });
          cy.layout(lo).run();
        } else {
          if (!lo.name || (lo.name === "dagre" && !window.cytoscapeDagre) || (lo.name === "fcose" && !window.cytoscapeFcose)) lo.name = "breadthfirst";
          cy.layout(lo).run();
        }
        if (cy.nodes().length && cy.zoom() > 1.25) { cy.zoom(1.25); cy.center(); }
      } catch (e) {
        try { cy.layout({ name: "breadthfirst", directed: true, padding: 34 }).run(); } catch (e2) { /* ignore */ }
      }
      if (msg) msg.style.display = "none";
      updateZoomClass();
      drawMinimap();
    }, 20);
  }
  function visibleElementSpec() {
    var allowed = {};
    NODES.forEach(function (n) { if (matches(n) && (state.showRefs || n.kind !== "reference")) allowed[n.id] = 1; });
    var els = [], seen = {};
    NODES.forEach(function (n) {
      if (!allowed[n.id]) return;
      var sz = nodeSize(n);
      els.push({ group: "nodes", data: { id: n.id, kind: n.kind, dstatus: dispStatus(n), w: sz.w, h: sz.h, labelHtml: renderMath(shortLabel(n)), isRef: n.kind === "reference" } });
    });
    NODES.forEach(function (n) {
      if (!allowed[n.id]) return;
      deps(n).forEach(function (d) {
        if (!allowed[d]) return;
        var id = "dep:" + d + "->" + n.id;
        if (seen[id]) return; seen[id] = 1;
        els.push({ group: "edges", data: { id: id, source: d, target: n.id, kind: "dep" }, classes: "dep" });
      });
      refNodes(n).forEach(function (rn) {
        if (!allowed[rn.id]) return;
        var id = "cite:" + rn.id + "->" + n.id;
        if (seen[id]) return; seen[id] = 1;
        els.push({ group: "edges", data: { id: id, source: rn.id, target: n.id, kind: "cite" }, classes: "cite" });
      });
    });
    return els;
  }
  function initGraph() {
    if (GRAPH_BUILT || typeof window.cytoscape !== "function") return;
    GRAPH_BUILT = true;
    if (window.cytoscapeDagre) { try { window.cytoscape.use(window.cytoscapeDagre); } catch (e) { /* already registered */ } }
    if (window.cytoscapeFcose) { try { window.cytoscape.use(window.cytoscapeFcose); } catch (e) { /* already registered */ } }
    cy = window.cytoscape({
      container: document.getElementById("cy"),
      elements: visibleElementSpec(),
      style: cyStyle(),
      layout: { name: "preset" },
      minZoom: 0.08, maxZoom: 3.2, boxSelectionEnabled: false,
      motionBlur: false
    });
    window.__cy = cy;
    if (cy.nodeHtmlLabel) {
      cy.nodeHtmlLabel([{
        query: "node",
        tpl: function (d) { return '<div class="ax-node' + (d.isRef ? " ref" : "") + '" data-id="' + esc(d.id) + '">' + d.labelHtml + "</div>"; }
      }], { enablePointerEvents: false });
    }
    cy.on("tap", "node", function (evt) { selectNode(evt.target.id(), { center: cy.zoom() < 0.55 }); });
    cy.on("dbltap", "node", function (evt) { focusNeighborhood(evt.target.id()); });
    cy.on("tap", function (evt) { if (evt.target === cy) clearSelection(); });
    cy.on("mouseover", "node", function (evt) { showTip(evt.target, evt.renderedPosition || evt.target.renderedPosition()); });
    cy.on("mouseout", "node", hideTip);
    cy.on("mouseover", "edge", function (evt) { showEdgeTip(evt.target, evt.renderedPosition || evt.target.renderedPosition()); });
    cy.on("mouseout", "edge", hideTip);
    cy.on("pan zoom resize", function () { hideTip(); updateZoomClass(); drawMinimap(); });
    var onResize = debounce(function () {
      syncTopHeight();
      if (cy) { cy.resize(); if (state.view === "graph") cy.fit(undefined, 30); drawMinimap(); }
      if (cyDebug) { cyDebug.resize(); }
    }, 120);
    window.addEventListener("resize", onResize);
    window.addEventListener("orientationchange", onResize);
    if (typeof ResizeObserver === "function") {
      try {
        var ro = new ResizeObserver(onResize);
        var cyEl = document.getElementById("cy"); if (cyEl) ro.observe(cyEl);
        var dbgEl = document.getElementById("cyDebug"); if (dbgEl) ro.observe(dbgEl);
      } catch (e) { /* ignore */ }
    }
    if (NARROW_MQ && NARROW_MQ.addEventListener) NARROW_MQ.addEventListener("change", onResize);
    cy.on("layoutstop", function () { updateZoomClass(); });
    if (state.node) cy.one("layoutstop", function () { selectNode(state.node, { center: true, animate: false }); });
    runLayout(true);
    updateZoomClass();
    applyLabelDim();
  }
  function updateZoomClass() {
    var el = document.getElementById("cy");
    if (el && cy) el.classList.toggle("zoomed-out", cy.zoom() < 0.55);
  }
  function focusInitial(id) {
    if (!cy) return;
    var node = cy.$id(id);
    if (!node.length) return;
    cy.zoom({ level: 0.85, renderedPosition: { x: cy.width() / 2, y: cy.height() / 2 } });
    cy.center(node);
    updateZoomClass();
    drawMinimap();
  }
  function targetId() {
    if (byId["conj_wilf"]) return "conj_wilf";
    var cs = NODES.filter(function (n) { return n.kind === "conjecture"; });
    cs.sort(function (a, b) { return (a.status === "open" ? 0 : 1) - (b.status === "open" ? 0 : 1); });
    return cs.length ? cs[0].id : (NODES[0] ? NODES[0].id : null);
  }
  function applyGraphFilters() {
    if (!cy) return;
    var els = visibleElementSpec();
    var want = {};
    els.forEach(function (e) { want[e.data.id] = 1; });
    cy.batch(function () {
      cy.elements().forEach(function (e) { if (!want[e.data.id]) e.remove(); });
      var have = {};
      cy.elements().forEach(function (e) { have[e.data.id] = 1; });
      var add = els.filter(function (e) { return !have[e.data.id]; });
      if (add.length) cy.add(add);
      cy.edges(".cite").toggleClass("cite-off", !state.citations);
    });
    runLayout(true);
    applyLabelDim();
  }
  function toggleCitations() {
    if (!cy) return;
    cy.edges(".cite").toggleClass("cite-off", !state.citations);
    drawMinimap();
  }
  function applyLabelDim() {
    var labelNodes = document.querySelectorAll("#cy .ax-node");
    var hl = state.node ? highlightSet(state.node) : null;
    for (var i = 0; i < labelNodes.length; i++) {
      var el = labelNodes[i], id = el.getAttribute("data-id");
      el.classList.toggle("dim", !!(hl && !hl.nodes[id]));
      el.classList.toggle("sel", id === state.node);
    }
    var cyEl = document.getElementById("cy");
    if (cyEl) cyEl.classList.toggle("labels-off", !state.labels);
  }
  function highlightSet(id) {
    var n = byId[id];
    if (!n) return { nodes: {}, edges: {} };
    var anc = ancestors(id), desc = descendants(id), nodes = {};
    nodes[id] = 1;
    Object.keys(anc).forEach(function (k) { nodes[k] = 1; });
    Object.keys(desc).forEach(function (k) { nodes[k] = 1; });
    refNodes(n).forEach(function (rn) { nodes[rn.id] = 1; });
    (citersByRef[id] || []).forEach(function (c) { nodes[c] = 1; });
    return { nodes: nodes };
  }
  function applyHighlight() {
    if (!cy) return;
    cy.batch(function () {
      cy.elements().removeClass("sel anc desc hl dim");
      if (!state.node || !cy.$id(state.node).length) return;
      var n = byId[state.node];
      var hl = highlightSet(state.node);
      var anc = ancestors(state.node), desc = descendants(state.node);
      var refN = {}, citers = {};
      refNodes(n).forEach(function (rn) { refN[rn.id] = 1; });
      (citersByRef[state.node] || []).forEach(function (c) { citers[c] = 1; });
      cy.nodes().forEach(function (node) {
        var id = node.id();
        if (!hl.nodes[id]) node.addClass("dim");
        else if (id === state.node) node.addClass("sel");
        else if (anc[id]) node.addClass("anc");
        else if (desc[id]) node.addClass("desc");
      });
      cy.edges().forEach(function (edge) {
        if (edge.hasClass("cite-off")) return;
        var s = edge.data("source"), t = edge.data("target"), isCite = edge.data("kind") === "cite";
        var on = false;
        if (isCite) on = (s === state.node && citers[t]) || (t === state.node && refN[s]) || (refN[s] && t === state.node);
        else on = (t === state.node || s === state.node || (anc[t] && anc[s]) || (desc[s] && desc[t]));
        if (on) edge.addClass("hl"); else edge.addClass("dim");
      });
    });
    applyLabelDim();
    drawMinimap();
  }
  function focusNeighborhood(id) {
    if (!cy) return;
    selectNode(id, { center: false });
    var hl = highlightSet(id);
    var sel = cy.collection();
    Object.keys(hl.nodes).forEach(function (k) { var e = cy.$id(k); if (e.length) sel = sel.union(e); });
    if (sel.length) { if (REDUCED_MOTION) cy.fit(sel, 60); else cy.animate({ fit: { eles: sel, padding: 60 }, duration: 260 }); }
  }
  function selectNode(id, opts) {
    if (!byId[id]) return;
    opts = opts || {};
    state.node = id;
    renderInspector();
    renderCardsSelection();
    if (state.view === "debugger") { cur = id; renderDebug(); }
    if (state.view === "graph") {
      applyHighlight();
      if (opts.center && cy) {
        var node = cy.$id(id);
        if (node.length) {
          var tz = Math.max(cy.zoom(), 0.9);
          if (opts.animate === false || REDUCED_MOTION) {
            cy.zoom(tz); cy.center(node); updateZoomClass(); drawMinimap();
          } else {
            cy.animate({ center: { eles: node }, zoom: tz, duration: 240 });
          }
        }
      }
    }
    if (isNarrow()) setFacets(false);
    if (state.view !== "debugger") syncInspector();
    syncHash();
  }
  function clearSelection() {
    state.node = null;
    document.getElementById("inspector").hidden = true;
    document.getElementById("layout").classList.remove("insp-open");
    if (cy) { cy.elements().removeClass("sel anc desc hl dim"); }
    applyLabelDim();
    renderCardsSelection();
    syncHash();
  }

  /* ---------- hover tooltip ---------- */
  function tipAt(el, html) {
    var tip = document.getElementById("hoverTip");
    if (!tip) return;
    tip.innerHTML = html;
    tip.hidden = false;
    var host = document.getElementById("viewGraph").getBoundingClientRect();
    var r = el ? el.getBoundingClientRect() : null;
    var x = r ? r.left - host.left + r.width / 2 : host.width / 2;
    var y = r ? r.top - host.top : host.height / 2;
    var tw = tip.offsetWidth || 280, th = tip.offsetHeight || 60;
    var left = Math.max(8, Math.min(host.width - tw - 8, x - tw / 2));
    var top = Math.max(8, y - th - 12);
    tip.style.left = left + "px";
    tip.style.top = top + "px";
  }
  function showTip(node, pos) {
    var n = byId[node.id()];
    if (!n) return;
    var p = node.renderedPosition ? node.renderedPosition() : pos;
    var tip = document.getElementById("hoverTip");
    if (!tip) return;
    tip.innerHTML = '<div class="ht-k">' + esc(n.kind) + " · " + esc(dispStatus(n)) + '</div><div class="ht-n">' + renderMath(n.name || n.key || n.id) + "</div>";
    tip.hidden = false;
    var host = document.getElementById("viewGraph").getBoundingClientRect();
    var tw = tip.offsetWidth || 280, th = tip.offsetHeight || 60;
    tip.style.left = Math.max(8, Math.min(host.width - tw - 8, p.x - tw / 2)) + "px";
    tip.style.top = Math.max(8, p.y - th - 16) + "px";
  }
  function showEdgeTip(edge, pos) {
    var tip = document.getElementById("hoverTip");
    if (!tip) return;
    var s = byId[edge.data("source")], t = byId[edge.data("target")];
    if (!s || !t) return;
    var isCite = edge.data("kind") === "cite";
    var html = isCite
      ? '<div class="ht-k">citation</div><div class="ht-n">' + esc(trunc(s.name || s.title || s.key || s.id)) + " is cited by " + esc(trunc(t.name || t.id)) + "</div>"
      : '<div class="ht-k">dependency</div><div class="ht-n">' + esc(trunc(t.name || t.id)) + " depends on " + esc(trunc(s.name || s.id)) + "</div>";
    tip.innerHTML = html;
    tip.hidden = false;
    var host = document.getElementById("viewGraph").getBoundingClientRect();
    var tw = tip.offsetWidth || 280, th = tip.offsetHeight || 60;
    var p = edge.renderedPosition ? edge.renderedPosition() : pos;
    tip.style.left = Math.max(8, Math.min(host.width - tw - 8, p.x - tw / 2)) + "px";
    tip.style.top = Math.max(8, p.y - th - 14) + "px";
  }
  function trunc(s) { s = String(s || ""); return s.length > 70 ? s.slice(0, 67) + "…" : s; }
  function hideTip() { var tip = document.getElementById("hoverTip"); if (tip) tip.hidden = true; }

  /* ---------- minimap ---------- */
  function drawMinimap() {
    var cv = document.getElementById("minimap");
    if (!cv || !cy) return;
    var ctx = cv.getContext("2d");
    if (!ctx) return;
    var rect = cv.getBoundingClientRect(), dpr = Math.min(window.devicePixelRatio || 1, 2);
    if (rect.width && rect.height) {
      var nw = Math.round(rect.width * dpr), nh = Math.round(rect.height * dpr);
      if (cv.width !== nw || cv.height !== nh) { cv.width = nw; cv.height = nh; }
    }
    var W = cv.width, H = cv.height, P = PALETTE[THEME];
    ctx.clearRect(0, 0, W, H);
    var nodes = cy.nodes();
    if (!nodes.length) return;
    var bb = nodes.boundingBox();
    var pad = 14;
    var sx = (W - 2 * pad) / Math.max(1, bb.w), sy = (H - 2 * pad) / Math.max(1, bb.h);
    var s = Math.min(sx, sy);
    var ox = (W - bb.w * s) / 2, oy = (H - bb.h * s) / 2;
    function map(p) { return { x: ox + (p.x - bb.x1) * s, y: oy + (p.y - bb.y1) * s }; }
    cv._map = { bb: bb, s: s, ox: ox, oy: oy };
    nodes.forEach(function (n) {
      var p = map(n.position());
      var c = P[statusClass(n.data("dstatus"))][0];
      ctx.fillStyle = c;
      ctx.globalAlpha = n.hasClass("dim") ? 0.25 : 0.9;
      ctx.beginPath();
      ctx.arc(p.x, p.y, 2.6, 0, Math.PI * 2);
      ctx.fill();
    });
    ctx.globalAlpha = 1;
    var ext = cy.extent();
    var a = map({ x: ext.x1, y: ext.y1 }), b = map({ x: ext.x2, y: ext.y2 });
    ctx.strokeStyle = P.accent;
    ctx.lineWidth = 2.2;
    ctx.strokeRect(a.x, a.y, Math.max(4, b.x - a.x), Math.max(4, b.y - a.y));
  }
  function minimapClick(evt) {
    var cv = document.getElementById("minimap");
    if (!cv || !cy || !cv._map) return;
    var r = cv.getBoundingClientRect();
    var x = (evt.clientX - r.left) * (cv.width / r.width), y = (evt.clientY - r.top) * (cv.height / r.height);
    var m = cv._map;
    var mx = m.bb.x1 + (x - m.ox) / m.s, my = m.bb.y1 + (y - m.oy) / m.s;
    var rect = cy.container().getBoundingClientRect();
    var zoom = cy.zoom();
    cy.pan({ x: rect.width / 2 - mx * zoom, y: rect.height / 2 - my * zoom });
    drawMinimap();
  }

  /* ---------- results ---------- */
  function leanHtml(n) {
    if (!n.lean) return '<span class="nolean">No Lean reference recorded</span>';
    var txt = esc(n.lean);
    if (n.lean_url) return '<span class="leanref">Lean <a href="' + esc(n.lean_url) + '" target="_blank" rel="noopener" title="Open the Lean file in the repository">' + txt + "</a></span>";
    return '<span class="leanref">Lean <code>' + txt + "</code></span>";
  }
  function chipsHtml(ids, ref) {
    if (!ids.length) return '<span class="nolean">none</span>';
    return ids.map(function (id) {
      var n = byId[id];
      if (!n) return '<span class="chip">' + esc(id) + "</span>";
      return '<span class="chip' + (ref ? " ref" : "") + '" data-goto="' + esc(n.id) + '" title="' + esc((n.kind || "") + " · " + dispStatus(n)) + '">' + renderMath(n.name || n.key || n.title || n.id) + "</span>";
    }).join("");
  }
  function resultHtml(n) {
    var st = dispStatus(n);
    var title = renderMath(n.name || n.key || n.title || n.id);
    var stTitle = statusTitle(n);
    var top = '<div class="result-top"><span class="pill kind">' + esc(n.kind) + '</span><span class="pill st-' + statusClass(st) + '"' + (stTitle ? ' title="' + esc(stTitle) + '"' : "") + '><span class="dot"></span>' + esc(st) + '</span><span class="result-id">' + esc(n.id) + "</span></div>";
    if (n.kind === "reference") {
      var citers = citersByRef[n.id] || [];
      return '<article class="result-item' + (state.node === n.id ? " sel" : "") + '" data-node="' + esc(n.id) + '">' + top +
        '<h3 class="result-title">' + title + "</h3>" +
        '<div class="result-stmt">Key: <code class="mono">' + esc(n.key || n.id) + "</code>" + (n.source ? " · file <code class=\"mono\">" + esc(baseName(n.source)) + "</code>" : "") + "</div>" +
        '<div class="result-foot"><span class="meta">' + citers.length + " result" + (citers.length === 1 ? "" : "s") + " cite this reference</span></div>" +
        '<div class="refchips">' + chipsHtml(citers, false) + "</div></li>";
    }
    var dn = deps(n).length, up = (dependents[n.id] || []).length, rf = refNodes(n);
    var stmt = n.statement ? '<div class="result-stmt' + (st === "open" ? " open" : "") + '">' + renderMath(n.statement) + "</div>" : "";
    var foot = '<div class="result-foot">' + leanHtml(n) + '<span class="meta" style="margin-left:auto"><span>' + dn + " deps</span><span>" + up + " used by</span>" + (rf.length ? "<span>" + rf.length + " refs</span>" : "") + "</span></div>";
    var refs = rf.length ? '<div class="refchips">' + rf.map(function (rn) {
      return '<span class="chip ref" data-goto="' + esc(rn.id) + '" title="Reference">' + esc(rn.key || rn.title || rn.id) + "</span>";
    }).join("") + "</div>" : "";
    return '<article class="result-item' + (state.node === n.id ? " sel" : "") + '" data-node="' + esc(n.id) + '">' + top + '<h3 class="result-title">' + title + "</h3>" + stmt + foot + refs + "</li>";
  }
  var RESULT_CHUNK = 60;
  var resultObserver = null;
  function renderCards() {
    var host = document.getElementById("cards");
    if (!host) return;
    var list = filteredNodes();
    if (resultObserver) { resultObserver.disconnect(); resultObserver = null; }
    host.innerHTML = "";
    if (!list.length) {
      host.innerHTML = '<li class="empty" style="position:static;list-style:none"><div>No nodes match the current search and filters.</div><button type="button" data-clearall="1">Clear all filters</button></li>';
      return;
    }
    var shown = 0;
    var sentinel = document.createElement("li");
    sentinel.className = "results-sentinel";
    var more = function () {
      var end = Math.min(list.length, shown + RESULT_CHUNK);
      sentinel.insertAdjacentHTML("beforebegin", list.slice(shown, end).map(resultHtml).join(""));
      shown = end;
      if (shown >= list.length) {
        if (resultObserver) { resultObserver.disconnect(); resultObserver = null; }
        if (sentinel.parentNode) sentinel.parentNode.removeChild(sentinel);
      } else if (resultObserver) {
        resultObserver.unobserve(sentinel);
        resultObserver.observe(sentinel);
      }
    };
    host.appendChild(sentinel);
    if (typeof IntersectionObserver === "function") {
      resultObserver = new IntersectionObserver(function (ents) {
        for (var i = 0; i < ents.length; i++) if (ents[i].isIntersecting) { more(); break; }
      }, { root: host, rootMargin: "600px" });
      resultObserver.observe(sentinel);
    }
    more();
    if (!resultObserver) { while (shown < list.length) more(); }
  }
  function renderCardsSelection() {
    if (state.view !== "cards") return;
    var host = document.getElementById("cards");
    if (!host) return;
    var items = host.querySelectorAll(".result-item");
    for (var i = 0; i < items.length; i++) items[i].classList.toggle("sel", items[i].getAttribute("data-node") === state.node);
    var sel = host.querySelector('.result-item[data-node="' + (state.node || "").replace(/"/g, "") + '"]');
    if (sel && sel.scrollIntoView) sel.scrollIntoView({ block: "nearest" });
  }

  /* ---------- inspector ---------- */
  function detailHtml(n) {
    var st = dispStatus(n);
    var stTitle = statusTitle(n);
    var nameHtml = renderMath(n.name || n.key || n.title || n.id);
    var chain = firstChain(n.id).map(function (x, i) {
      return (i ? '<span class="sep">→</span>' : "") + '<span data-goto="' + esc(x.id) + '" style="cursor:pointer"><b>' + renderMath(x.name || x.key || x.id) + "</b></span>";
    }).join(" ");
    var stmt = n.statement ? '<div class="stmt">' + renderMath(n.statement) + "</div>" : (n.title ? '<div class="stmt">' + renderMath(n.title) + "</div>" : "");
    var detailBullets = "";
    if (n.task) detailBullets += "<li><b>Open task</b>" + renderMath(n.task) + "</li>";
    detailBullets += "<li>" + leanHtml(n) + (n.lean ? '<button class="copybtn" type="button" data-copy="' + esc(n.lean) + '">Copy</button>' : "") + "</li>";
    var detailList = '<ul class="detail-list">' + detailBullets + "</ul>";
    var depIds = deps(n), upIds = dependents[n.id] || [], rf = refNodes(n);
    var sections = "";
    if (n.kind === "reference") {
      sections += '<div class="sect"><h5>Cited by (' + (citersByRef[n.id] || []).length + ")</h5><div class=\"chips\">" + chipsHtml(citersByRef[n.id] || [], false) + "</div></div>";
      if (n.source) sections += '<div class="sect"><h5>Source file</h5><code class="mono">' + esc(baseName(n.source)) + "</code></div>";
    } else {
      sections += '<div class="sect"><h5>Depends on (' + depIds.length + ')</h5><div class="chips">' + chipsHtml(depIds, false) + "</div></div>";
      sections += '<div class="sect"><h5>Used by (' + upIds.length + ')</h5><div class="chips">' + chipsHtml(upIds, false) + "</div></div>";
      sections += '<div class="sect"><h5>References (' + rf.length + ')</h5><div class="chips">' + chipsHtml(rf.map(function (x) { return x.id; }), true) + "</div></div>";
    }
    if (n.source && n.kind !== "reference") sections += '<div class="sect"><h5>Source file</h5><code class="mono">' + esc(baseName(n.source)) + "</code></div>";
    return '<div class="insp-head"><span class="pill kind">' + esc(n.kind) + '</span><span class="pill st-' + statusClass(st) + '"' + (stTitle ? ' title="' + esc(stTitle) + '"' : "") + '><span class="dot"></span>' + esc(st) + '</span>' +
      (n.lean ? '<span class="pill kind" title="A Lean declaration is recorded">Lean</span>' : "") +
      '</div>' +
      "<h2>" + nameHtml + "</h2>" +
      (n.kind !== "reference" ? '<div class="breadcrumb">path from axioms: ' + chain + "</div>" : "") +
      stmt + detailList + sections;
  }
  function renderInspector() {
    var host = document.getElementById("inspector");
    if (!host) return;
    var n = state.node ? byId[state.node] : null;
    host.hidden = !n;
    if (!n) return;
    var actions = '<div class="insp-actions">' +
      '<button type="button" class="primary" data-act="focus">Focus in graph</button>' +
      '<button type="button" data-act="debugger">Open in debugger</button>' +
      '<button type="button" data-act="copylink">Copy link</button>' +
      (n && n.statement ? '<button type="button" data-copy="' + esc(n.statement) + '">Copy statement</button>' : "") +
      (state.node ? '<button type="button" data-act="clear">Close</button>' : "") + "</div>";
    host.innerHTML = '<button class="close" type="button" data-act="clear" title="Close" aria-label="Close" style="float:right;margin-left:8px">×</button>' + detailHtml(n) + actions;
  }

  /* ---------- debugger ---------- */
  var cur = ORDER.length ? ORDER[0].id : null;
  var BP = {};
  var DEBUG_LAYERS = [
    { label: "Axioms & definitions", kinds: ["axiom", "definition"] },
    { label: "Lemmas, propositions & examples", kinds: ["lemma", "proposition", "example"] },
    { label: "Theorems & corollaries", kinds: ["theorem", "corollary"] },
    { label: "Conjectures", kinds: ["conjecture"] }
  ];
  function stepLayerLabel(kind) {
    for (var i = 0; i < DEBUG_LAYERS.length; i++) if (DEBUG_LAYERS[i].kinds.indexOf(kind) >= 0) return DEBUG_LAYERS[i].label;
    return kind;
  }
  function dbgMatches(n, q) {
    if (!q) return true;
    var hay = [n.id, n.name, n.kind, dispStatus(n), n.lean, n.task].join(" ").toLowerCase();
    return q.toLowerCase().split(/\s+/).every(function (t) { return hay.indexOf(t) >= 0; });
  }
  function renderSteps() {
    var host = document.getElementById("steps");
    if (!host) return;
    var q = (state.dbgQuery || "").trim();
    var pathSet = {};
    firstChain(cur).forEach(function (x) { pathSet[x.id] = 1; });
    var html = "", shown = 0;
    DEBUG_LAYERS.forEach(function (grp) {
      var list = ORDER.filter(function (n) { return grp.kinds.indexOf(n.kind) >= 0 && dbgMatches(n, q); });
      if (!list.length) return;
      html += '<div class="dbg-grp">' + esc(grp.label) + "<span>" + list.length + "</span></div>";
      list.forEach(function (n) {
        shown++;
        var st = dispStatus(n);
        html += '<div class="step' + (n.id === cur ? " sel" : "") + (BP[n.id] ? " has-bp" : "") + '" data-step="' + esc(n.id) + '">' +
          '<span class="dot sd-' + statusClass(st) + '"></span>' +
          '<div style="min-width:0;flex:1"><div class="k">' + esc(n.kind) + " · " + esc(st) +
          (BP[n.id] ? ' · <span class="bp">● break</span>' : "") +
          (pathSet[n.id] && n.id !== cur ? ' <span class="pathchip">on path</span>' : "") +
          '</div><div class="nm">' + renderMath(n.name || n.key || n.id) + "</div></div>" +
          '<span class="bpd" title="Breakpoint"></span></div>';
      });
    });
    var rest = ORDER.filter(function (n) {
      return !DEBUG_LAYERS.some(function (g) { return g.kinds.indexOf(n.kind) >= 0; }) && dbgMatches(n, q);
    });
    if (rest.length) {
      html += '<div class="dbg-grp">Other<span>' + rest.length + "</span></div>";
      rest.forEach(function (n) {
        var st = dispStatus(n);
        html += '<div class="step' + (n.id === cur ? " sel" : "") + (BP[n.id] ? " has-bp" : "") + '" data-step="' + esc(n.id) + '"><span class="dot sd-' + statusClass(st) + '"></span><div style="min-width:0;flex:1"><div class="k">' + esc(n.kind) + " · " + esc(st) + '</div><div class="nm">' + renderMath(n.name || n.key || n.id) + "</div></div></div>";
      });
      shown += rest.length;
    }
    host.innerHTML = html || '<div class="dbg-empty">No step matches the filter.</div>';
    var sel = host.querySelector(".step.sel");
    if (sel && sel.scrollIntoView) sel.scrollIntoView({ block: "nearest" });
    var idx = ORDER.findIndex(function (x) { return x.id === cur; });
    var cnt = document.getElementById("dbgCount");
    if (cnt) cnt.textContent = (idx >= 0 ? idx + 1 : 0) + " / " + ORDER.length + (q ? " · " + shown + " shown" : "");
    var bar = document.getElementById("dbgBar");
    if (bar) bar.style.width = (idx >= 0 ? (idx + 1) / Math.max(1, ORDER.length) * 100 : 0) + "%";
  }
  function dbgDetailHtml(n) {
    var idx = ORDER.findIndex(function (x) { return x.id === cur; });
    var st = dispStatus(n), stTitle = statusTitle(n);
    var meta = '<div class="dbg-meta"><span class="pill kind">' + esc(n.kind) + '</span><span class="pill st-' + statusClass(st) + '"' + (stTitle ? ' title="' + esc(stTitle) + '"' : "") + '><span class="dot"></span>' + esc(st) + "</span>" +
      (n.lean ? '<span class="pill kind" title="A Lean declaration is recorded">Lean</span>' : "") +
      (BP[n.id] ? '<span class="pill st-bad"><span class="dot"></span>breakpoint</span>' : "") +
      '<span class="stepno">Step ' + (idx >= 0 ? idx + 1 : "–") + " of " + ORDER.length + " · " + esc(stepLayerLabel(n.kind)) + "</span></div>";
    var chain = firstChain(n.id).map(function (x, i) {
      return (i ? '<span class="sep">→</span>' : "") + '<span data-goto="' + esc(x.id) + '" style="cursor:pointer"><b>' + renderMath(x.name || x.key || x.id) + "</b></span>";
    }).join(" ");
    var html = '<div class="details-body">' + meta +
      "<h2>" + renderMath(n.name || n.key || n.title || n.id) + "</h2>" +
      (n.kind !== "reference" ? '<div class="breadcrumb">path from axioms: ' + chain + "</div>" : "") +
      (n.statement ? '<div class="stmt">' + renderMath(n.statement) + "</div>" : (n.title ? '<div class="stmt">' + renderMath(n.title) + "</div>" : "")) +
      (n.task ? '<ul class="detail-list"><li><b>Open task</b>' + renderMath(n.task) + "</li><li>" + leanHtml(n) + (n.lean ? '<button class="copybtn" type="button" data-copy="' + esc(n.lean) + '">Copy</button>' : "") + "</li></ul>" : '<ul class="detail-list"><li>' + leanHtml(n) + (n.lean ? '<button class="copybtn" type="button" data-copy="' + esc(n.lean) + '">Copy</button>' : "") + "</li></ul>");
    var depIds = deps(n), upIds = dependents[n.id] || [], rf = refNodes(n);
    html += '<div class="dbg-cols"><div>';
    html += '<div class="sect"><h5>Depends on (' + depIds.length + ')</h5><div class="chips">' + chipsHtml(depIds, false) + "</div></div>";
    html += '<div class="sect"><h5>References (' + rf.length + ')</h5><div class="chips">' + chipsHtml(rf.map(function (x) { return x.id; }), true) + "</div></div></div><div>";
    html += '<div class="sect"><h5>Used by (' + upIds.length + ')</h5><div class="chips">' + chipsHtml(upIds, false) + "</div></div>";
    if (n.kind === "reference") html += '<div class="sect"><h5>Cited by (' + (citersByRef[n.id] || []).length + ')</h5><div class="chips">' + chipsHtml(citersByRef[n.id] || [], false) + "</div></div>";
    if (n.source) html += '<div class="sect"><h5>Source file</h5><code class="mono">' + esc(baseName(n.source)) + "</code></div>";
    html += "</div></div></div>";
    return html;
  }
  var cyDebug = null;
  function debugStyle() {
    var P = PALETTE[THEME];
    function col() { return function (ele) { return P[statusClass(ele.data("dstatus"))][0]; }; }
    function bg() { return function (ele) { return P[statusClass(ele.data("dstatus"))][1]; }; }
    return [
      { selector: "node", style: { "shape": "round-rectangle", "width": "data(w)", "height": "data(h)", "background-color": bg(), "border-color": col(), "border-width": 2, "label": "" } },
      { selector: 'node[isRef]', style: { "border-style": "dashed" } },
      { selector: 'node[kind="axiom"]', style: { "shape": "hexagon" } },
      { selector: 'node[kind="conjecture"]', style: { "border-width": 3 } },
      { selector: "edge", style: { "curve-style": "bezier", "target-arrow-shape": "triangle", "arrow-scale": 0.65, "width": 1.3, "line-color": P.edge, "target-arrow-color": P.edge, "opacity": 0.7 } },
      { selector: "edge.cite", style: { "line-style": "dashed", "line-color": P.cite, "target-arrow-color": P.cite } },
      { selector: "node.sel", style: { "border-width": 4, "border-color": P.accent, "z-index": 30 } }
    ];
  }
  function renderDebugGraph(n) {
    var host = document.getElementById("cyDebug");
    if (!host) return;
    var hint = document.getElementById("dbgHint");
    var ids = {};
    ids[n.id] = 1;
    deps(n).forEach(function (d) { ids[d] = 1; });
    (dependents[n.id] || []).forEach(function (d) { ids[d] = 1; });
    refNodes(n).forEach(function (r) { ids[r.id] = 1; });
    (citersByRef[n.id] || []).forEach(function (c) { ids[c] = 1; });
    var els = [], seen = {};
    Object.keys(ids).forEach(function (id) {
      var x = byId[id];
      if (!x) return;
      var sz = nodeSize(x);
      els.push({ group: "nodes", data: { id: x.id, kind: x.kind, dstatus: dispStatus(x), w: Math.min(sz.w, 150), h: 28, labelHtml: renderMath(shortLabel(x)), isRef: x.kind === "reference" } });
    });
    Object.keys(ids).forEach(function (id) {
      var x = byId[id];
      if (!x) return;
      deps(x).forEach(function (d) {
        if (!ids[d]) return;
        var eid = "d:" + d + "->" + id;
        if (seen[eid]) return;
        seen[eid] = 1;
        els.push({ group: "edges", data: { id: eid, source: d, target: id, kind: "dep" }, classes: "dep" });
      });
      refNodes(x).forEach(function (rn) {
        if (!ids[rn.id]) return;
        var eid = "c:" + rn.id + "->" + id;
        if (seen[eid]) return;
        seen[eid] = 1;
        els.push({ group: "edges", data: { id: eid, source: rn.id, target: id, kind: "cite" }, classes: "cite" });
      });
    });
    if (hint) hint.innerHTML = '<div class="lg"><span><i style="background:var(--def)"></i>depends on (' + deps(n).length + ')</span><span><i style="background:var(--accent)"></i>current</span><span><i style="background:var(--warn)"></i>used by (' + (dependents[n.id] || []).length + ')</span><span><i style="background:var(--ref)"></i>references (' + refNodes(n).length + ')</span></div>' +
      (BP[n.id] ? "Breakpoint set on this step." : "Double-click a step to set a breakpoint; Run jumps to the next one.");
    if (typeof window.cytoscape !== "function") return;
    if (!cyDebug) {
      cyDebug = window.cytoscape({ container: host, elements: els, style: debugStyle(), layout: { name: "preset" }, minZoom: 0.15, maxZoom: 1.6, boxSelectionEnabled: false });
      if (cyDebug.nodeHtmlLabel) {
        cyDebug.nodeHtmlLabel([{ query: "node", tpl: function (d) { return '<div class="ax-node' + (d.isRef ? " ref" : "") + '" data-id="' + esc(d.id) + '">' + d.labelHtml + "</div>"; } }], { enablePointerEvents: false });
      }
      cyDebug.on("tap", "node", function (evt) { setCur(evt.target.id()); });
      window.__cyDebug = cyDebug;
    } else {
      cyDebug.elements().remove();
      cyDebug.add(els);
    }
    cyDebug.resize();
    try {
      cyDebug.layout({ name: (window.cytoscapeDagre ? "dagre" : "breadthfirst"), rankDir: "LR", nodeSep: 18, rankSep: 90, padding: 16, fit: true, animate: false }).run();
    } catch (e) {
      try { cyDebug.layout({ name: "breadthfirst", directed: true, padding: 16 }).run(); } catch (e2) { /* ignore */ }
    }
    var sn = cyDebug.$id(n.id);
    if (cyDebug.zoom() > 1.05) { cyDebug.zoom(1.05); cyDebug.center(); }
    else if (cyDebug.zoom() < 0.45 && sn.length) { cyDebug.zoom(0.78); cyDebug.center(sn); }
    if (sn.length) sn.addClass("sel");
  }
  function renderDebug() {
    var n = byId[cur];
    if (!n) return;
    renderSteps();
    document.getElementById("details").innerHTML = dbgDetailHtml(n);
    renderDebugGraph(n);
    var bpBtn = document.querySelector('[data-dbg="bp"]');
    if (bpBtn) bpBtn.classList.toggle("on", !!BP[cur]);
  }
  function setCur(id) {
    if (!byId[id]) return;
    cur = id;
    state.node = id;
    renderDebug();
    syncHash();
  }
  function stepDebug(delta) {
    var i = ORDER.findIndex(function (x) { return x.id === cur; });
    var j = Math.max(0, Math.min(ORDER.length - 1, i + delta));
    setCur(ORDER[j].id);
  }
  function debugAction(act) {
    if (act === "next") return stepDebug(1);
    if (act === "prev") return stepDebug(-1);
    if (act === "reset") return setCur(ORDER[0].id);
    if (act === "into") { var d = deps(byId[cur])[0]; if (d) setCur(d); return; }
    if (act === "out") { var u = (dependents[cur] || [])[0]; if (u) setCur(u); return; }
    if (act === "bp") { if (BP[cur]) delete BP[cur]; else BP[cur] = 1; renderDebug(); return; }
    if (act === "run") {
      var i = ORDER.findIndex(function (x) { return x.id === cur; });
      for (var k = i + 1; k < ORDER.length; k++) if (BP[ORDER[k].id]) { setCur(ORDER[k].id); return; }
      for (var j = 0; j < i; j++) if (BP[ORDER[j].id]) { setCur(ORDER[j].id); return; }
      var hint = document.getElementById("dbgHint");
      if (hint) {
        hint.innerHTML = "<b>No breakpoint set.</b> Double-click a step in the list, or press b on a step, to set one.";
        setTimeout(function () { if (hint && hint.isConnected && byId[cur]) renderDebugGraph(byId[cur]); }, 1800);
      }
      return;
    }
    if (act === "graph") { setView("graph"); selectNode(cur, { center: true }); return; }
  }

  /* ---------- views, facets, stats ---------- */
  function syncInspector() {
    var show = !!state.node && state.view !== "debugger";
    var insp = document.getElementById("inspector");
    if (insp) insp.hidden = !show;
    var lay = document.getElementById("layout");
    if (lay) lay.classList.toggle("insp-open", show);
    if (show) renderInspector();
  }
  function setView(v) {
    state.view = v;
    ["graph", "cards", "debugger"].forEach(function (x) {
      var sec = document.getElementById(x === "graph" ? "viewGraph" : x === "cards" ? "viewCards" : "viewDebug");
      if (sec) sec.hidden = x !== v;
      var tab = document.getElementById(x === "graph" ? "tabGraph" : x === "cards" ? "tabCards" : "tabDebug");
      if (tab) tab.classList.toggle("on", x === v);
    });
    var gbar = document.getElementById("gbar");
    if (gbar) gbar.style.display = v === "graph" ? "flex" : "none";
    var ss = document.getElementById("sortSel");
    if (ss) { ss.hidden = v !== "cards"; ss.value = state.sort; }
    if (v === "graph") { if (!GRAPH_BUILT) initGraph(); else if (cy) { cy.resize(); drawMinimap(); applyLabelDim(); } if (state.node) applyHighlight(); }
    if (v === "cards") { renderCards(); renderCardsSelection(); }
    if (v === "debugger") { if (state.node && byId[state.node]) cur = state.node; renderDebug(); }
    syncInspector();
    syncHash();
  }
  function facetRow(group, value, label, count, checked, dotCls) {
    return '<label class="frow"><input type="checkbox" data-facet="' + group + '" data-value="' + esc(value) + '"' + (checked ? " checked" : "") + ">" +
      (dotCls ? '<span class="sdot ' + dotCls + '"></span>' : "") +
      '<span class="fname" title="' + esc(label) + '">' + esc(label) + '</span><span class="fcount">' + count + "</span></label>";
  }
  function renderFacets() {
    var host = document.getElementById("facets");
    if (!host) return;
    var kc = {}, sc = {};
    NODES.forEach(function (n) {
      kc[n.kind] = (kc[n.kind] || 0) + 1;
      var s = dispStatus(n); sc[s] = (sc[s] || 0) + 1;
    });
    var html = '<button type="button" class="facets-close" data-closefacets="1">× Close filters</button><h4>Kind</h4>';
    KIND_ORDER.forEach(function (k) { if (kc[k]) html += facetRow("kind", k, k, kc[k], !!state.kinds[k]); });
    Object.keys(kc).forEach(function (k) { if (KIND_ORDER.indexOf(k) < 0) html += facetRow("kind", k, k, kc[k], !!state.kinds[k]); });
    html += '<h4>Status</h4><div class="facet-hint">Definitions show as <i>defined</i>; references as <i>cited</i>. They are not proved theorems.</div>';
    STATUS_ORDER.forEach(function (s) {
      if (!sc[s]) return;
      html += facetRow("status", s, s, sc[s], !!state.statuses[s], "sd-" + statusClass(s));
    });
    html += '<h4>Requires</h4>' + facetRow("quick", "lean", "Has a Lean reference", NODES.filter(function (n) { return !!n.lean; }).length, state.hasLean);
    var refs = NODES.filter(function (n) { return n.kind === "reference"; }).sort(function (a, b) { return ((citersByRef[b.id] || []).length) - ((citersByRef[a.id] || []).length); });
    html += '<h4>References <button type="button" data-clearrefs="1" style="display:' + (Object.keys(state.refs).length ? "inline" : "none") + '">clear</button></h4>';
    html += '<div class="reflist">' + refs.map(function (r) {
      return facetRow("ref", r.key || r.id, (r.key || r.name || r.id) + " (" + (citersByRef[r.id] || []).length + ")", "", !!state.refs[r.key || r.id] || !!state.refs[r.id]);
    }).join("") + "</div>";
    html += '<button class="clearall" type="button" data-clearall="1">Clear all filters</button>';
    html += '<div class="credit">Supported by <a href="https://os.openmathmodel.org" target="_blank" rel="noopener">Open Math Model</a> (OMM)<br>team 1337_M4th</div>';
    host.innerHTML = html;
  }
  function renderStats() {
    var host = document.getElementById("statsbar");
    if (!host) return;
    var res = NODES.filter(isResult);
    var proved = res.filter(function (n) { return n.status === "proved" || n.status === "checked"; }).length;
    var open = NODES.filter(function (n) { return dispStatus(n) === "open"; }).length;
    var missing = NODES.filter(function (n) { return dispStatus(n) === "missing"; }).length;
    var refuted = NODES.filter(function (n) { return dispStatus(n) === "refuted"; }).length;
    var refs = NODES.filter(function (n) { return n.kind === "reference"; }).length;
    var depEdges = 0, citeEdges = 0;
    NODES.forEach(function (n) { depEdges += deps(n).length; citeEdges += refNodes(n).length; });
    var leanCount = NODES.filter(function (n) { return !!n.lean; }).length;
    function stat(label, val, cls, active, attr) {
      return '<li class="stat ' + (cls || "") + (active ? " on" : "") + '"' + (attr ? " " + attr : "") + "><b>" + val + "</b> " + esc(label) + "</li>";
    }
    host.innerHTML =
      stat("nodes", NODES.length, "plain") +
      stat("proved / checked results", proved, "s-ok", false, 'data-stat="proved"') +
      stat("open", open, "s-open", Object.keys(state.statuses).length === 1 && state.statuses.open, 'data-stat="open"') +
      stat("missing", missing, "s-warn", Object.keys(state.statuses).length === 1 && state.statuses.missing, 'data-stat="missing"') +
      stat("refuted", refuted, "s-bad", Object.keys(state.statuses).length === 1 && state.statuses.refuted, 'data-stat="refuted"') +
      stat("references", refs, "s-ref", Object.keys(state.kinds).length === 1 && state.kinds.reference, 'data-stat="references"') +
      stat("with Lean reference", leanCount, "plain", false, 'data-stat="lean"') +
      stat("dependency links", depEdges, "plain") +
      stat("citation links", citeEdges, "plain");
  }
  function renderFChips() {
    var host = document.getElementById("fchips");
    if (!host) return;
    var chips = [];
    if (state.q) chips.push('<span class="fchip" data-rm="q">search: ' + esc(trunc(state.q)) + " ×</span>");
    Object.keys(state.kinds).forEach(function (k) { chips.push('<span class="fchip" data-rm="kind" data-value="' + esc(k) + '">kind: ' + esc(k) + " ×</span>"); });
    Object.keys(state.statuses).forEach(function (k) { chips.push('<span class="fchip" data-rm="status" data-value="' + esc(k) + '">status: ' + esc(k) + " ×</span>"); });
    Object.keys(state.refs).forEach(function (k) { chips.push('<span class="fchip" data-rm="ref" data-value="' + esc(k) + '">ref: ' + esc(k) + " ×</span>"); });
    if (state.hasLean) chips.push('<span class="fchip" data-rm="lean">has Lean ×</span>');
    host.innerHTML = chips.join("");
  }
  function renderCounts() {
    var list = filteredNodes();
    var rc = document.getElementById("resCount");
    if (rc) rc.textContent = String(list.length);
    var fi = document.getElementById("filterinfo");
    if (fi) fi.innerHTML = activeFilterCount() ? "<b>" + list.length + "</b> of " + NODES.length + " nodes" : "";
    var empty = document.getElementById("empty");
    if (empty) empty.hidden = list.length > 0;
    renderStats();
    renderFChips();
  }
  function refresh() {
    renderCounts();
    renderFacets();
    if (state.view === "graph") { applyGraphFilters(); }
    else if (state.view === "cards") renderCards();
    else if (state.view === "debugger") renderDebug();
    var searchEl = document.getElementById("search");
    if (searchEl) searchEl.value = state.q;
    var clearEl = document.getElementById("clearSearch");
    if (clearEl) clearEl.style.display = state.q ? "block" : "none";
    syncHash();
  }
  function clearAll() {
    state.kinds = {}; state.statuses = {}; state.refs = {}; state.hasLean = false; state.q = "";
    refresh();
  }

  /* ---------- target chip, legend, theme ---------- */
  function renderTarget() {
    var el = document.getElementById("targetChip");
    if (!el) return;
    var conj = byId["conj_wilf"] || NODES.filter(function (n) { return n.kind === "conjecture"; }).sort(function (a, b) { return (a.status === "open" ? 0 : 1) - (b.status === "open" ? 0 : 1); })[0];
    if (!conj) { el.style.display = "none"; return; }
    var st = dispStatus(conj);
    el.className = "target-chip t-" + (st === "open" ? "open" : statusClass(st));
    el.innerHTML = '<span class="dot"></span>Target: ' + renderMath(conj.name || conj.id) + " · " + esc(st);
    el.title = "Main target of this path. Status: " + st + ". Click to inspect the node and its missing dependencies.";
    el.onclick = function () { setView("graph"); selectNode(conj.id, { center: true }); };
  }
  function renderLegend() {
    var el = document.getElementById("legend");
    if (!el) return;
    el.innerHTML = '<div class="lg">' +
      '<span><i class="sd-ok" style="background:var(--ok)"></i>proved / checked</span>' +
      '<span><i style="background:var(--open)"></i>open</span>' +
      '<span><i style="background:var(--bad)"></i>refuted</span>' +
      '<span><i style="background:var(--warn)"></i>missing</span>' +
      '<span><i style="background:var(--def)"></i>defined</span>' +
      '<span><i style="background:var(--ref)"></i>reference</span>' +
      "</div>" +
      '<div class="edge"><span class="eline"></span>dependency (depends on)</div>' +
      '<div class="edge"><span class="eline dash"></span>citation (reference cited by result)</div>' +
      '<div style="opacity:.75">wheel: zoom · drag: pan · click: select · double-click: focus</div>';
  }
  function applyTheme() {
    document.documentElement.dataset.theme = THEME;
    var b = document.getElementById("themeBtn");
    if (b) b.textContent = THEME === "dark" ? "☀" : "☾";
    // Rebuild the Cytoscape instances with the new palette: a live restyle
    // reprocesses the HTML label overlay and leaves the canvas glitched.
    var hadDebug = !!cyDebug;
    if (cyDebug) { try { cyDebug.destroy(); } catch (e) { /* ignore */ } cyDebug = null; }
    if (cy) { try { cy.destroy(); } catch (e) { /* ignore */ } cy = null; GRAPH_BUILT = false; window.__cy = null; }
    if (state.view === "graph" && document.readyState !== "loading" && document.getElementById("viewGraph") && !document.getElementById("viewGraph").hidden) initGraph();
    if (hadDebug && state.view === "debugger" && byId[cur]) renderDebugGraph(byId[cur]);
    drawMinimap();
  }

  /* ---------- search suggestions ---------- */
  var suggList = [], suggIndex = -1;
  function suggestMatches(q) {
    q = q.toLowerCase();
    if (!q) return [];
    var scored = [];
    NODES.forEach(function (n) {
      var nm = String(n.name || n.key || n.title || n.id).toLowerCase();
      var hay = [n.id, n.name, n.statement, n.key, n.title, n.lean, n.task].join(" ").toLowerCase();
      var s = -1;
      if (nm.indexOf(q) === 0) s = 0;
      else if (nm.indexOf(q) >= 0) s = 1;
      else if (String(n.key || "").toLowerCase().indexOf(q) >= 0 || n.id.toLowerCase().indexOf(q) >= 0) s = 2;
      else if (hay.indexOf(q) >= 0) s = 3;
      if (s >= 0) scored.push([s, n]);
    });
    scored.sort(function (a, b) { return a[0] - b[0] || topoIdx(a[1]) - topoIdx(b[1]); });
    return scored.slice(0, 8).map(function (x) { return x[1]; });
  }
  function updateSuggest() {
    var el = document.getElementById("suggest");
    var input = document.getElementById("search");
    if (!el || !input) return;
    var q = (input.value || "").trim();
    suggList = suggestMatches(q);
    suggIndex = -1;
    if (!q) { el.hidden = true; el.innerHTML = ""; return; }
    if (!suggList.length) { el.innerHTML = '<div class="sg-empty">No matching node</div>'; el.hidden = false; return; }
    el.innerHTML = suggList.map(function (n) {
      var st = dispStatus(n);
      return '<div class="sg" role="option" data-sugg="' + esc(n.id) + '"><span class="sg-dot sd-' + statusClass(st) + '"></span><span class="pill kind">' + esc(n.kind) + '</span><span class="sg-name">' + renderMath(n.name || n.key || n.title || n.id) + '</span><span class="sg-id">' + esc(n.id) + "</span></div>";
    }).join("");
    el.hidden = false;
  }
  function hideSuggest() {
    var el = document.getElementById("suggest");
    if (el) { el.hidden = true; }
    suggIndex = -1;
  }
  function setSuggActive(i) {
    if (!suggList.length) return;
    suggIndex = (i + suggList.length) % suggList.length;
    var el = document.getElementById("suggest");
    if (!el) return;
    var rows = el.querySelectorAll(".sg");
    for (var j = 0; j < rows.length; j++) rows[j].classList.toggle("active", j === suggIndex);
    if (rows[suggIndex] && rows[suggIndex].scrollIntoView) rows[suggIndex].scrollIntoView({ block: "nearest" });
  }
  function pickSuggestion(id) {
    var input = document.getElementById("search");
    state.q = input ? input.value.trim() : "";
    hideSuggest();
    refresh();
    if (state.view === "graph" && cy) {
      cy.one("layoutstop", function () { selectNode(id, { center: true, animate: false }); });
    } else {
      selectNode(id, { center: false });
    }
  }

  /* ---------- events ---------- */
  var searchTimer = null;
  function bindEvents() {
    var searchEl = document.getElementById("search");
    if (searchEl) {
      searchEl.addEventListener("input", function () {
        updateSuggest();
        clearTimeout(searchTimer);
        searchTimer = setTimeout(function () {
          state.q = searchEl.value.trim();
          var ce = document.getElementById("clearSearch");
          if (ce) ce.style.display = state.q ? "block" : "none";
          refresh();
        }, 140);
      });
      searchEl.addEventListener("keydown", function (ev) {
        var el = document.getElementById("suggest");
        var open = el && !el.hidden;
        if (ev.key === "ArrowDown" && open) { ev.preventDefault(); setSuggActive(suggIndex + 1); }
        else if (ev.key === "ArrowUp" && open) { ev.preventDefault(); setSuggActive(suggIndex - 1); }
        else if (ev.key === "Enter") {
          ev.preventDefault();
          if (open && suggList.length) pickSuggestion(suggList[suggIndex >= 0 ? suggIndex : 0].id);
          else {
            var list = filteredNodes();
            if (list.length) { state.q = searchEl.value.trim(); selectNode(list[0].id, { center: state.view === "graph" }); }
          }
        } else if (ev.key === "Escape") {
          if (open) { hideSuggest(); }
          else { searchEl.value = ""; state.q = ""; refresh(); searchEl.blur(); }
        }
      });
    }
    var clearSearch = document.getElementById("clearSearch");
    if (clearSearch) clearSearch.addEventListener("click", function () {
      state.q = ""; var s = document.getElementById("search"); if (s) { s.value = ""; s.focus(); } hideSuggest(); refresh();
    });
    document.addEventListener("mousedown", function (ev) { if (ev.target && ev.target.closest && ev.target.closest("#suggest")) ev.preventDefault(); });
    document.addEventListener("click", function (ev) {
      var sg = ev.target && ev.target.closest ? ev.target.closest("[data-sugg]") : null;
      if (sg) { pickSuggestion(sg.getAttribute("data-sugg")); return; }
      var sw = ev.target && ev.target.closest ? ev.target.closest(".searchwrap") : null;
      if (!sw) hideSuggest();
    });
    document.getElementById("themeBtn").addEventListener("click", function () {
      THEME = THEME === "dark" ? "light" : "dark";
      try { localStorage.setItem("axiom-theme", THEME); } catch (e) { /* ignore */ }
      applyTheme();
    });
    document.querySelectorAll(".tab").forEach(function (tab) {
      tab.addEventListener("click", function () { setView(tab.getAttribute("data-view")); });
    });
    var layoutSel = document.getElementById("layoutSel");
    if (layoutSel) {
      layoutSel.value = state.layout;
      layoutSel.addEventListener("change", function () { state.layout = layoutSel.value; runLayout(true); syncHash(); });
    }
    document.getElementById("relayoutBtn").addEventListener("click", function () { runLayout(true); });
    document.getElementById("fitBtn").addEventListener("click", function () { if (cy) { cy.fit(undefined, 30); drawMinimap(); } });
    document.getElementById("zoomIn").addEventListener("click", function () { if (cy) { cy.zoom({ level: cy.zoom() * 1.25, renderedPosition: { x: cy.width() / 2, y: cy.height() / 2 } }); drawMinimap(); } });
    document.getElementById("zoomOut").addEventListener("click", function () { if (cy) { cy.zoom({ level: cy.zoom() / 1.25, renderedPosition: { x: cy.width() / 2, y: cy.height() / 2 } }); drawMinimap(); } });
    document.getElementById("labelsBtn").addEventListener("click", function () {
      state.labels = !state.labels;
      this.classList.toggle("on", state.labels);
      applyLabelDim();
    });
    document.getElementById("citeBtn").addEventListener("click", function () {
      state.citations = !state.citations;
      this.classList.toggle("on", state.citations);
      toggleCitations();
    });
    var refsBtn = document.getElementById("refsBtn");
    if (refsBtn) {
      refsBtn.classList.toggle("on", state.showRefs);
      refsBtn.addEventListener("click", function () {
        state.showRefs = !state.showRefs;
        refsBtn.classList.toggle("on", state.showRefs);
        applyGraphFilters();
        syncHash();
      });
    }
    var targetBtn = document.getElementById("targetBtn");
    if (targetBtn) targetBtn.addEventListener("click", function () { setView("graph"); selectNode(targetId(), { center: true }); });
    var sortSel = document.getElementById("sortSel");
    if (sortSel) {
      sortSel.value = state.sort;
      sortSel.addEventListener("change", function () { state.sort = sortSel.value; if (state.view === "cards") renderCards(); syncHash(); });
    }
    var dbgSearch = document.getElementById("dbgSearch");
    if (dbgSearch) dbgSearch.addEventListener("input", function () { state.dbgQuery = dbgSearch.value; renderSteps(); });
    var helpBtn = document.getElementById("helpBtn");
    var helpModal = document.getElementById("helpModal");
    if (helpBtn && helpModal) helpBtn.addEventListener("click", function () { helpModal.hidden = false; });
    if (helpModal) helpModal.addEventListener("click", function (ev) {
      if (ev.target === helpModal || (ev.target.closest && ev.target.closest("[data-help-close]"))) helpModal.hidden = true;
    });
    var mm = document.getElementById("minimap");
    if (mm) mm.addEventListener("click", minimapClick);
    var fb = document.getElementById("facetsBtn");
    if (fb) {
      fb.setAttribute("aria-expanded", "false");
      fb.addEventListener("click", function () {
        var f = document.getElementById("facets");
        setFacets(!(f && f.classList.contains("open")));
      });
    }
    var facetBackdrop = document.getElementById("facetBackdrop");
    if (facetBackdrop) facetBackdrop.addEventListener("click", function () { setFacets(false); });

    document.addEventListener("change", function (ev) {
      var t = ev.target;
      if (!t || !t.getAttribute) return;
      var facet = t.getAttribute("data-facet");
      if (!facet) return;
      var val = t.getAttribute("data-value");
      if (facet === "kind") { if (t.checked) state.kinds[val] = 1; else delete state.kinds[val]; }
      else if (facet === "status") { if (t.checked) state.statuses[val] = 1; else delete state.statuses[val]; }
      else if (facet === "ref") { if (t.checked) state.refs[val] = 1; else delete state.refs[val]; }
      else if (facet === "quick" && val === "lean") state.hasLean = t.checked;
      refresh();
    });
    document.addEventListener("click", function (ev) {
      var t = ev.target;
      if (!t || !t.closest) return;
      var goto = t.closest("[data-goto]");
      if (goto && goto.getAttribute("data-goto")) {
        ev.preventDefault(); ev.stopPropagation();
        selectNode(goto.getAttribute("data-goto"), { center: state.view === "graph" });
        return;
      }
      var item = t.closest("[data-node]");
      if (item) {
        selectNode(item.getAttribute("data-node"), { center: false });
        return;
      }
      var step = t.closest("[data-step]");
      if (step) {
        cur = step.getAttribute("data-step"); state.node = cur; renderDebug(); syncHash();
        return;
      }
      var dbg = t.closest("[data-dbg]");
      if (dbg) { debugAction(dbg.getAttribute("data-dbg")); return; }
      var act = t.closest("[data-act]");
      if (act) {
        var a = act.getAttribute("data-act");
        if (a === "clear") clearSelection();
        else if (a === "focus" && state.node) { setView("graph"); focusNeighborhood(state.node); }
        else if (a === "debugger" && state.node) { setView("debugger"); }
        else if (a === "copylink") {
          if (navigator.clipboard) navigator.clipboard.writeText(location.href).then(function () {
            var orig = act.textContent; act.textContent = "Link copied"; setTimeout(function () { act.textContent = orig; }, 1200);
          });
        }
        return;
      }
      var copy = t.closest("[data-copy]");
      if (copy) {
        var txt = copy.getAttribute("data-copy");
        var orig = copy.textContent;
        if (navigator.clipboard) navigator.clipboard.writeText(txt).then(function () { copy.textContent = "Copied"; setTimeout(function () { copy.textContent = orig; }, 1200); });
        return;
      }
      var stat = t.closest("[data-stat]");
      if (stat) {
        var k = stat.getAttribute("data-stat");
        if (k === "open" || k === "missing" || k === "refuted") {
          state.kinds = {}; state.refs = {};
          var was = Object.keys(state.statuses).length === 1 && state.statuses[k];
          state.statuses = was ? {} : (function () { var o = {}; o[k] = 1; return o; })();
          refresh();
        } else if (k === "references") {
          state.statuses = {};
          var wasR = Object.keys(state.kinds).length === 1 && state.kinds.reference;
          state.kinds = wasR ? {} : { reference: 1 };
          refresh();
        } else if (k === "proved") {
          state.kinds = {}; state.refs = {}; state.statuses = { proved: 1, checked: 1 }; refresh();
        } else if (k === "lean") {
          state.statuses = {}; state.hasLean = !state.hasLean; refresh();
        }
        return;
      }
      var rm = t.closest("[data-rm]");
      if (rm) {
        var kind = rm.getAttribute("data-rm"), val = rm.getAttribute("data-value");
        if (kind === "q") state.q = "";
        else if (kind === "kind") delete state.kinds[val];
        else if (kind === "status") delete state.statuses[val];
        else if (kind === "ref") delete state.refs[val];
        else if (kind === "lean") state.hasLean = false;
        refresh();
        return;
      }
      if (t.closest("[data-closefacets]")) { setFacets(false); return; }
      if (t.closest("[data-clearall]")) { clearAll(); return; }
      if (t.closest("[data-clearrefs]")) { state.refs = {}; refresh(); return; }
    });
    document.addEventListener("dblclick", function (ev) {
      var step = ev.target && ev.target.closest ? ev.target.closest("[data-step]") : null;
      if (!step) return;
      var id = step.getAttribute("data-step");
      if (BP[id]) delete BP[id]; else BP[id] = 1;
      renderSteps();
    });
    document.addEventListener("keydown", function (ev) {
      var tag = (ev.target && ev.target.tagName || "").toLowerCase();
      var typing = tag === "input" || tag === "textarea" || tag === "select";
      var modal = document.getElementById("helpModal");
      if (ev.key === "Escape" && modal && !modal.hidden) { modal.hidden = true; return; }
      if (ev.key === "Escape") { var fEl = document.getElementById("facets"); if (fEl && fEl.classList.contains("open")) { setFacets(false); return; } }
      if (ev.key === "/" && !typing) { ev.preventDefault(); var s = document.getElementById("search"); if (s) s.focus(); return; }
      if (ev.key === "?" && !typing) { ev.preventDefault(); if (modal) modal.hidden = false; return; }
      if (typing) return;
      if (ev.key === "Escape") { if (state.node) clearSelection(); return; }
      if (state.view === "debugger") {
        if (ev.key === "ArrowRight") { ev.preventDefault(); stepDebug(1); return; }
        if (ev.key === "ArrowLeft") { ev.preventDefault(); stepDebug(-1); return; }
        if (ev.key === "ArrowUp") { ev.preventDefault(); debugAction("into"); return; }
        if (ev.key === "ArrowDown") { ev.preventDefault(); debugAction("out"); return; }
        if (ev.key === "b") { debugAction("bp"); return; }
        if (ev.key === "r") { debugAction("run"); return; }
      }
      if (ev.key === "g") setView("graph");
      if (ev.key === "c") setView("cards");
      if (ev.key === "d") setView("debugger");
      if (ev.key === "t") { THEME = THEME === "dark" ? "light" : "dark"; try { localStorage.setItem("axiom-theme", THEME); } catch (e) { /* ignore */ } applyTheme(); }
      if (ev.key === "f" && state.view === "graph" && cy) { cy.fit(undefined, 30); drawMinimap(); }
    });
    window.addEventListener("hashchange", function () {
      var old = JSON.stringify([state.view, state.q, state.kinds, state.statuses, state.refs, state.hasLean, state.node]);
      state.view = "graph"; state.q = ""; state.kinds = {}; state.statuses = {}; state.refs = {}; state.hasLean = false; state.node = null;
      readHash();
      if (old !== JSON.stringify([state.view, state.q, state.kinds, state.statuses, state.refs, state.hasLean, state.node])) {
        setView(state.view); refresh();
        if (state.node) selectNode(state.node, { center: state.view === "graph" });
      }
    });
  }

  /* ---------- boot ---------- */
  function boot() {
    readHash();
    applyTheme();
    syncTopHeight();
    if (typeof ResizeObserver === "function") {
      try {
        var topRo = new ResizeObserver(syncTopHeight);
        var tb = document.querySelector(".topbar"); if (tb) topRo.observe(tb);
        var sb = document.getElementById("statsbar"); if (sb) topRo.observe(sb);
      } catch (e) { /* ignore */ }
    }
    window.addEventListener("resize", debounce(syncTopHeight, 100));
    bindEvents();
    renderTarget();
    renderLegend();
    renderStats();
    renderFacets();
    renderFChips();
    renderCounts();
    if (state.view === "graph") {
      initGraph();
      if (cy) { cy.ready(function () { cy.resize(); drawMinimap(); }); }
    } else if (state.view === "cards") {
      renderCards(); renderCardsSelection();
    } else {
      if (state.node && byId[state.node]) cur = state.node;
      renderDebug();
    }
    var ss0 = document.getElementById("sortSel");
    if (ss0) ss0.value = state.sort;
    var ds0 = document.getElementById("dbgSearch");
    if (ds0 && state.dbgQuery) ds0.value = state.dbgQuery;
    setView(state.view);
    var rc = document.getElementById("resCount");
    if (rc) rc.textContent = String(filteredNodes().length);
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", boot);
  else boot();
})();
