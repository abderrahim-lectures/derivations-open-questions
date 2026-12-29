"""Text, mathematics and table rendering."""
from __future__ import annotations

import html
import json
import re
import subprocess

from site_data import KATEX_JS, MATH_RE


def esc(s: str) -> str:
    return html.escape(s, quote=True)


def collect_math(texts):
    out = []
    for t in texts:
        for m in MATH_RE.finditer(t):
            out.append([m.group(1) if m.group(1) is not None else m.group(2),
                        m.group(1) is not None])
    return out


def render_all(formulas):
    if not formulas:
        return []
    node_src = r"""
const katex = require(process.argv[1]);
let data = '';
process.stdin.on('data', c => data += c);
process.stdin.on('end', () => {
  const items = JSON.parse(data);
  const out = items.map(([tex, display]) => {
    try { return katex.renderToString(tex, {displayMode: display, throwOnError: false, strict: 'ignore', trust: false}); }
    catch (e) { return '<code>' + String(tex).replace(/[&<>]/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;'}[c])) + '</code>'; }
  });
  process.stdout.write(JSON.stringify(out));
});
"""
    p = subprocess.run(["node", "-e", node_src, str(KATEX_JS)],
                       input=json.dumps(formulas), capture_output=True, text=True)
    if p.returncode != 0:
        raise SystemExit("node katex failed: " + p.stderr[:500])
    return json.loads(p.stdout)


def md_text(seg: str) -> str:
    seg = esc(seg)
    seg = seg.replace("--", "–")
    seg = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", seg)
    seg = re.sub(r"(?<!\*)\*([^*\n]+)\*(?!\*)", r"<em>\1</em>", seg)
    seg = re.sub(r"`([^`]+)`", r"<code>\1</code>", seg)
    return seg


def render_mixed(text: str, cache: dict) -> str:
    math_parts = []

    def mask(match):
        math_parts.append(match.group(0))
        return f"\x00{len(math_parts) - 1}\x00"

    out = md_text(MATH_RE.sub(mask, text))
    for i, formula in enumerate(math_parts):
        display = formula.startswith("$$")
        tex = formula[2:-2] if display else formula[1:-1]
        h = cache.get((tex, display), esc(tex))
        html_formula = ('<div class="math-display">' + h + "</div>") if display else h
        out = out.replace(f"\x00{i}\x00", html_formula)
    return out.strip()


def plain_text(text: str) -> str:
    """Turn a register statement into readable text for titles and JSON-LD."""
    text = re.sub(r"\*\*(.+?)\*\*", r"\1", text)
    text = re.sub(r"(?<!\*)\*([^*\n]+)\*(?!\*)", r"\1", text)
    text = re.sub(r"`([^`]+)`", r"\1", text)
    text = re.sub(r"\\(?:operatorname|mathrm|text|mathcal)\s*\{([^{}]*)\}", r"\1", text)
    for letter, symbol in (("F", "𝔽"), ("R", "ℝ"), ("C", "ℂ"), ("Q", "ℚ"), ("Z", "ℤ")):
        text = re.sub(r"(?:\\mathbb|\bmathbb)\s*\{?" + letter + r"\}?", symbol, text)
    replacements = {
        r"\dim": "dim", r"\ker": "ker", r"\oplus": "⊕", r"\otimes": "⊗",
        r"\times": "×", r"\ge": "≥", r"\le": "≤", r"\to": "→",
        r"\Rightarrow": "⇒", r"\lambda": "λ", r"\varphi": "φ", r"\alpha": "α",
        r"\beta": "β", r"\tau": "τ", r"\pi": "π", r"\infty": "∞",
    }
    for source, replacement in replacements.items():
        text = text.replace(source, replacement)
    text = re.sub(r"\\([A-Za-z]+)", r"\1", text)
    text = text.replace("{", "").replace("}", "").replace("\\", "")
    text = text.replace("$", "").replace("_", "").replace("^", "")
    return re.sub(r"\s+", " ", text).strip()


def table(headers: list[str], rows: list[list[str]], cls: str = "tbl") -> str:
    th = "".join(f"<th>{h}</th>" for h in headers)
    trs = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in rows)
    return (f'<div class="table-wrap"><table class="{cls}"><thead><tr>{th}</tr>'
            f'</thead><tbody>{trs}</tbody></table></div>')


def check_katex_output(page: str, label: str) -> None:
    control = [c for c in page if ord(c) < 32 and c not in "\n\r\t"]
    if control:
        raise SystemExit(f"make_site: {len(control)} control character(s) in {label}")
    bad = page.count("katex-error") + page.count('<mspace linebreak="newline"></mspace>')
    if bad:
        raise SystemExit(f"make_site: {bad} KaTeX error(s) in {label}")
