#!/usr/bin/env node
// Check a generated HTML page for horizontal overflow at several viewport widths.
// Usage: node tools/scripts/check-page-layout.mjs <file.html> [--widths 1280,900,640,390]
// Needs Node 22+ (built-in WebSocket) and a google-chrome or chromium binary.
// Exits 0 when every width has document scroll width equal to the viewport and
// no visible element crosses the viewport edge; exits 1 otherwise.

import { spawn, spawnSync } from 'node:child_process';
import { mkdtempSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import path from 'node:path';
import process from 'node:process';
import { pathToFileURL } from 'node:url';

const args = process.argv.slice(2);
if (args.length === 0 || args[0] === '--help' || args[0] === '-h') {
  console.log('usage: node check-page-layout.mjs <file.html> [--widths 1280,900,640,390]');
  process.exit(args.length === 0 ? 2 : 0);
}
const htmlPath = path.resolve(args[0]);
let widths = [1280, 900, 640, 390];
const wi = args.indexOf('--widths');
if (wi >= 0 && args[wi + 1]) {
  widths = args[wi + 1].split(',').map((w) => parseInt(w, 10)).filter((w) => w > 0);
}

const chromeBin = ['google-chrome', 'chromium', 'chromium-browser'].find(
  (name) => spawnSync(name, ['--version'], { stdio: 'ignore' }).status === 0,
) || 'google-chrome';

const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
const profile = mkdtempSync(path.join(tmpdir(), 'check-layout-'));
const port = 9300 + Math.floor(Math.random() * 600);
const chrome = spawn(chromeBin, [
  '--headless=new', '--no-sandbox', '--disable-gpu', '--hide-scrollbars',
  `--remote-debugging-port=${port}`, `--user-data-dir=${profile}`, 'about:blank',
], { stdio: 'ignore' });

let ws;
try {
  let list = [];
  for (let i = 0; i < 60 && list.length === 0; i += 1) {
    try {
      const r = await fetch(`http://127.0.0.1:${port}/json/list`);
      list = await r.json();
    } catch { /* chrome not ready */ }
    if (list.length === 0) await sleep(200);
  }
  const page = list.find((t) => t.type === 'page');
  if (!page) throw new Error('no chrome page target');
  ws = new WebSocket(page.webSocketDebuggerUrl);
  await new Promise((resolve, reject) => {
    ws.addEventListener('open', resolve);
    ws.addEventListener('error', reject);
  });
  let id = 0;
  const pending = new Map();
  ws.addEventListener('message', (ev) => {
    const m = JSON.parse(ev.data);
    if (m.id && pending.has(m.id)) {
      pending.get(m.id)(m);
      pending.delete(m.id);
    }
  });
  const send = (method, params = {}) => new Promise((resolve) => {
    id += 1;
    pending.set(id, resolve);
    ws.send(JSON.stringify({ id, method, params }));
  });
  await send('Page.enable');
  const url = pathToFileURL(htmlPath).href;
  const probe = `(() => {
    const vw = document.documentElement.clientWidth;
    const desc = (el) => {
      let d = el.tagName.toLowerCase() + (el.id ? '#' + el.id : '') +
        (typeof el.className === 'string' && el.className.trim()
          ? '.' + el.className.trim().split(/\\s+/).slice(0, 2).join('.') : '');
      const sec = el.closest('section');
      return sec ? sec.id + ' > ' + d : d;
    };
    const inScroll = (el) => {
      for (let a = el.parentElement; a && a !== document.body; a = a.parentElement) {
        const ox = getComputedStyle(a).overflowX;
        if (['auto', 'scroll', 'hidden', 'clip'].includes(ox)) return true;
      }
      return false;
    };
    const bad = [];
    for (const el of document.querySelectorAll('body *')) {
      if (el.closest('.katex-mathml') || el.closest('svg')) continue;
      const cs = getComputedStyle(el);
      if (cs.display === 'none' || cs.visibility === 'hidden') continue;
      const r = el.getBoundingClientRect();
      if (r.width === 0 && r.height === 0) continue;
      if (inScroll(el)) continue;
      if (r.right > vw + 1 || r.left < -1) {
        bad.push({ why: 'past-viewport', el: desc(el), left: Math.round(r.left), right: Math.round(r.right),
          text: (el.textContent || '').trim().replace(/\\s+/g, ' ').slice(0, 70) });
      } else if (el.children.length === 0 && cs.overflowX === 'visible' &&
                 el.scrollWidth > el.clientWidth + 2 && el.clientWidth > 0) {
        bad.push({ why: 'content-spill', el: desc(el), sw: el.scrollWidth, cw: el.clientWidth,
          text: (el.textContent || '').trim().replace(/\\s+/g, ' ').slice(0, 70) });
      }
    }
    return { vw, docSW: document.documentElement.scrollWidth, bad: bad.slice(0, 20), n: bad.length };
  })()`;

  let failed = false;
  for (const w of widths) {
    await send('Emulation.setDeviceMetricsOverride', {
      width: w, height: 900, deviceScaleFactor: 1, mobile: false,
    });
    await send('Page.navigate', { url });
    await sleep(1800);
    const r = await send('Runtime.evaluate', { expression: probe, returnByValue: true });
    const v = r.result?.result?.value;
    if (!v) {
      console.log(`FAIL width=${w}: probe returned no value`);
      failed = true;
      continue;
    }
    const ok = v.docSW === v.vw && v.n === 0;
    if (ok) {
      console.log(`PASS width=${w} scrollWidth=${v.docSW}`);
    } else {
      failed = true;
      console.log(`FAIL width=${w} viewport=${v.vw} scrollWidth=${v.docSW} offenders=${v.n}`);
      for (const b of v.bad) {
        console.log(`  ${b.why} ${b.el} left=${b.left ?? ''} right=${b.right ?? ''} sw=${b.sw ?? ''} cw=${b.cw ?? ''} ${b.text}`);
      }
    }
  }
  process.exitCode = failed ? 1 : 0;
} catch (err) {
  console.error(`check-page-layout: ${err.message}`);
  process.exitCode = 2;
} finally {
  try { ws?.close(); } catch { /* ignore */ }
  try { chrome.kill(); } catch { /* ignore */ }
  await sleep(200);
  try { rmSync(profile, { recursive: true, force: true }); } catch { /* ignore */ }
}
