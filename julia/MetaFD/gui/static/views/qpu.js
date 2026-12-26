// Photonic QPU timeline: control signals of the clocked one-way processor (scripts/99_qpuclock.jl, src/qpuclock.jl).
// Reads the binary event file (.qpue) or the TSV table in the browser; the server checks a file by replaying it.
import { api, post, h, clear, toast, tabs, numField, fmt } from '../app.js';
import { table } from '../plot.js';

const NAMES = ['', 'NODE', 'LINK', 'HERALD', 'PHASE', 'READ', 'CLICK', 'READZ', 'CLICKZ', 'BIT', 'SPARE', 'BOND', 'GONE'];
const NODE = 1, LINK = 2, HERALD = 3, PHASE = 4, READ = 5, CLICK = 6, READZ = 7, CLICKZ = 8, BIT = 9, SPARE = 10, BOND = 11, GONE = 12, NONE = 0xffff;
const COL = { ok: '#3ecf8e', retry: '#f0b429', phase: '#5aa9ff', read: '#b48cff', bit: '#d9dee6', node: '#8b95a5' };
const MAXN = 300000;

/** Binary event file -> {events, lanes, MHz, meta}. Layout: see write_events in src/qpuclock.jl. */
export function parseBinary(buf) {
  const d = new DataView(buf), te = new TextDecoder();
  if (buf.byteLength < 32 || te.decode(new Uint8Array(buf, 0, 8)) !== 'QPUEVT01') throw new Error('not a QPU event file');
  const rec = d.getUint32(8, true), lanes = d.getUint32(12, true), n = Number(d.getBigUint64(16, true)), MHz = d.getUint32(24, true), ml = d.getUint32(28, true);
  if (rec !== 40 || buf.byteLength !== 32 + ml + 40 * n) throw new Error('QPU event file: wrong length');
  if (n > MAXN) throw new Error(`more than ${MAXN} events`);
  const events = new Array(n);
  for (let i = 0, o = 32 + ml; i < n; i++, o += 40) {
    events[i] = { cycle: Number(d.getBigUint64(o, true)), phase: d.getFloat64(o + 8, true), node: d.getUint32(o + 16, true), node2: d.getUint32(o + 20, true), step: d.getUint32(o + 24, true), lane: d.getUint16(o + 28, true),
      lane2: d.getUint16(o + 30, true), tile: d.getUint16(o + 32, true), try: d.getUint16(o + 34, true), dac: d.getUint16(o + 36, true), type: d.getUint8(o + 38), result: d.getUint8(o + 39) };
  }
  return { events, lanes, MHz, meta: JSON.parse(te.decode(new Uint8Array(buf, 32, ml)) || '{}') };
}
/** TSV table -> the same. */
export function parseTSV(txt) {
  const L = txt.trimEnd().split(/\r?\n/), m = /lanes (\d+); clock_MHz (\d+)/.exec(L[0] || '');
  if (!m || !(L[2] || '').startsWith('cycle\t')) throw new Error('not a QPU event table');
  if (L.length - 3 > MAXN) throw new Error(`more than ${MAXN} events`);
  const u = (x) => (x === '-' ? NONE : Number(x));
  const events = L.slice(3).map((l, i) => {
    const f = l.split('\t'), type = NAMES.indexOf(f[2]);
    if (f.length !== 13 || type < 1) throw new Error(`event table: line ${i + 4}`);
    return { cycle: Number(f[0]), type, lane: u(f[3]), lane2: u(f[4]), node: Number(f[5]), node2: Number(f[6]), tile: u(f[7]), try: Number(f[8]), phase: Number(f[9]), dac: Number(f[10]), result: Number(f[11]), step: Number(f[12]) };
  });
  return { events, lanes: Number(m[1]), MHz: Number(m[2]), meta: JSON.parse((L[1] || '').replace('# meta ', '') || '{}') };
}
const b64buf = (s) => Uint8Array.from(atob(s), (c) => c.charCodeAt(0)).buffer;
const bufB64 = (b) => { const u = new Uint8Array(b); let s = ''; for (let i = 0; i < u.length; i += 32768) s += String.fromCharCode(...u.subarray(i, i + 32768)); return btoa(s); };
const save = (data, name, type) => { const a = h('a', { href: URL.createObjectURL(new Blob([data], { type })), download: name }); a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 5000); };
const stat = (k, v, s) => h('div', { class: 'card stat' }, h('div', { class: 'k' }, k), h('div', { class: 'v' }, v), s ? h('div', { class: 's' }, s) : null);
const badge = (ok, t) => h('span', { class: 'badge ' + (ok ? 'ok' : 'bad') }, t);

function describe(e) {
  const ph = `${e.phase.toFixed(5)} rad, DAC 0x${e.dac.toString(16).padStart(4, '0')}`;
  switch (e.type) {
    case NODE: return `node ${e.node} (${e.try} photons) is switched to lane ${e.lane}`;
    case LINK: return `try ${e.try}: photons of nodes ${e.node} and ${e.node2} enter link tile ${e.tile}`;
    case HERALD: return e.result === 127 ? `link of leaves ${e.node}, ${e.node2}: a click is missing, photon lost` : `link of nodes ${e.node}, ${e.node2}: click pattern ${e.result & 127}, ${e.result >= 128 ? 'linked' : 'not linked, try again'}`;
    case PHASE: return `read tile ${e.tile} set to ${ph} for node ${e.node}`;
    case READ: return `photon of node ${e.node} enters read tile ${e.tile}`;
    case CLICK: return `node ${e.node}: detector ${e.result} clicks`;
    case READZ: return `photon of node ${e.node} goes straight to its two detectors`;
    case CLICKZ: return `node ${e.node}: detector ${e.result} clicks`;
    case BOND: return `leaf ${e.node} (${e.try} photons) is joined to node ${e.node2} by a controlled sign`;
    case GONE: return `leaf ${e.node}: ${e.try} photons read or lost before the pair was given up`;
    case SPARE: return `node ${e.node}: its ${e.try} spare photons are read, parity ${e.result}`;
    default: return `lane ${e.lane} reads ${e.result}` + (e.node2 ? `, stored in classical bit ${e.node2 - 1}` : '');
  }
}

/** Logic-analyser view. Rows: link tiles, read tiles, lanes. */
function timeline(run, onpick) {
  const ev = run.events, det = run.meta.detect || 4, set = run.meta.settle || 3, end = (ev.length ? ev[ev.length - 1].cycle : 0) + 2;
  const nl = 1 + ev.reduce((m, e) => ((e.type === LINK) ? Math.max(m, e.tile) : m), -1), nr = 1 + ev.reduce((m, e) => ((e.type === PHASE) ? Math.max(m, e.tile) : m), -1);
  const rows = [...Array.from({ length: nl }, (_, i) => ({ name: `link tile ${i}`, ev: [] })), ...Array.from({ length: nr }, (_, i) => ({ name: `read tile ${i}`, ev: [], ana: true })), ...Array.from({ length: run.lanes }, (_, i) => ({ name: `lane ${i}`, ev: [], lane: true }))];
  const open = new Map();
  ev.forEach((e) => {                                                     // boxes [from, to): an action and the decision that ends it
    const lane = rows[nl + nr + e.lane];
    if (e.type === LINK) { const b = { a: e.cycle, b: e.cycle + det, e, kind: 'retry' }; open.set(e.tile + ':' + (e.cycle + det), b); rows[e.tile].ev.push({ a: e.cycle, b: e.cycle + 1, e, kind: 'retry', of: b }); lane.ev.push(b); if (e.lane2 !== e.lane && rows[nl + nr + e.lane2]) rows[nl + nr + e.lane2].ev.push(b); }
    else if (e.type === HERALD) { const b = open.get(e.tile + ':' + e.cycle); if (b) { b.end = e; if (e.result >= 128) b.kind = 'ok'; } }
    else if (e.type === PHASE) { rows[nl + e.tile].ev.push({ a: e.cycle, b: e.cycle + set + 1, e, kind: 'phase' }); lane.ev.push({ a: e.cycle, b: e.cycle + set, e, kind: 'phase' }); }
    else if (e.type === READ || e.type === READZ) lane.ev.push({ a: e.cycle, b: e.cycle + det, e, kind: 'read' });
    else if (e.type === BIT) lane.ev.push({ a: e.cycle, b: e.cycle + 1, e, kind: 'bit' });
    else if (e.type === NODE) lane.ev.push({ a: e.cycle, b: e.cycle + 1, e, kind: 'node' });
  });
  const LW = 92, RH = 17, HH = 20; let x0 = 0, scale = 8, y0 = 0, pick = null, drag = null, width = 600, height = 400;
  const cv = h('canvas', { class: 'qpu-canvas', tabindex: 0, 'aria-label': 'timeline of control signals; the same events are in the table tab' }), tip = h('div', { class: 'qpu-tip' }), box = h('div', { class: 'qpu-tl' }, cv, tip);
  const clampv = () => { const vis = (width - LW) / scale; x0 = Math.max(0, Math.min(x0, Math.max(0, end - vis * 0.9))); y0 = Math.max(0, Math.min(y0, Math.max(0, rows.length * RH - (height - HH)))); };
  function first(list, c) { let lo = 0, hi = list.length; while (lo < hi) { const m = (lo + hi) >> 1; if (list[m].a < c) lo = m + 1; else hi = m; } return lo; }
  function draw() {
    width = box.clientWidth || 600; height = box.clientHeight || 400; const r = window.devicePixelRatio || 1; if (cv.width !== Math.round(width * r) || cv.height !== Math.round(height * r)) { cv.width = Math.round(width * r); cv.height = Math.round(height * r); }
    clampv(); const g = cv.getContext('2d'); g.setTransform(r, 0, 0, r, 0, 0); g.fillStyle = '#06080a'; g.fillRect(0, 0, width, height); g.font = '10.5px ui-monospace, Menlo, monospace'; g.textBaseline = 'middle';
    const X = (c) => LW + (c - x0) * scale, c1 = x0 + (width - LW) / scale, st = [1, 2, 5].flatMap((k) => Array.from({ length: 8 }, (_, i) => k * 10 ** i)).sort((a, b) => a - b).find((s) => s * scale >= 70) || 1e8;
    g.save(); g.beginPath(); g.rect(LW, 0, width - LW, height); g.clip(); g.strokeStyle = '#1f262f'; g.fillStyle = '#aeb7c4';
    for (let c = Math.ceil(x0 / st) * st; c <= c1; c += st) { g.beginPath(); g.moveTo(X(c), HH); g.lineTo(X(c), height); g.stroke(); g.fillText(String(c), X(c) + 3, 11); }
    g.beginPath(); g.rect(LW, HH, width - LW, height - HH); g.clip();
    for (let i = Math.floor(y0 / RH); i < Math.min(rows.length, Math.ceil((y0 + height - HH) / RH)); i++) {
      const y = HH + i * RH - y0, R = rows[i]; g.strokeStyle = '#161b22'; g.beginPath(); g.moveTo(LW, y + RH - 0.5); g.lineTo(width, y + RH - 0.5); g.stroke(); let last = -1e9;
      const pad = 1 + Math.max(det, set + 1);
      if (R.ana) {                                                        // phase drive: held between settings
        g.strokeStyle = COL.phase; g.beginPath(); let k = Math.max(0, first(R.ev, x0) - 1), up = false; for (; k < R.ev.length && R.ev[k].a <= c1; k++) { const b = R.ev[k], v = y + RH / 2 - (((b.e.phase + 3 * Math.PI) % (2 * Math.PI)) - Math.PI) / Math.PI * 7; if (!up) { g.moveTo(X(b.a), v); up = true; } else g.lineTo(X(b.a), v); g.lineTo(X(Math.min(k + 1 < R.ev.length ? R.ev[k + 1].a : end, c1 + 1)), v); } g.stroke(); continue;
      }
      for (let k = first(R.ev, x0 - pad); k < R.ev.length && R.ev[k].a <= c1; k++) {
        const b = R.ev[k], kind = b.of ? b.of.kind : b.kind, xa = X(b.a), w = Math.max(1, (b.b - b.a) * scale - 1); if (w <= 1 && xa - last < 0.7) continue; last = xa; g.fillStyle = COL[kind];
        if (kind === 'node') { g.fillRect(xa, y + 3, 1.5, RH - 7); } else if (kind === 'retry') { g.globalAlpha = 0.9; g.fillRect(xa, y + RH - 7, w, 3); g.globalAlpha = 1; }      // low bar: failed try; full box: success
        else if (kind === 'bit') { g.fillText(String(b.e.result), xa + 2, y + RH / 2); }
        else { g.fillRect(xa, y + 3, w, RH - 7); if (w > 34) { g.fillStyle = '#06080a'; g.fillText(kind === 'ok' ? 'linked' : kind === 'phase' ? b.e.phase.toFixed(2) : 'read', xa + 3, y + RH / 2); } }
        if (pick && (pick === b.e || pick === b.end)) { g.strokeStyle = '#fff'; g.strokeRect(xa - 1, y + 1.5, w + 2, RH - 4); }
      }
    }
    g.restore(); g.fillStyle = '#161a20'; g.fillRect(0, 0, LW, height); g.fillStyle = '#8b95a5'; g.fillText('cycle', 6, 11); g.save(); g.beginPath(); g.rect(0, HH, LW, height); g.clip();
    for (let i = Math.floor(y0 / RH); i < Math.min(rows.length, Math.ceil((y0 + height - HH) / RH)); i++) { g.fillStyle = rows[i].lane ? '#d9dee6' : '#8b95a5'; g.fillText(rows[i].name, 6, HH + i * RH - y0 + RH / 2); } g.restore();
  }
  let pend = false; const redraw = () => { if (!pend) { pend = true; requestAnimationFrame(() => { pend = false; draw(); }); } };
  const pos = (m) => { const r = cv.getBoundingClientRect(); return [m.clientX - r.left, m.clientY - r.top]; };
  function hit(m) {
    const [x, y] = pos(m); if (x < LW || y < HH) return null; const R = rows[Math.floor((y - HH + y0) / RH)]; if (!R) return null; const c = x0 + (x - LW) / scale, tol = 4 / scale; let best = null, bd = 1e9;
    for (let k = first(R.ev, c - 40 - tol); k < R.ev.length && R.ev[k].a <= c + tol; k++) { const b = R.ev[k], d = c < b.a ? b.a - c : c > b.b ? c - b.b : 0; if (d <= tol && d <= bd) { bd = d; best = b; } } return best;
  }
  const zoom = (f, cx = (width - LW) / 2) => { const c = x0 + cx / scale; scale = Math.max((width - LW) / end * 0.5, Math.min(60, scale * f)); x0 = c - cx / scale; redraw(); };
  cv.addEventListener('wheel', (m) => { m.preventDefault(); const [x] = pos(m); if (m.ctrlKey || m.metaKey) zoom(Math.exp(-m.deltaY * 0.01), x - LW); else { x0 += (m.shiftKey ? m.deltaY : m.deltaX) / scale; if (!m.shiftKey) y0 += m.deltaY; redraw(); } }, { passive: false });
  cv.addEventListener('pointerdown', (m) => { drag = { p: pos(m), x0, y0, moved: false }; cv.setPointerCapture(m.pointerId); });
  cv.addEventListener('pointermove', (m) => {
    const p = pos(m); if (drag) { if (Math.hypot(p[0] - drag.p[0], p[1] - drag.p[1]) > 3) drag.moved = true; if (drag.moved) { x0 = drag.x0 - (p[0] - drag.p[0]) / scale; y0 = drag.y0 - (p[1] - drag.p[1]); redraw(); } return; }
    const b = hit(m); if (!b) { tip.style.display = 'none'; return; } const o = b.of || b; tip.textContent = `cycle ${b.e.cycle}: ${describe(b.e)}` + (o.end ? `; cycle ${o.end.cycle}: ${describe(o.end)}` : ''); tip.style.display = 'block'; tip.style.left = Math.min(p[0] + 12, width - 330) + 'px'; tip.style.top = Math.min(p[1] + 14, height - 50) + 'px';
  });
  cv.addEventListener('pointerup', (m) => { if (drag && !drag.moved) { const b = hit(m); pick = b ? b.e : null; redraw(); if (b) onpick(b.e); } drag = null; });
  cv.addEventListener('pointerleave', () => { tip.style.display = 'none'; });
  cv.addEventListener('keydown', (k) => { const s = (width - LW) / scale * 0.2, a = { ArrowLeft: () => { x0 -= s; }, ArrowRight: () => { x0 += s; }, ArrowUp: () => { y0 -= RH * 3; }, ArrowDown: () => { y0 += RH * 3; }, '+': () => zoom(1.5), '=': () => zoom(1.5), '-': () => zoom(1 / 1.5) }[k.key]; if (a) { k.preventDefault(); a(); redraw(); } });
  new ResizeObserver(redraw).observe(box);
  return { el: box, zoom, fit: () => { x0 = 0; scale = (width - LW) / end; redraw(); }, start: () => { x0 = 0; y0 = 0; scale = 8; redraw(); }, goto: (e) => { pick = e; scale = Math.max(scale, 6); x0 = e.cycle - (width - LW) / scale / 3; const i = e.lane === NONE ? 0 : nl + nr + e.lane; if (i * RH < y0 || i * RH > y0 + height - HH - RH) y0 = i * RH - (height - HH) / 2; redraw(); } };
}

export function create(root) {
  const S = { M: 65536, seed: 1, shots: 200 }, C = { MHz: 1000, detect: 4, settle: 3, route: 1, links: 8, reads: 8 };
  let ex = [], res = null, run = null, chk = null, tl = null, raw = null, page = 0, sel = null, tag = '';
  const ta = h('textarea', { rows: 14, spellcheck: false, 'aria-label': 'OpenQASM 2.0 program' }), pickEx = h('select', { onchange: () => { const e = ex.find((x) => x.name === pickEx.value); if (e) ta.value = e.qasm; } });
  const file = h('input', { type: 'file', accept: '.qpue,.tsv', onchange: () => { if (file.files[0]) load(file.files[0]); file.value = ''; } }), head = h('div', { class: 'qpu-head' });
  const T = tabs([{ id: 'time', label: 'Timeline', render: rTime }, { id: 'events', label: 'Events', render: rEvents }, { id: 'read', label: 'Readout', render: rRead }, { id: 'format', label: 'File format', render: rFormat }]);
  const btn = h('button', { class: 'primary', onclick: go }, 'Run on the QPU');
  root.append(h('div', { class: 'split' }, h('div', { class: 'left qpu-left' }, h('label', null, 'program', pickEx), ta, h('div', { class: 'grid3' }, numField('phase grid M', S, 'M', { step: 4, min: 0, max: 65536, title: 'phases are multiples of 2π/M; 0 = exact; a nonzero phase is never rounded to 0' }), numField('seed', S, 'seed', { step: 1, min: 0 }), numField('shots', S, 'shots', { step: 100, min: 0, max: 5000 })),
    h('h3', null, 'clock (assumed hardware)'), h('div', { class: 'grid3' }, numField('clock', C, 'MHz', { unit: 'MHz', min: 1 }), numField('detector', C, 'detect', { unit: 'cycles', step: 1, min: 1, title: 'photon at the detector to a decision in the controller' }), numField('phase settling', C, 'settle', { unit: 'cycles', step: 1, min: 0 }),
      numField('switch', C, 'route', { unit: 'cycles', step: 1, min: 0 }), numField('link tiles', C, 'links', { step: 1, min: 1, max: 256 }), numField('read tiles', C, 'reads', { step: 1, min: 1, max: 256 })), btn, h('label', null, 'load control signals (.qpue or .tsv)', file)), h('div', { class: 'right' }, head, T.bar, T.body)));

  async function go() {
    btn.disabled = true; btn.textContent = 'running…'; const name = pickEx.value || 'program', ref = ex.find((x) => x.name === name);
    try { res = await post('/api/qpu/run', { qasm: ta.value, name, ...S, clock: C }); tag = ref && ref.qasm === ta.value ? name : ''; raw = { file: res.file }; setRun(parseBinary(b64buf(res.file))); await check(); } catch (e) { toast(String(e.message || e)); } finally { btn.disabled = false; btn.textContent = 'Run on the QPU'; }
  }
  async function load(f) {
    try { const tsv = /\.tsv$/i.test(f.name); const data = tsv ? await f.text() : await f.arrayBuffer(); const r = tsv ? parseTSV(data) : parseBinary(data); raw = tsv ? { tsv: data } : { file: bufB64(data) }; res = null; tag = ''; setRun(r); await check(); } catch (e) { toast(`${f.name}: ${e.message || e}`); }
  }
  function setRun(r) { run = r; chk = null; page = 0; sel = null; tl = null; rHead(); T.show('time'); }
  async function check() { chk = await post('/api/qpu/check', raw); rHead(); T.refresh(); }
  function rHead() {
    clear(head); if (!run) return; const last = run.events.length ? run.events[run.events.length - 1].cycle : 0, tries = run.events.filter((e) => e.type === LINK).length, ok = run.events.filter((e) => e.type === HERALD && e.result >= 128).length;
    head.append(h('div', { class: 'cards' }, stat('qubits', run.lanes, run.meta.name), stat('run time', `${last} cycles`, `${fmt.num(last / run.MHz)} µs at ${run.MHz} MHz`), stat('links', ok, `${tries} tries`), stat('events', run.events.length),
      h('div', { class: 'card stat' }, h('div', { class: 'k' }, 'signals checked alone'), chk ? [badge(chk.timing_ok, chk.timing_ok ? 'timing holds' : `${chk.broken_rules.length} timing faults`), ' ', badge(chk.replay_ok, chk.replay_ok ? 'replay gives the readout' : 'replay fails')] : h('span', { class: 'dim' }, 'checking…'))));
    if (chk && !chk.timing_ok) head.append(h('div', { class: 'err' }, chk.broken_rules.slice(0, 5).join('\n'))); if (chk && chk.replay_error) head.append(h('div', { class: 'err' }, chk.replay_error));
  }
  const key = (c, t) => h('span', null, h('i', { style: { background: c, height: '9px' } }), t);
  function rTime(el) {
    if (!run) { el.append(h('div', { class: 'empty' }, 'Run a program, or load a control file.')); return; }
    if (!tl) tl = timeline(run, (e) => { sel = e; info(); }); const inf = h('div', { class: 'mono qpu-info' }); const info = () => { inf.textContent = sel ? `cycle ${sel.cycle}  ${NAMES[sel.type]}  ${describe(sel)}` : 'Drag or scroll to move, Ctrl/⌘ + wheel to zoom, click an event for its details.'; };
    el.append(h('div', { class: 'row' }, h('button', { onclick: () => tl.zoom(1.6) }, 'Zoom in'), h('button', { onclick: () => tl.zoom(1 / 1.6) }, 'Zoom out'), h('button', { onclick: () => tl.fit() }, 'Whole run'), h('button', { onclick: () => tl.start() }, 'Start'),
      h('div', { class: 'legend' }, key(COL.ok, 'link made'), h('span', null, h('i', { style: { background: COL.retry } }), 'link failed, tried again'), key(COL.phase, 'phase set'), key(COL.read, 'photon read'), h('span', null, '0/1 readout bit'))), tl.el, inf);
    if (!sel) info(); else info(); el.qpuInfo = info;
  }
  function rEvents(el) {
    if (!run) { el.append(h('div', { class: 'empty' }, 'No control signals yet.')); return; } const P = 200, np = Math.max(1, Math.ceil(run.events.length / P)), d = (x) => (x === NONE ? '–' : x);
    el.append(h('div', { class: 'row' }, h('button', { onclick: () => { page = Math.max(0, page - 1); T.refresh(); }, disabled: page === 0 }, 'Previous'), h('span', null, `page ${page + 1} of ${np}`), h('button', { onclick: () => { page = Math.min(np - 1, page + 1); T.refresh(); }, disabled: page >= np - 1 }, 'Next'),
      h('button', { onclick: () => save(res ? res.tsv : raw.tsv || toTSV(), `${run.meta.name || 'qpu'}.tsv`, 'text/tab-separated-values') }, 'Save TSV'), raw.file ? h('button', { onclick: () => save(b64buf(raw.file), `${run.meta.name || 'qpu'}.qpue`, 'application/octet-stream') }, 'Save binary') : null),
    table([{ k: 'cycle', t: 'cycle', num: true }, { k: 'n', t: 'event' }, { k: 'l', t: 'lane' }, { k: 't', t: 'tile' }, { k: 'dac', t: 'DAC', mono: true }, { k: 'w', t: 'meaning' }], run.events.slice(page * P, page * P + P).map((e) => ({ e, cycle: e.cycle, n: NAMES[e.type], l: d(e.lane) + (e.lane2 !== NONE && e.lane2 !== e.lane ? `, ${e.lane2}` : ''), t: d(e.tile), dac: e.type === PHASE || e.type === LINK || e.type === READ ? '0x' + e.dac.toString(16).padStart(4, '0') : '', w: describe(e) })),
      { onclick: (r) => { sel = r.e; T.show('time'); tl.goto(r.e); } }));
  }
  function toTSV() {
    const d = (x) => (x === NONE ? '-' : x); return `# QPU control events; lanes ${run.lanes}; clock_MHz ${run.MHz}\n# meta ${JSON.stringify(run.meta)}\ncycle\ttime_ns\tevent\tlane\tlane2\tnode\tnode2\ttile\ttry\tphase_rad\tdac\tresult\tstep\n` +
      run.events.map((e) => [e.cycle, Number((1000 * e.cycle / run.MHz).toFixed(3)), NAMES[e.type], d(e.lane), d(e.lane2), e.node, e.node2, d(e.tile), e.try, e.phase, e.dac, e.result, e.step].join('\t')).join('\n') + '\n';
  }
  function rRead(el) {
    if (!run) { el.append(h('div', { class: 'empty' }, 'No run yet.')); return; }
    el.append(h('h3', null, 'this run'), h('div', { class: 'mono qpu-bits' }, `qubits (highest first)  ${run.meta.readout || '–'}`), run.meta.cbits ? h('div', { class: 'mono qpu-bits' }, `classical bits          ${run.meta.cbits}`) : null, chk && chk.replayed ? h('div', { class: 'mono qpu-bits' }, `replayed from signals   ${chk.replayed}`) : null);
    if (!res || !res.shots) return; const ref = tag && (ex.find((x) => x.name === tag) || {}).minspm, rs = ref ? ref.shots : 0, all = res.counts.map((c) => ({ bits: c.bits, q: c.n / res.shots, m: ref ? (ref.counts[c.bits] || 0) / rs : null }));
    if (ref) Object.entries(ref.counts).forEach(([b, n]) => { if (!all.some((x) => x.bits === b) && all.length < 40) all.push({ bits: b, q: 0, m: n / rs }); });
    const bar = (v, c) => h('div', { class: 'qpu-bar' }, h('i', { style: { width: `${100 * v}%`, background: c } }), h('span', null, v.toFixed(3)));
    el.append(h('h3', null, `readouts of ${res.shots} shots (${res.register})`), ref ? h('div', { class: 'note' }, `MINSPM: ${rs} shots of the same program, stored with this example.`) : h('div', { class: 'note' }, 'MINSPM’s histogram is stored only for unchanged example programs of up to 24 qubits.'),
      h('table', { class: 'qpu-hist' }, h('tr', null, h('th', null, 'readout'), h('th', null, 'value'), h('th', null, 'QPU'), ref ? h('th', null, 'MINSPM') : null), all.map((r) => h('tr', null, h('td', { class: 'mono' }, r.bits.length > 48 ? r.bits.slice(0, 45) + '…' : r.bits), h('td', { class: 'mono' }, r.bits ? BigInt('0b' + r.bits).toString() : ''), h('td', null, bar(r.q, COL.phase)), ref ? h('td', null, bar(r.m, COL.ok)) : null))));
  }
  function rFormat(el) {
    el.append(h('div', { class: 'note' }, 'Binary, little-endian: 32-byte header, JSON text, then one 40-byte record per event. The TSV table has the same columns. Clock numbers are assumptions, not a design of real electronics; the link and read tiles are ideal on this page.'),
      h('pre', { class: 'code' }, 'header  8 bytes "QPUEVT01" | u32 record size 40 | u32 lanes | u64 events | u32 clock MHz | u32 length of JSON\nrecord  u64 cycle | f64 phase (rad) | u32 node | u32 node2 | u32 step | u16 lane | u16 lane2 | u16 tile | u16 try | u16 DAC (65536 = one turn) | u8 type | u8 result\n        lane, lane2, tile: 65535 = none'),
      table([{ k: 't', t: 'type', num: true }, { k: 'n', t: 'event' }, { k: 'w', t: 'meaning' }], [[1, 'a stored photonic state (node) is switched to a lane'], [2, 'one photon of each of two nodes enters a link tile'], [3, 'the clicks of that try are decided: result = click pattern, + 128 when the nodes are linked'], [4, 'a read tile gets its phase (DAC word)'], [5, 'a photon enters the read tile'], [6, 'its detector: 0 or 1; decides the sign of later phases'],
        [7, 'a photon goes straight to two detectors (0/1 readout)'], [8, 'its detector'], [9, 'logical bit of the lane; node2 = classical bit + 1, 0 = none']].map(([t, w]) => ({ t, n: NAMES[t], w }))));
  }
  T.show('time');
  api('/api/qpu/examples').then((r) => { ex = r.examples; clear(pickEx).append(...ex.map((e) => h('option', { value: e.name }, e.name))); const e = ex.find((x) => x.name === 'shor15') || ex[0]; if (e) { pickEx.value = e.name; ta.value = e.qasm; go(); } }).catch((e) => toast(String(e.message || e)));
  return {};
}
