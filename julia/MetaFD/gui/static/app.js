// MetaFD Studio shell: API client, DOM helpers, shared structure store, hash router.
// Views are ES modules static/views/<id>.js exporting create(root) -> {show?(params), context?()}.
// They are created once on first visit. The rail is built from VIEWS below.

const nativeAppend = Element.prototype.append;
Element.prototype.append = function append(...kids) {
  return nativeAppend.apply(this, kids.flat(Infinity).filter((k) => k !== null && k !== undefined && k !== false));
};

const TOKEN = document.querySelector('meta[name=ms-token]').content;

export async function api(path, { method = 'GET', body } = {}) {
  const opt = { method, headers: { 'X-MS-Token': TOKEN } };
  if (body !== undefined) { opt.body = JSON.stringify(body); opt.headers['Content-Type'] = 'application/json'; if (method === 'GET') opt.method = 'POST'; }
  const r = await fetch(path, opt);
  if (!r.ok) {
    let msg = r.status + ' ' + r.statusText;
    try { const j = await r.json(); if (j.error) msg = j.error; } catch (e) { /* not JSON */ }
    if (r.status === 403 && /session token/.test(msg) && !sessionStorage.getItem('ms.reloaded')) { sessionStorage.setItem('ms.reloaded', '1'); location.reload(); }
    throw new Error(msg);
  }
  sessionStorage.removeItem('ms.reloaded');
  return r.json();
}
export const post = (path, body) => api(path, { method: 'POST', body });

export const qs = (o) => Object.entries(o).filter(([, v]) => v !== undefined && v !== '')
  .map(([k, v]) => encodeURIComponent(k) + '=' + encodeURIComponent(v)).join('&');

/** h('div', {class:'x', onclick:f}, child, 'text', [more]) */
export function h(tag, attrs, ...kids) {
  const svg = ['svg', 'g', 'path', 'line', 'rect', 'circle', 'text', 'polyline', 'polygon', 'defs', 'marker', 'ellipse', 'title', 'tspan', 'clipPath'].includes(tag);
  const el = svg ? document.createElementNS('http://www.w3.org/2000/svg', tag) : document.createElement(tag);
  if (attrs) for (const [k, v] of Object.entries(attrs)) {
    if (v === null || v === undefined || v === false) continue;
    if (k.startsWith('on')) el.addEventListener(k.slice(2), v);
    else if (k === 'class') el.setAttribute('class', v);
    else if (k === 'style' && typeof v === 'object') Object.assign(el.style, v);
    else if (!svg && (k === 'value' || k === 'checked' || k === 'disabled' || k === 'selected')) el[k] = v;
    else el.setAttribute(k, v === true ? '' : v);
  }
  const add = (c) => {
    if (c === null || c === undefined || c === false) return;
    if (Array.isArray(c)) c.forEach(add); else el.append(c.nodeType ? c : document.createTextNode(String(c)));
  };
  kids.forEach(add);
  return el;
}
export const clear = (el) => { while (el.firstChild) el.removeChild(el.firstChild); return el; };

export function toast(msg, level = 'error') {
  const t = document.getElementById('toast');
  t.className = level; t.textContent = msg; t.style.display = 'block';
  clearTimeout(toast._t); toast._t = setTimeout(() => { t.style.display = 'none'; }, 7000);
}

export const fmt = {
  num: (v, d = 3) => (v === undefined || v === null || v === '' || isNaN(Number(v))) ? '–' : fmtNum(Number(v), d),
  secs: (s) => s === undefined || s === null ? '–' : Number(s) >= 90 ? (Number(s) / 60).toFixed(1) + ' min' : Number(s).toFixed(1) + ' s',
};
function fmtNum(x, d) {
  if (x === 0) return '0';
  const a = Math.abs(x);
  if (a >= 1e5 || a < 1e-3) return x.toExponential(Math.max(1, d - 1));
  return Number(x.toPrecision(d + 1)).toString();
}

/** Tabbed panel: defs = [{id, label, render(el)}] -> {bar, body, show(id), refresh(), current()} */
export function tabs(defs, { onshow } = {}) {
  const bar = h('div', { class: 'tabs' });
  const body = h('div', { class: 'tabbody' });
  let cur = defs[0].id;
  const show = (id) => {
    cur = id;
    [...bar.children].forEach((b) => b.classList.toggle('active', b.dataset.id === id));
    clear(body);
    const d = defs.find((x) => x.id === id);
    try { d.render(body); } catch (e) { body.append(h('div', { class: 'err' }, String(e.stack || e))); }
    if (onshow) onshow(id);
  };
  defs.forEach((d) => bar.append(h('button', { 'data-id': d.id, onclick: () => show(d.id) }, d.label)));
  return { bar, body, show, refresh: () => show(cur), current: () => cur };
}

/** Labelled numeric input bound to obj[key]; onchange(value) after edits. */
export function numField(label, obj, key, { step = 'any', min, max, unit = '', title, onchange } = {}) {
  const inp = h('input', { type: 'number', step, min, max, value: obj[key], title });
  inp.addEventListener('change', () => { const v = Number(inp.value); if (!isNaN(v)) { obj[key] = v; onchange && onchange(v); } });
  return h('label', { title }, unit ? `${label} (${unit})` : label, inp);
}
export function selField(label, obj, key, options, { onchange, title } = {}) {
  const sel = h('select', { title }, options.map((o) => { const [v, t] = Array.isArray(o) ? o : [o, o]; return h('option', { value: v, selected: String(obj[key]) === String(v) }, t); }));
  sel.addEventListener('change', () => { obj[key] = sel.value; onchange && onchange(sel.value); });
  return h('label', { title }, label, sel);
}

// ---------------------------------------------------------------- shared structure (design under study)
// Schema: see gui/SCHEMA.md. Views read store.structure and call store.set(s) after edits.
export const store = {
  structure: null, listeners: [],
  set(s, from) { this.structure = s; try { localStorage.setItem('ms.structure', JSON.stringify(s)); } catch (e) { /* private */ } this.listeners.forEach((f) => { try { f(s, from); } catch (e) { console.error(e); } }); refreshContext(); },
  on(f) { this.listeners.push(f); },
};
export async function loadStructure() {
  let s = null;
  try { s = JSON.parse(localStorage.getItem('ms.structure') || 'null'); } catch (e) { /* none */ }
  if (!s || !s.schema) { try { s = (await api('/api/structure/default')).structure; } catch (e) { s = null; } }
  store.structure = s;
  return s;
}

// ---------------------------------------------------------------- router
export const VIEWS = [
  { group: 'Design' },
  { id: 'structure', title: 'Structure builder', label: 'Structure', tip: 'Nano-pillars, dimer gratings, nanodisks, layers and 2D sheets on LNOI; 3D view and cross-section' },
  { id: 'materials', title: 'Materials', label: 'Materials', tip: 'Dispersion (Sellmeier / Lorentz / Drude), LiNbO3 χ2 tensor, passivity / causality check' },
  { id: 'metalens', title: 'Metalens designer', label: 'Metalens', tip: 'Phase library, hyperbolic / nonlinear (SHG) metalens layout, focal metrics' },
  { group: 'Simulate' },
  { id: 'wave', title: 'Wave & SHG', label: 'Wave & SHG', tip: 'Incoming EM wave on the structure; fundamental and second-harmonic fields' },
  { id: 'solvers', title: 'Solvers & compare', label: 'Solvers & compare', tip: 'Run one or more solvers (MetaFD FDTD, RCWA, FMMAX, MEEP, Palace, NESL/VCODE, ...) and compare' },
  { id: 'neslfdtd', title: 'NESL / VCODE 3D FDTD', label: 'NESL FDTD', tip: 'The NESL Yee kernel on vx-cpp: preflight checks (stability, resolution, memory, build), verified runs, measured rates' },
  { id: 'gallery', title: 'Kronos gallery: studies and solver comparison', label: 'Gallery & comparison', tip: 'The 39 Kronos gallery studies against MetaFD, NESL/VCODE, MEEP, Khronos.jl and PALACE: coverage, accuracy, speed, ease of use' },
  { id: 'jobs', title: 'Jobs', label: 'Jobs', tip: 'Running and finished solver jobs, logs and results' },
  { id: 'compute', title: 'Compute nodes', label: 'Compute nodes', tip: 'Local machine and ssh nodes (spark GB10)' },
  { group: 'Optimize' },
  { id: 'doe', title: 'Design of experiments & optimization', label: 'DOE & optimize', tip: 'Sweeps, Latin hypercube, optimizers, Pareto fronts, sensitivity / tolerance' },
  { group: 'Devices' },
  { id: 'cloak', title: 'Cloaking device designer', label: 'Cloaking', tip: 'Scattering-cancellation and mantle (metasurface) cloaks, carpet cloak; scattering width vs frequency; full-wave check' },
  { id: 'euv', title: 'EUV multilayer mirror (13.5 nm)', label: 'EUV mirror', tip: 'Mo/Si and MoS2-based multilayer Bragg mirrors: reflectance vs λ and angle, roughness, capping, mask FDTD' },
  { id: 'sqc', title: 'Superconducting qubits (transmon / Josephson junction)', label: 'Transmons & JJ', tip: 'Josephson junctions, transmon Hamiltonian, readout resonator, coupling, Palace EM extraction, QASM → transmon' },
  { group: 'Quantum optics' },
  { id: 'vacuum', title: 'Vacuum QED (Hadamard / Lifshitz)', label: 'Vacuum QED', tip: 'Point-split Green function: vacuum ⟨T_μν⟩, Casimir pressure / torque, Brown–Maclay limit' },
  { id: 'invariants', title: 'Solver invariants', label: 'Invariants check', tip: 'T(k,k) ≥ 0 (tangential), 3ρ̄ ≥ P̄, QEI and passivity checks on solver output' },
  { id: 'spdc', title: 'SPDC & squeezed light', label: 'SPDC & squeezing', tip: 'Pair rates, JSA, Hadamard-state emission, quadrature squeezing in LiNbO3 metasurfaces' },
  { group: 'Quantum computing' },
  { id: 'qc', title: 'Quantum computer design (QASM → photonic)', label: 'Quantum computer', tip: 'Load OpenQASM, compile to dual-rail photonic / fusion / CV hardware, simulate, optimize' },
  { id: 'qpu', title: 'Photonic QPU: clocked control signals', label: 'QPU timeline', tip: 'Run OpenQASM on the clocked one-way processor; view, save and load its control signals (TSV or binary) and check them by replay' },
  { group: 'Help' },
  { id: 'guide', title: 'User guide: worked designs', label: 'User guide', tip: 'Step-by-step design tutorials: cloak, metalens, EUV mirror, squeezed light / SPDC, nonlinear metasurfaces, transmons' },
  { id: 'home', title: 'Overview', label: 'Overview' },
];
const VMAP = Object.fromEntries(VIEWS.filter((v) => v.id).map((v) => [v.id, v]));
const insts = {};
let current = null;

export function go(view, params = {}) { const q = qs(params); location.hash = '#/' + view + (q ? '?' + q : ''); }

export function refreshContext() {
  const c = clear(document.getElementById('context'));
  const v = current && insts[current];
  const own = v && v.context ? (() => { try { return v.context(); } catch (e) { return null; } })() : null;
  if (own) { c.append(own); return; }
  const s = store.structure;
  if (s) c.append(h('span', null, 'structure ', h('b', null, s.name || 'unnamed')), h('span', { class: 'dim' }, `${s.pattern ? s.pattern.type : ''} · λ = ${s.source ? s.source.lambda_um : '?'} µm`));
}

let routing = Promise.resolve();
function route() { routing = routing.then(doRoute, doRoute); return routing; }
async function doRoute() {
  const m = location.hash.match(/^#\/(\w+)(?:\?(.*))?$/);
  const name = m && VMAP[m[1]] ? m[1] : 'home';
  const params = Object.fromEntries(new URLSearchParams(m && m[2] ? m[2] : ''));
  document.querySelectorAll('#railnav a').forEach((a) => a.classList.toggle('active', a.dataset.view === name));
  document.getElementById('title').textContent = VMAP[name].title;
  if (!insts[name]) {
    const el = h('div', { class: 'view', 'data-view': name });
    document.getElementById('views').append(el);
    try {
      const mod = await import(`./views/${name}.js`);
      insts[name] = mod.create(el) || {};
    } catch (e) {
      el.append(h('div', { class: 'pad' }, h('div', { class: 'err' }, `view ${name} failed to load:\n${e.stack || e}`)));
      insts[name] = {};
    }
    insts[name].el = el;
  }
  document.querySelectorAll('#views > .view').forEach((v) => v.classList.toggle('active', v.dataset.view === name));
  current = name;
  try { insts[name].show && await insts[name].show(params); } catch (e) { toast(String(e.message || e)); }
  refreshContext();
}

function buildRail() {
  const nav = document.getElementById('railnav');
  VIEWS.forEach((v) => nav.append(v.group ? h('div', { class: 'nav-group' }, v.group) : h('a', { href: '#/' + v.id, 'data-view': v.id, title: v.tip || '' }, v.label)));
}

async function railFoot() {
  const f = document.getElementById('railfoot');
  try {
    const i = await api('/api/info');
    const bad = Object.keys(i.module_errors || {});
    clear(f).append(h('div', null, h('span', { class: 'dot on' }), `server up · Julia ${i.julia}`), h('div', null, `${i.threads} threads`),
      bad.length ? h('div', { style: { color: 'var(--bad)' } }, 'modules failed: ' + bad.join(', ')) : null);
  } catch (e) { clear(f).append(h('div', null, h('span', { class: 'dot off' }), 'server not reachable')); }
}

buildRail();
loadStructure().then(() => { window.addEventListener('hashchange', route); route(); });
railFoot(); setInterval(railFoot, 15000);
