// Solvers & compare: pick solvers for the current structure, run them locally or on spark, and compare the results
// side by side (overlaid spectra with the same series key, metric table with ratios to a reference, runtime / node),
// plus a small convergence helper (rerun one solver at 2-3 values of a resolution parameter).
// URL: #/solvers?group=<group id>  or  #/solvers?ids=<job id>,<job id>,...
import { api, post, h, clear, fmt, toast, go, store } from '../app.js';
import { lineplot } from '../plot.js';

const SHARED = ['R', 'T', 'A', 'eta_shg_cm2_W', 'eta_shg_top_cm2_W', 'eta_shg_bottom_cm2_W', 'lambda_res_um', 'Q',
  'pairs_per_s_mW', 'focal_um', 'fwhm_um', 'eff_focus', 'phase_rad'];
const LOGKEY = /eta|pairs/;
const SEL_KEY = 'ms.solvers.sel';
const COLORS = ['#5aa9ff', '#f0b429', '#3ecf8e', '#ff6b6b', '#b48cff', '#4dd0e1', '#ff9f5a', '#c0ca33', '#f06292', '#90a4ae'];

function loadSel() { try { return JSON.parse(localStorage.getItem(SEL_KEY) || '{}') || {}; } catch (e) { return {}; } }
function saveSel(s) { try { localStorage.setItem(SEL_KEY, JSON.stringify(s)); } catch (e) { /* private mode */ } }
const ptypeOf = (s) => {
  if (!s) return 'none';
  const t = (s.pattern && s.pattern.type) || 'none';
  const pat = (s.layers || []).some((L) => L.patterned);
  return pat ? t : 'none';
};
const stateBadge = (s) => h('span', { class: 'badge ' + ({ done: 'ok', failed: 'bad', running: 'info', cancelled: 'warn', queued: 'info' }[s] || '') }, s || '?');
const fnum = (v, d = 4) => (v === null || v === undefined || v === '' || isNaN(Number(v))) ? '–' : fmt.num(v, d);

export function create(root) {
  const left = h('div', { class: 'left sv-left' });
  const right = h('div', { class: 'tabbody sv-right' });
  root.append(h('div', { class: 'split' }, left, h('div', { class: 'right' }, right)));
  const sel = loadSel();
  let solvers = [], jobs = [], ids = [], group = '', refId = '', timer = null, picking = false;
  const cache = {};                 // job id -> /api/job response (kept once done)

  // ------------------------------------------------------------------ catalogue
  async function loadSolvers() {
    try { solvers = (await api('/api/solvers')).solvers; } catch (e) { toast(e.message); solvers = []; }
  }
  function renderCatalogue() {
    const s = store.structure;
    const pt = ptypeOf(s);
    const applies = (sv) => !sv.applies || !sv.applies.length || sv.applies.includes(pt);
    const list = [...solvers].sort((a, b) => (applies(b) - applies(a)) || (b.available - a.available) || a.label.localeCompare(b.label));
    clear(left).append(
      h('div', { class: 'row' }, h('h2', { style: { margin: 0 } }, 'Solvers'),
        h('span', { class: 'dim' }, `structure: ${s ? s.name || 'unnamed' : '–'} · ${pt} · λ = ${s && s.source ? s.source.lambda_um : '?'} µm`)),
      h('div', { class: 'row' },
        h('button', { class: 'primary', onclick: runSelected }, 'Run selected'),
        h('button', { class: 'small', onclick: () => { list.forEach((sv) => { (sel[sv.name] ||= {}).on = applies(sv) && sv.available; }); saveSel(sel); renderCatalogue(); } }, 'select applicable'),
        h('button', { class: 'small', onclick: () => { Object.values(sel).forEach((x) => { x.on = false; }); saveSel(sel); renderCatalogue(); } }, 'clear'),
        h('button', { class: 'small', title: 'Re-check spark environments (FMMAX, MEEP, vx-cpp, Palace)', onclick: async () => {
          try { await api('/api/solvers/probe'); toast('probing compute nodes …', 'info'); setTimeout(async () => { await loadSolvers(); renderCatalogue(); }, 9000); } catch (e) { toast(e.message); }
        } }, 'probe nodes')),
      list.map((sv) => solverCard(sv, applies(sv))));
  }
  function solverCard(sv, ok) {
    const st = (sel[sv.name] ||= { on: false, node: sv.nodes[0], params: {} });
    st.params ||= {};
    if (!sv.nodes.includes(st.node)) st.node = sv.nodes[0];
    const chk = h('input', { type: 'checkbox', checked: !!st.on, disabled: !sv.available, onchange: (e) => { st.on = e.target.checked; saveSel(sel); card.classList.toggle('on', st.on); } });
    const node = h('select', { onchange: (e) => { st.node = e.target.value; saveSel(sel); } }, sv.nodes.map((n) => h('option', { value: n, selected: n === st.node }, n)));
    const params = (sv.params || []).map((p) => paramInput(p, st));
    const card = h('div', { class: 'card sv-card' + (st.on ? ' on' : '') + (ok ? '' : ' na') },
      h('div', { class: 'row' }, h('label', { class: 'row', style: { color: 'var(--text)', fontSize: '12.5px' } }, chk, h('b', null, sv.label)),
        h('span', { class: 'dim mono', style: { fontSize: '10.5px' } }, sv.name)),
      h('div', { class: 'row' },
        sv.gpu ? h('span', { class: 'badge info' }, 'GPU') : null,
        sv.available ? h('span', { class: 'badge ok' }, 'available') : h('span', { class: 'badge bad' }, 'not available'),
        ok ? null : h('span', { class: 'badge warn', title: 'accepts: ' + (sv.applies || []).join(', ') }, 'not for this pattern'),
        h('label', { class: 'row' }, 'node', node)),
      params.length ? h('div', { class: 'form sv-params' }, params) : null,
      h('details', null, h('summary', { class: 'dim' }, 'details'), h('div', { class: 'note' }, sv.description),
        sv.probe ? h('div', { class: 'note mono' }, sv.probe) : null,
        h('div', { class: 'note' }, 'outputs: ' + (sv.outputs || []).join(', '))));
    return card;
  }
  function paramInput(p, st) {
    const cur = st.params[p.k];
    const title = p.title || '';
    if (p.type === 'bool') {
      const v = cur === undefined ? p.default : cur;
      return h('label', { class: 'row', title }, h('input', { type: 'checkbox', checked: !!v, onchange: (e) => { st.params[p.k] = e.target.checked; saveSel(sel); } }), p.label);
    }
    if (p.type === 'select') {
      return h('label', { title }, p.label, h('select', { onchange: (e) => { st.params[p.k] = e.target.value; saveSel(sel); } },
        (p.options || []).map((o) => h('option', { value: o, selected: String(cur === undefined ? p.default : cur) === String(o) }, o))));
    }
    const inp = h('input', { type: 'number', step: 'any', value: cur === undefined || cur === null ? (p.default ?? '') : cur, placeholder: p.default === null ? 'auto' : '' });
    inp.addEventListener('change', () => { if (inp.value === '') delete st.params[p.k]; else st.params[p.k] = Number(inp.value); saveSel(sel); });
    return h('label', { title }, p.label, inp);
  }
  function cleanParams(sv, st) {
    const out = {};
    (sv.params || []).forEach((p) => { const v = st.params[p.k]; if (v !== undefined && v !== null && v !== '') out[p.k] = v; });
    return out;
  }
  async function runSelected() {
    if (!store.structure) { toast('no structure loaded'); return; }
    const runs = solvers.filter((sv) => sel[sv.name] && sel[sv.name].on && sv.available)
      .map((sv) => ({ solver: sv.name, node: sel[sv.name].node, params: cleanParams(sv, sel[sv.name]) }));
    if (!runs.length) { toast('select at least one solver', 'warning'); return; }
    await launch(runs);
  }
  async function launch(runs) {
    try {
      const r = await post('/api/jobs', { structure: store.structure, runs });
      toast(`${r.jobs.length} job(s) started` + (r.group ? ` · group ${r.group.slice(-6)}` : ''), 'success');
      if (r.group) go('solvers', { group: r.group }); else go('solvers', { ids: r.jobs.map((j) => j.id).join(',') });
    } catch (e) { toast(e.message); }
  }

  // ------------------------------------------------------------------ compare
  async function loadJobs() { try { jobs = (await api('/api/jobs')).jobs; } catch (e) { jobs = []; } }
  async function fetchJob(id) {
    const c = cache[id];
    if (c && c.status && ['done', 'failed', 'cancelled', 'interrupted'].includes(c.status.state) && c.result !== undefined) return c;
    try { const r = await api('/api/job?id=' + encodeURIComponent(id)); cache[id] = r; return r; } catch (e) { return { status: { id, state: 'missing' }, result: null, log: String(e.message) }; }
  }
  function groups() {
    const g = {};
    jobs.forEach((j) => { if (j.group) (g[j.group] ||= []).push(j); });
    return Object.entries(g).sort((a, b) => b[0].localeCompare(a[0]));
  }
  async function renderCompare() {
    clearTimeout(timer);
    await loadJobs();
    if (group) ids = jobs.filter((j) => j.group === group).map((j) => j.id).sort();
    const rs = await Promise.all(ids.map(fetchJob));
    const ok = rs.filter((r) => r.result && r.result.ok !== false);
    if (!ids.includes(refId)) refId = (ok[0] && ok[0].status.id) || ids[0] || '';
    const gsel = h('select', { onchange: (e) => { if (e.target.value) go('solvers', { group: e.target.value }); } },
      h('option', { value: '' }, '— pick a comparison group —'),
      groups().map(([g, js]) => h('option', { value: g, selected: g === group }, `${g.slice(0, 15)} · ${js.length} jobs · ${[...new Set(js.map((j) => j.solver))].join(', ')}`.slice(0, 110))));
    clear(right).append(
      h('div', { class: 'row' }, h('h2', { style: { margin: 0 } }, 'Compare'), gsel,
        h('button', { class: 'small', onclick: () => { picking = !picking; renderCompare(); } }, picking ? 'close job picker' : 'pick jobs…'),
        h('button', { class: 'small', onclick: renderCompare }, 'refresh'),
        ids.length ? h('span', { class: 'dim' }, `${ids.length} job(s)`) : null),
      picking ? jobPicker() : null);
    if (!ids.length) {
      right.append(h('div', { class: 'empty' }, 'Run solvers on the left, or pick a group / jobs to compare.'), convergenceCard());
      return;
    }
    const name = (r) => `${r.status.label || r.status.solver}${r.status.node ? ' @' + r.status.node : ''}`;
    // status table
    right.append(h('h3', null, 'Runs'), h('table', { class: 'sv-status' },
      h('thead', null, h('tr', null, ['', 'job', 'solver', 'node', 'state', 'runtime', 'progress / error'].map((t) => h('th', null, t)))),
      h('tbody', null, rs.map((r, k) => {
        const st = r.status || {}; const res = r.result;
        const last = (r.log || '').trim().split('\n').filter((l) => l.trim()).slice(-1)[0] || '';
        const msg = res && res.ok === false ? (res.error || 'failed') : st.state === 'running' ? last : (res && res.warnings && res.warnings.length ? '⚠ ' + res.warnings.length + ' warning(s)' : '');
        return h('tr', null, h('td', null, h('i', { class: 'sv-sw', style: { background: COLORS[k % COLORS.length] } })),
          h('td', { class: 'mono', style: { fontSize: '11px' } }, h('a', { href: '#/jobs?id=' + st.id }, st.id)),
          h('td', null, st.label || st.solver), h('td', null, st.node || (res && res.node) || ''),
          h('td', null, stateBadge(st.state), st.state === 'running' ? h('button', { class: 'small', style: { marginLeft: '4px' }, onclick: async () => { try { await post('/api/job/cancel', { id: st.id }); renderCompare(); } catch (e) { toast(e.message); } } }, 'cancel') : null),
          h('td', { class: 'num' }, res && res.timing_s !== undefined ? fmt.secs(res.timing_s) : fmt.secs(st.elapsed)),
          h('td', { class: 'note sv-msg', title: msg }, msg.slice(0, 160)));
      }))));
    // spectra overlay
    const keys = [];
    ok.forEach((r) => Object.keys((r.result.spectra && r.result.spectra.series) || {}).forEach((k) => { if (!keys.includes(k)) keys.push(k); }));
    keys.sort((a, b) => (SHARED.indexOf(a) < 0 ? 99 : SHARED.indexOf(a)) - (SHARED.indexOf(b) < 0 ? 99 : SHARED.indexOf(b)) || a.localeCompare(b));
    if (keys.length) {
      right.append(h('h3', null, 'Spectra (same series key overlaid)'));
      const grid = h('div', { class: 'sv-plots' });
      keys.forEach((k) => {
        const ser = [];
        rs.forEach((r, i) => {
          const sp = r.result && r.result.spectra;
          if (sp && sp.series && sp.series[k]) ser.push({ name: name(r), x: sp.x, y: sp.series[k], color: COLORS[i % COLORS.length], points: sp.x.length < 12 });
        });
        if (!ser.length) return;
        // series that are round-off only (e.g. A = 1 - R - T of a lossless stack) are not worth a plot
        if (ser.every((q) => q.y.every((v) => v === null || Math.abs(v) < 1e-12))) return;
        const xl = (ok.find((r) => r.result.spectra && r.result.spectra.series[k]) || ok[0]).result.spectra.xlabel || 'λ (µm)';
        const logy = LOGKEY.test(k) && ser.some((s) => s.y.some((v) => v > 0));
        grid.append(h('div', null, lineplot({ series: ser, xlabel: xl, ylabel: k, title: k, logy, width: 560, height: 250, legend: true })));
      });
      right.append(grid);
    }
    // metrics table
    const mkeys = [];
    ok.forEach((r) => Object.keys(r.result.metrics || {}).forEach((k) => { if (!mkeys.includes(k)) mkeys.push(k); }));
    mkeys.sort((a, b) => (SHARED.indexOf(a) < 0 ? 99 : SHARED.indexOf(a)) - (SHARED.indexOf(b) < 0 ? 99 : SHARED.indexOf(b)) || a.localeCompare(b));
    const ref = rs.find((r) => r.status.id === refId);
    const refsel = h('select', { onchange: (e) => { refId = e.target.value; renderCompare(); } },
      ok.map((r) => h('option', { value: r.status.id, selected: r.status.id === refId }, name(r))));
    if (mkeys.length) {
      right.append(h('div', { class: 'row', style: { marginTop: '10px' } }, h('h3', { style: { margin: 0 } }, 'Metrics'), h('label', { class: 'row' }, 'ratio to', refsel)),
        h('div', { style: { overflowX: 'auto' } }, h('table', { class: 'sv-metrics' },
          h('thead', null, h('tr', null, h('th', null, 'metric'), rs.map((r, i) => h('th', { class: 'num' }, h('i', { class: 'sv-sw', style: { background: COLORS[i % COLORS.length] } }), ' ', name(r))))),
          h('tbody', null,
            mkeys.map((k) => h('tr', { class: SHARED.includes(k) ? 'sv-shared' : '' }, h('td', { class: 'mono' }, k), rs.map((r) => {
              const v = r.result && r.result.metrics ? r.result.metrics[k] : undefined;
              const rv = ref && ref.result && ref.result.metrics ? ref.result.metrics[k] : undefined;
              const ratio = (typeof v === 'number' && typeof rv === 'number' && rv !== 0 && r !== ref) ? v / rv : null;
              return h('td', { class: 'num' }, fnum(v), ratio !== null ? h('div', { class: 'sv-ratio' + (Math.abs(ratio - 1) < 0.01 ? ' good' : Math.abs(ratio - 1) < 0.1 ? ' fair' : '') }, '×' + ratio.toPrecision(4)) : null);
            }))),
            h('tr', null, h('td', { class: 'mono' }, 'runtime'), rs.map((r) => h('td', { class: 'num' }, r.result && r.result.timing_s !== undefined ? fmt.secs(r.result.timing_s) : '–'))),
            h('tr', null, h('td', { class: 'mono' }, 'host'), rs.map((r) => h('td', { class: 'num dim' }, (r.result && (r.result.host || r.result.node)) || '–')))))));
    }
    // notes / warnings
    right.append(h('h3', null, 'Notes and approximations'), rs.map((r, i) => {
      const res = r.result; if (!res) return null;
      return h('details', { class: 'sv-notes' }, h('summary', null, h('i', { class: 'sv-sw', style: { background: COLORS[i % COLORS.length] } }), ' ', name(r),
        (res.warnings || []).length ? h('span', { class: 'badge warn', style: { marginLeft: '6px' } }, `${res.warnings.length} warning(s)`) : null,
        res.ok === false ? h('span', { class: 'badge bad', style: { marginLeft: '6px' } }, 'failed') : null),
        (res.warnings || []).map((w) => h('div', { class: 'note', style: { color: 'var(--warn)' } }, '⚠ ' + w)),
        (res.notes || []).map((w) => h('div', { class: 'note' }, w)),
        res.error ? h('pre', { class: 'code' }, res.error) : null);
    }));
    right.append(convergenceCard());
    if (rs.some((r) => ['running', 'queued'].includes(r.status.state))) timer = setTimeout(() => { if (root.closest('.view.active')) renderCompare(); }, 3000);
  }
  function jobPicker() {
    const fin = jobs.slice(0, 60);
    const cur = new Set(ids);
    return h('div', { class: 'card', style: { maxHeight: '260px', overflow: 'auto', margin: '8px 0' } },
      h('div', { class: 'row' }, h('b', null, 'Jobs'), h('button', { class: 'small primary', onclick: () => { group = ''; picking = false; go('solvers', { ids: [...cur].join(',') }); } }, 'Compare checked')),
      h('table', null, h('tbody', null, fin.map((j) => h('tr', null,
        h('td', null, h('input', { type: 'checkbox', checked: cur.has(j.id), onchange: (e) => { if (e.target.checked) cur.add(j.id); else cur.delete(j.id); } })),
        h('td', { class: 'mono', style: { fontSize: '11px' } }, j.id), h('td', null, j.label || j.solver), h('td', null, j.node), h('td', null, stateBadge(j.state)))))));
  }
  function convergenceCard() {
    const runnable = solvers.filter((sv) => sv.available && (sv.params || []).some((p) => p.type === 'int' || p.type === 'num'));
    if (!runnable.length) return null;
    const c = { solver: runnable[0].name };
    const solSel = h('select', null, runnable.map((sv) => h('option', { value: sv.name }, sv.label)));
    const parSel = h('select');
    const nodeSel = h('select');
    const vals = h('input', { type: 'text', placeholder: 'e.g. 11, 15, 21', style: { width: '150px' } });
    const fill = () => {
      const sv = runnable.find((s) => s.name === solSel.value) || runnable[0];
      c.solver = sv.name;
      clear(parSel).append((sv.params || []).filter((p) => p.type === 'int' || p.type === 'num').map((p) => h('option', { value: p.k }, p.label)));
      clear(nodeSel).append(sv.nodes.map((n) => h('option', { value: n, selected: sel[sv.name] && sel[sv.name].node === n }, n)));
      const p0 = (sv.params || []).find((p) => p.k === parSel.value);
      vals.placeholder = p0 && p0.default ? `e.g. ${p0.default}, ${typeof p0.default === 'number' ? (p0.type === 'int' ? Math.round(p0.default * 1.5) : p0.default / 2) : ''}` : 'values';
    };
    solSel.addEventListener('change', fill); parSel.addEventListener('change', fill); fill();
    return h('div', { class: 'card', style: { marginTop: '14px' } },
      h('b', null, 'Convergence helper'), h('div', { class: 'note' }, 'Reruns one solver at 2-3 values of one parameter (orders M, resolution, nodes per period, grid h, …) on the current structure, as one comparison group; the other parameters are those set in the catalogue.'),
      h('div', { class: 'row', style: { marginTop: '6px' } }, h('label', null, 'solver', solSel), h('label', null, 'parameter', parSel), h('label', null, 'values', vals), h('label', null, 'node', nodeSel),
        h('button', { class: 'primary', style: { alignSelf: 'flex-end' }, onclick: async () => {
          const vs = vals.value.split(/[ ,;]+/).map(Number).filter((x) => isFinite(x) && x !== 0 || x === 0 && vals.value.includes('0'));
          if (vs.length < 2 || vs.length > 4) { toast('give 2-4 values', 'warning'); return; }
          const sv = runnable.find((s) => s.name === solSel.value);
          const base = cleanParams(sv, sel[sv.name] || { params: {} });
          await launch(vs.map((v) => ({ solver: sv.name, node: nodeSel.value, params: { ...base, [parSel.value]: v }, label: `${sv.name} ${parSel.value}=${v}` })));
        } }, 'Run sweep')));
  }

  async function show(params) {
    await loadSolvers();
    renderCatalogue();
    if (params.group) { group = params.group; ids = []; }
    else if (params.ids) { group = ''; ids = params.ids.split(',').filter(Boolean); }
    await renderCompare();
  }
  store.on(() => { if (root.closest('.view.active')) renderCatalogue(); });
  return { show };
}
