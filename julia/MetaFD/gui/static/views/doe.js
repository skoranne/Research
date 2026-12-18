// DOE & optimisation: parameter ranges on the current structure, designs (grid, LHS, Halton, OFAT) and optimisers
// (Nelder–Mead, (1+λ)-ES), evaluated by the in-process RCWA (serial, reproducible) on the server (async, polled).
// Results: table, objective vs parameter scatter, parallel coordinates, Pareto front, main effects, apply-best.
import { api, post, h, clear, toast, store, fmt, numField, selField } from '../app.js';
import { lineplot, table, cmap, PALETTE } from '../plot.js';

const PDEF = {
  period: { t: 'period Λ (µm)', ok: (p) => p.type !== 'none' && p.type !== 'sheet', get: (s) => s.pattern.period_um[0], rel: 0.01 },
  period_y: { t: 'period Λy (µm)', ok: (p) => ['pillar_array', 'nanodisk_array', 'metalens'].includes(p.type), get: (s) => s.pattern.period_um[1], rel: 0.01 },
  alpha: { t: 'asymmetry α', ok: (p) => p.type === 'dimer_grating', get: (s) => s.pattern.alpha, range: [0.06, 0.3] },
  fill: { t: 'fill f', ok: (p) => ['grating', 'dimer_grating'].includes(p.type), get: (s) => s.pattern.fill, range: [0.55, 0.85] },
  thickness: { t: 'LN thickness (µm)', ok: () => true, get: (s) => (s.layers.find((L) => L.patterned) || s.layers[0]).thickness_um, rel: 0.1 },
  etch: { t: 'etch depth (µm)', ok: (p) => p.type !== 'none' && p.type !== 'sheet', get: (s) => s.pattern.etch_um, rel: 0.2 },
  w: { t: 'pillar w (µm)', ok: (p) => ['pillar_array', 'nanodisk_array', 'metalens'].includes(p.type), get: (s) => s.pattern.w_um, rel: 0.15 },
  d: { t: 'pillar d (µm)', ok: (p) => ['pillar_array', 'metalens'].includes(p.type), get: (s) => s.pattern.d_um ?? s.pattern.w_um, rel: 0.15 },
  lambda: { t: 'FF λ (µm)', ok: () => true, get: (s) => s.source.lambda_um, rel: 0.01 },
  theta: { t: 'angle θ (°)', ok: () => true, get: (s) => s.source.theta_deg || 0, range: [0, 5] },
  loss_Q: { t: 'loss Q (LN)', ok: () => true, get: (s) => s.loss_Q ?? 2000, range: [500, 1e4] },
};
const OBJ = [['eta', 'η_SHG/I (cm²/W)'], ['Q', 'Q'], ['fwhm_nm', 'bandwidth FWHM (nm)'], ['lam_err_nm', 'resonance error |λr − λt| (nm)'], ['pair_rate', 'pair-rate density (K η₀)'], ['tol', 'fabrication tolerance (worst η ratio)']];
const LOGK = ['eta', 'eta0', 'pair_rate', 'Q'];

export function create(root) {
  const cfg = { design: 'lhs', n: 24, iters: 15, lambda: 8, mode: 'peak', window_nm: 15, lambda_target: '', tol_nm: 2, tolerance_dnm: 0, obj: 'eta', sense: 'max' };
  let prm = {}, run = null, rows = [], timer = null, lastType = '';
  const left = h('div', { class: 'left', style: { width: '390px' } });
  const right = h('div', { class: 'tabbody col' });
  root.append(h('div', { class: 'split' }, left, h('div', { class: 'right' }, right)));
  const prog = h('div', { class: 'col' }), results = h('div', { class: 'col' }), valid = h('div');
  right.append(valid, prog, results);

  function initParams() {
    const s = store.structure; const p = s.pattern;
    if (p.type === lastType && Object.keys(prm).length) return;
    lastType = p.type; prm = {};
    Object.entries(PDEF).forEach(([k, d]) => {
      if (!d.ok(p)) return;
      let v; try { v = Number(d.get(s)); } catch (e) { return; }
      if (!isFinite(v)) return;
      const [lo, hi] = d.range || [v * (1 - d.rel), v * (1 + d.rel)];
      prm[k] = { on: ['alpha', 'fill'].includes(k) || (k === 'w' && p.type !== 'dimer_grating'), lo: +lo.toPrecision(5), hi: +hi.toPrecision(5), levels: 3 };
    });
  }

  function controls() {
    initParams();
    const s = store.structure;
    const grid = h('div', { class: 'doe-prm' }, h('span'), h('b', null, 'parameter'), h('b', null, 'low'), h('b', null, 'high'), h('b', null, 'levels'));
    Object.entries(prm).forEach(([k, q]) => {
      const cb = h('input', { type: 'checkbox', checked: q.on }); cb.addEventListener('change', () => { q.on = cb.checked; });
      const num = (key) => { const i = h('input', { type: 'number', step: 'any', value: q[key] }); i.addEventListener('change', () => { q[key] = Number(i.value); }); return i; };
      grid.append(cb, h('span', { title: `current ${fmt.num(PDEF[k].get(s), 5)}` }, PDEF[k].t), num('lo'), num('hi'), num('levels'));
    });
    const isOpt = ['nelder_mead', 'es'].includes(cfg.design);
    clear(left).append(h('h2', null, 'Design of experiments & optimisation'),
      h('div', { class: 'note' }, `Base: ${s.name || ''} (${s.pattern.type}). Every point is a full in-process RCWA evaluation, run serially on the server (threaded in-process RCWA is not reproducible on this stack; see server/design.jl).`),
      h('h3', null, 'Parameters'), grid,
      h('h3', null, 'Design / optimiser'),
      h('div', { class: 'form' },
        selField('method', cfg, 'design', [['lhs', 'Latin hypercube'], ['halton', 'Halton (low-discrepancy)'], ['grid', 'full factorial'], ['ofat', 'one factor at a time'], ['nelder_mead', 'Nelder–Mead'], ['es', '(1+λ)-ES']], { onchange: controls }),
        !isOpt && ['lhs', 'halton'].includes(cfg.design) ? numField('points', cfg, 'n', { step: 1 }) : null,
        isOpt ? numField('iterations', cfg, 'iters', { step: 1 }) : null,
        cfg.design === 'es' ? numField('λ offspring', cfg, 'lambda', { step: 1 }) : null),
      h('h3', null, 'Evaluator'),
      h('div', { class: 'form' },
        selField('mode', cfg, 'mode', [['peak', 'resonance search (η peak in window)'], ['tuned', 'tune Λ to put the peak at λt'], ['fixed', 'fixed λ (no search)']], { onchange: controls }),
        cfg.mode !== 'fixed' ? numField('window ±', cfg, 'window_nm', { unit: 'nm' }) : null,
        cfg.mode !== 'fixed' ? h('label', null, 'target λt (µm)', (() => { const i = h('input', { type: 'number', step: 'any', value: cfg.lambda_target, placeholder: String(s.source.lambda_um) }); i.addEventListener('change', () => { cfg.lambda_target = i.value; }); return i; })()) : null,
        numField('tolerance δ', cfg, 'tolerance_dnm', { unit: 'nm', title: '> 0: also evaluate ±δ width and thickness errors at the nominal resonance (4 extra RCWA points per design)' })),
      h('h3', null, 'Objective'),
      h('div', { class: 'form' }, selField('maximise / minimise', cfg, 'obj', OBJ), selField('sense', cfg, 'sense', [['max', 'maximise'], ['min', 'minimise']]),
        cfg.mode === 'peak' ? numField('λ constraint', cfg, 'tol_nm', { unit: 'nm', title: 'soft penalty when |λr − λt| exceeds this' }) : null),
      h('div', { class: 'note' }, 'η, Q and pair rate are optimised in log10. The loss Q of the structure caps the resonance (critical coupling Q_rad ≈ Q_loss); set it on the Structure page or scan it here.'),
      h('div', { class: 'row' }, h('button', { class: 'primary', onclick: start }, 'Start'), h('button', { onclick: cancel }, 'Cancel'), h('button', { onclick: validate, title: 'reproduce results/ln_design numbers with this evaluator' }, 'Validate evaluator')));
  }

  async function start() {
    const s = store.structure;
    const params = Object.entries(prm).filter(([, q]) => q.on).map(([name, q]) => ({ name, lo: q.lo, hi: q.hi, levels: q.levels }));
    if (!params.length) { toast('select at least one parameter', 'warning'); return; }
    const ev = { mode: cfg.mode, window_nm: Number(cfg.window_nm), tolerance_dnm: Number(cfg.tolerance_dnm) };
    if (cfg.lambda_target !== '') ev.lambda_target = Number(cfg.lambda_target);
    const objective = { key: cfg.obj, sense: cfg.sense }; if (cfg.mode === 'peak' && Number(cfg.tol_nm) > 0) objective.tol_nm = Number(cfg.tol_nm);
    if (cfg.obj === 'tol' && !(ev.tolerance_dnm > 0)) { toast('set tolerance δ > 0 to optimise the tolerance', 'warning'); return; }
    try {
      run = await post('/api/doe/start', { structure: s, params, design: cfg.design, n: Number(cfg.n), iters: Number(cfg.iters), lambda: Number(cfg.lambda), evaluator: ev, objective });
      rows = []; run.params = params; run.objective = objective; run.t0 = performance.now();
      clearInterval(timer); timer = setInterval(poll, 1000); poll();
    } catch (e) { toast(e.message); }
  }
  async function cancel() { if (run) try { await post('/api/doe/cancel', { id: run.id }); } catch (e) { toast(e.message); } }

  async function poll() {
    if (!run) return;
    let st; try { st = await api(`/api/doe/status?id=${run.id}&since=${rows.length}`); } catch (e) { clearInterval(timer); toast(e.message); return; }
    rows.push(...st.rows); run.status = st;
    const frac = st.total > 0 ? st.done / st.total : 0;
    clear(prog).append(h('div', { class: 'row' }, h('span', { class: 'badge ' + ({ running: 'info', done: 'ok', failed: 'bad', cancelled: 'warn' }[st.state] || '') }, st.state),
      h('span', null, `${st.done}${st.total > 0 ? ' / ' + st.total : ''} evaluations · ${fmt.secs(st.elapsed)}${st.done ? ' · ' + fmt.num(st.elapsed / st.done, 3) + ' s per point (wall)' : ''}`), h('span', { class: 'note' }, st.log || '')),
      st.total > 0 ? h('div', { class: 'doe-bar' }, h('div', { style: { width: (100 * frac).toFixed(1) + '%' } })) : null);
    if (st.state !== 'running') clearInterval(timer);
    if (st.rows.length || st.state !== 'running') renderResults(st);
  }

  function renderResults(st) {
    const ok = rows.filter((r) => !r.error);
    const P = run.params.map((p) => p.name);
    const ok2 = ok.filter((r) => isFinite(r.score));
    const best = st.best;
    const ycol = cfg.obj;
    clear(results);
    if (best) {
      results.append(h('div', { class: 'card' }, h('div', { class: 'row' }, h('b', null, 'Best so far'), ...P.map((k) => h('span', { class: 'mono' }, `${k} = ${fmt.num(best[k], 5)}`)),
        best.period_tuned ? h('span', { class: 'mono' }, `Λ(tuned) = ${fmt.num(best.period_tuned, 6)}`) : null,
        h('span', null, `η/I = ${fmt.num(best.eta, 4)} cm²/W`), best.Q ? h('span', null, `Q = ${fmt.num(best.Q, 4)}`) : null, best.lam_res_um ? h('span', null, `λr = ${fmt.num(best.lam_res_um, 6)} µm`) : null,
        best.tol !== undefined ? h('span', null, `tolerance ${fmt.num(best.tol, 3)}`) : null,
        h('button', { class: 'primary small', onclick: () => { if (!st.best_structure) return; const s2 = st.best_structure; s2.name = (store.structure.name || 'design') + ' (DOE best)'; store.set(s2, 'doe'); toast('best design applied to the structure', 'success'); } }, 'Apply best to structure'))));
    }
    const errs = rows.filter((r) => r.error);
    if (errs.length) results.append(h('div', { class: 'wv-warn' }, `${errs.length} failed evaluations, e.g. ${errs[0].error}`));
    if (!ok2.length) return;
    const tval = (r, k) => (LOGK.includes(k) ? (r[k] > 0 ? Math.log10(r[k]) : NaN) : r[k]);
    const ylab = (LOGK.includes(ycol) ? 'log10 ' : '') + (OBJ.find((o) => o[0] === ycol) || [0, ycol])[1];
    // scatter of objective vs each parameter
    const plots = h('div', { class: 'doe-plots' });
    P.forEach((k, i) => plots.append(lineplot({ series: [{ name: k, x: ok2.map((r) => r[k]), y: ok2.map((r) => tval(r, ycol)), points: true, color: PALETTE[i % PALETTE.length] },
      best && !best.error ? { name: 'best', x: [best[k]], y: [tval(best, ycol)], points: true, color: '#ff6b6b' } : null].filter(Boolean),
    xlabel: PDEF[k].t, ylabel: ylab, width: 420, height: 220 })));
    // Pareto: η vs bandwidth (both larger = better), or η vs tolerance
    const hasT = ok2.some((r) => r.tol !== undefined);
    const bx = hasT ? 'tol' : 'fwhm_nm';
    const pts = ok2.filter((r) => r[bx] > 0 && r.eta > 0);
    const front = pts.filter((a) => !pts.some((b) => b !== a && b.eta >= a.eta && b[bx] >= a[bx] && (b.eta > a.eta || b[bx] > a[bx]))).sort((a, b) => a[bx] - b[bx]);
    if (pts.length) plots.append(lineplot({ series: [{ name: 'designs', x: pts.map((r) => r[bx]), y: pts.map((r) => r.eta), points: true, color: '#8b95a5' },
      { name: 'Pareto front', x: front.map((r) => r[bx]), y: front.map((r) => r.eta), color: '#ff6b6b', points: front.length < 3 }],
    xlabel: hasT ? 'tolerance (worst η ratio under ±δ)' : 'bandwidth FWHM of η (nm)', ylabel: 'η_SHG/I (cm²/W)', logy: true, logx: !hasT, width: 420, height: 260, title: 'Pareto: efficiency vs ' + (hasT ? 'tolerance' : 'bandwidth') }));
    // main effects (binned means of the objective per parameter)
    const me = [];
    P.forEach((k, i) => {
      const lo = run.params[i].lo, hi = run.params[i].hi, nb = Math.min(5, Math.max(2, Math.round(Math.sqrt(ok2.length / 2))));
      const sum = Array(nb).fill(0), cnt = Array(nb).fill(0);
      ok2.forEach((r) => { const v = tval(r, ycol); if (!isFinite(v)) return; const b = hi > lo ? Math.min(nb - 1, Math.floor((r[k] - lo) / (hi - lo) * nb)) : 0; sum[b] += v; cnt[b]++; });
      const xs = [], ys = []; for (let b = 0; b < nb; b++) if (cnt[b]) { xs.push((b + 0.5) / nb); ys.push(sum[b] / cnt[b]); }
      me.push({ name: k, x: xs, y: ys, color: PALETTE[i % PALETTE.length], points: xs.length < 3 });
    });
    plots.append(lineplot({ series: me, xlabel: 'parameter (normalised low → high)', ylabel: 'mean ' + ylab, width: 420, height: 260, legend: true, title: 'Main effects' }));
    plots.append(parallel(ok2, P, ycol, tval));
    results.append(h('h3', null, 'Plots'), plots);
    // table
    const cols = [{ k: 'i', t: '#', num: true, d: 3 }, ...P.map((k) => ({ k, t: k, num: true, d: 5 })),
      { k: 'eta', t: 'η/I cm²/W', num: true }, { k: 'Q', t: 'Q', num: true }, { k: 'fwhm_nm', t: 'FWHM nm', num: true }, { k: 'lam_res_um', t: 'λr µm', num: true, d: 6 },
      { k: 'lam_err_nm', t: '|Δλ| nm', num: true }, { k: 'pair_rate', t: 'pairs/s/sr/nm/mW', num: true }, { k: 'R', t: 'R', num: true, d: 3 }, { k: 'T', t: 'T', num: true, d: 3 },
      hasT ? { k: 'tol', t: 'tol', num: true, d: 3 } : null, ok2.some((r) => r.period_tuned) ? { k: 'period_tuned', t: 'Λ tuned', num: true, d: 6 } : null, { k: 'score', t: 'score', num: true }, { k: 't_s', t: 's', num: true, d: 2 }].filter(Boolean);
    const sorted = [...ok].sort((a, b) => (b.score ?? -1e300) - (a.score ?? -1e300));
    results.append(h('h3', null, `All evaluations (${ok.length}, sorted by score; click a row to apply it)`),
      h('div', { class: 'doe-tbl' }, table(cols, sorted, { onclick: (r) => applyRow(r) })));
  }

  function applyRow(r) {
    const s = JSON.parse(JSON.stringify(store.structure));
    run.params.forEach((p) => setp(s, p.name, r[p.name]));
    if (r.period_tuned) setp(s, 'period', r.period_tuned);
    s.name = (s.name || 'design') + ` (DOE #${r.i})`;
    store.set(s, 'doe'); toast(`design #${r.i} applied to the structure`, 'success');
  }
  function setp(s, k, v) {
    const p = s.pattern, L = s.layers.find((x) => x.patterned) || s.layers[0];
    if (k === 'period') p.period_um = ['pillar_array', 'nanodisk_array', 'metalens'].includes(p.type) ? [v, v] : [v, p.period_um[1]];
    else if (k === 'period_y') p.period_um[1] = v; else if (k === 'alpha') p.alpha = v; else if (k === 'fill') p.fill = v;
    else if (k === 'etch') p.etch_um = v; else if (k === 'w') p.w_um = v; else if (k === 'd') p.d_um = v;
    else if (k === 'thickness') { const old = L.thickness_um; L.thickness_um = v; if ((p.etch_um ?? old) >= old - 1e-9 || p.etch_um > v) p.etch_um = v; }
    else if (k === 'lambda') s.source.lambda_um = v; else if (k === 'theta') s.source.theta_deg = v; else if (k === 'loss_Q') s.loss_Q = v;
  }

  function parallel(rs, P, ycol, tval) {
    const keys = [...P, ycol];
    const W = 860, H = 260, L = 40, R = 40, T = 22, B = 30;
    const svg = h('svg', { class: 'plot', width: W, height: H, viewBox: `0 0 ${W} ${H}`, style: { maxWidth: '100%', gridColumn: '1 / -1' } });
    const val = (r, k) => (k === ycol ? tval(r, k) : r[k]);
    const rg = keys.map((k) => { const v = rs.map((r) => val(r, k)).filter(isFinite); return [Math.min(...v), Math.max(...v)]; });
    const X = (i) => L + i * (W - L - R) / (keys.length - 1), Y = (i, v) => { const [a, b] = rg[i]; return H - B - (b > a ? (v - a) / (b - a) : 0.5) * (H - T - B); };
    const [sa, sb] = rg[keys.length - 1];
    rs.forEach((r) => {
      const d = keys.map((k, i) => `${i ? 'L' : 'M'}${X(i).toFixed(1)} ${Y(i, val(r, k)).toFixed(1)}`).join('');
      const c = cmap('viridis', sb > sa ? (val(r, ycol) - sa) / (sb - sa) : 0.5);
      svg.append(h('path', { d, fill: 'none', stroke: `rgb(${c})`, 'stroke-opacity': 0.75, 'stroke-width': 1.2 }));
    });
    keys.forEach((k, i) => {
      svg.append(h('line', { x1: X(i), x2: X(i), y1: T, y2: H - B, stroke: '#8b95a5' }));
      svg.append(h('text', { x: X(i), y: H - 12, 'text-anchor': 'middle' }, k === ycol ? (LOGK.includes(k) ? 'log ' : '') + k : k));
      svg.append(h('text', { x: X(i) + 3, y: T - 6, 'text-anchor': 'middle' }, fmt.num(rg[i][1], 3)));
      svg.append(h('text', { x: X(i) + 3, y: H - B + 11, 'text-anchor': 'middle' }, fmt.num(rg[i][0], 3)));
    });
    svg.append(h('text', { x: L, y: 12, style: { fontWeight: 600 } }, 'Parallel coordinates (colour = objective)'));
    return svg;
  }

  async function validate() {
    clear(valid).append(h('div', { class: 'note' }, h('span', { class: 'badge info' }, 'running'), ' evaluator vs results/ln_design (film, recommended dimer at Qm = 2e3 and lossless; ~30 s the first time)…'));
    try {
      const v = await api('/api/doe/validate?run=1');
      clear(valid).append(h('div', { class: 'card' }, h('b', null, 'Evaluator validation '), h('span', { class: 'note' }, `(${fmt.num(v.timing_s)} s) reference: ${v.source}`),
        table([{ k: 'case', t: 'case' }, { k: 'ref', t: 'reference', num: true, d: 5 }, { k: 'got', t: 'this evaluator', num: true, d: 5 }, { k: 'ratio', t: 'ratio', num: true, d: 5 },
          { k: 'verdict', t: '' }], v.rows.map((r) => ({ ...r, verdict: h('span', { class: 'badge ' + (Math.abs(r.ratio - 1) < 0.03 ? 'ok' : Math.abs(r.ratio - 1) < 0.08 ? 'warn' : 'bad') }, Math.abs(r.ratio - 1) < 0.03 ? 'within 3%' : fmt.num(100 * (r.ratio - 1), 2) + '%') })))));
    } catch (e) { clear(valid).append(h('div', { class: 'err' }, e.message)); }
  }

  store.on((s, from) => { if (root.offsetParent && from !== 'doe') controls(); });
  /** #/doe?run=<id> attaches to an existing study of this server (reload, or a link from a colleague's run). */
  async function attach(id) {
    try {
      const st = await api(`/api/doe/status?id=${encodeURIComponent(id)}&since=0`);
      run = { id, params: st.params, objective: st.objective, t0: performance.now() }; rows = [];
      clearInterval(timer); timer = setInterval(poll, 1000); poll();
    } catch (e) { toast('DOE run ' + id + ': ' + e.message); }
  }
  return { show(params) { controls(); if (params && params.run && (!run || run.id !== params.run)) attach(params.run); } };
}
