// EUV multilayer mirror designer (server/euv_api.jl): Henke/CXRO optical constants, Parratt / transfer-matrix reflectance
// with Névot–Croce or Debye–Waller roughness, R(λ), R(θ), |E|² standing wave, R vs N, (d, Γ) optimiser, sensitivity,
// design comparison, and an independent full-wave check (solver euv_ml_fdtd, src/euv_fdtd.jl with the stack gridded).
import { api, post, h, clear, toast, tabs, numField, selField, fmt, go } from '../app.js';
import { lineplot, table } from '../plot.js';

const stat = (k, v, s) => h('div', { class: 'card stat' }, h('div', { class: 'k' }, k), h('div', { class: 'v' }, v), s ? h('div', { class: 's' }, s) : null);
const badge = (ok, t) => h('span', { class: 'badge ' + (ok ? 'ok' : 'bad') }, t || (ok ? 'pass' : 'FAIL'));
const pct = (v, d = 2) => (v === null || v === undefined || !isFinite(v)) ? '–' : (100 * v).toFixed(d) + ' %';
const MATCOL = { Mo: '#5aa9ff', Si: '#f0b429', aSi: '#f0b429', MoS2: '#3ecf8e', aMoS2: '#3ecf8e', Ru: '#ff6b6b', B4C: '#b48cff', MoSi2: '#4dd0e1',
  C: '#90a4ae', SiO2: '#c0ca33', Be: '#f06292', vacuum: '#1d232c' };
const colOf = (m) => MATCOL[m] || '#ff9f5a';
const clone = (x) => JSON.parse(JSON.stringify(x));

export function create(root) {
  let st = null;                  // current stack document
  let presets = [], mats = [], res = null, opt = null, sens = null, cmp = null, consts = null, fdtd = null, busy = false;
  const left = h('div', { class: 'left euv-left', style: { width: '340px' } });
  const T = tabs([
    { id: 'spec', label: 'R(λ)', render: renderSpec },
    { id: 'ang', label: 'R(θ)', render: renderAng },
    { id: 'field', label: '|E|² in the stack', render: renderField },
    { id: 'nper', label: 'R vs N', render: renderN },
    { id: 'sens', label: 'Sensitivity', render: renderSens },
    { id: 'nk', label: 'Optical constants', render: renderNK },
    { id: 'cmp', label: 'Compare designs', render: renderCmp },
    { id: 'ver', label: 'Verify', render: renderVer },
  ]);
  const head = h('div', { class: 'euv-head' });
  root.append(h('div', { class: 'split' }, left, h('div', { class: 'right' }, head, T.bar, T.body)));

  const save = () => { try { localStorage.setItem('ms.euv.stack', JSON.stringify(st)); } catch (e) { /* private mode */ } };

  // ------------------------------------------------------------ left: stack editor
  function layerRows(list, withRole) {
    return h('div', { class: 'euv-layers' }, list.map((l, i) => h('div', { class: 'euv-layer' },
      h('span', { class: 'euv-sw', style: { background: colOf(l.material) } }),
      h('select', { onchange: (e) => { l.material = e.target.value; renderLeft(); } },
        mats.map((m) => h('option', { value: m.name, selected: m.name === l.material }, m.name))),
      h('input', { type: 'number', step: 'any', value: l.d_nm, title: 'thickness (nm)', onchange: (e) => { l.d_nm = Number(e.target.value); } }),
      h('input', { type: 'number', step: 'any', value: l.sigma_nm ?? '', placeholder: 'σ', title: 'roughness σ of the interface at the top of this layer (nm); blank = stack σ',
        onchange: (e) => { if (e.target.value === '') delete l.sigma_nm; else l.sigma_nm = Number(e.target.value); } }),
      withRole ? h('select', { title: 'role for the (d, Γ) optimiser', onchange: (e) => { if (e.target.value) l.role = e.target.value; else delete l.role; } },
        [['', 'fixed'], ['absorber', 'absorber'], ['spacer', 'spacer']].map(([v, t]) => h('option', { value: v, selected: (l.role || '') === v }, t))) : null,
      h('button', { class: 'euv-x', title: 'remove', onclick: () => { list.splice(i, 1); renderLeft(); } }, '×'))),
      h('button', { onclick: () => { list.push({ material: 'Si', d_nm: 1.0 }); renderLeft(); } }, '+ layer'));
  }
  function renderLeft() {
    clear(left);
    if (!st) { left.append(h('div', { class: 'note' }, 'loading…')); return; }
    left.append(h('h2', null, 'EUV multilayer mirror'),
      h('label', null, 'design', h('select', { class: 'euv-preset', onchange: (e) => { if (e.target.value !== '') { st = clone(presets[Number(e.target.value)]); res = opt = sens = fdtd = null; renderLeft(); compute(); } } },
        h('option', { value: '' }, '— load a preset —'), presets.map((p, i) => h('option', { value: i, selected: st.name === p.name }, p.name)))),
      h('div', { class: 'note' }, st.description || ''),
      h('div', { class: 'form' },
        numField('λ0', st, 'lambda_nm', { unit: 'nm' }), numField('AOI θ0', st, 'theta_deg', { unit: '°' }),
        selField('polarisation', st, 'pol', [['u', 'unpolarised'], ['s', 's'], ['p', 'p']]),
        numField('periods N', st, 'N', { step: 1 }), numField('roughness σ (all)', st, 'sigma_nm', { unit: 'nm' }),
        selField('roughness model', st, 'roughness', [['nc', 'Névot–Croce'], ['dw', 'Debye–Waller']]),
        selField('substrate', st, 'substrate', mats.map((m) => m.name))),
      h('h3', null, 'Cap (top → bottom)'), layerRows(st.cap, false),
      h('h3', null, 'Period (top → bottom), × N'), layerRows(st.period, true),
      h('div', { class: 'row euv-btns' },
        h('button', { class: 'primary', onclick: compute }, 'Compute'),
        h('button', { onclick: optimize, title: 'maximise R(λ0, θ0) over d and Γ = d_absorber/d (grid + Nelder–Mead)' }, 'Optimise d, Γ'),
        h('button', { onclick: () => { T.show('sens'); runSens(); } }, 'Sensitivity'),
        h('button', { onclick: () => { T.show('cmp'); runCmp(); } }, 'Compare presets')),
      h('div', { class: 'wv-warn' }, 'Model: Henke/CXRO independent-atom optical constants; planar layers; roughness as a specular Névot–Croce / Debye–Waller factor (diffuse scatter not computed). Interdiffusion is modelled by explicit interlayers (e.g. MoSi2).'));
    save();
  }

  // ------------------------------------------------------------ actions
  async function compute() {
    if (busy) return; busy = true;
    clear(head).append(h('div', { class: 'note' }, h('span', { class: 'badge info' }, 'computing'), ' reflectance, spectra, fields…'));
    try { res = await post('/api/euv/reflect', { stack: st }); renderHead(); T.refresh(); } catch (e) { clear(head).append(h('div', { class: 'err' }, e.message)); toast(e.message); }
    busy = false;
  }
  async function optimize() {
    clear(head).append(h('div', { class: 'note' }, h('span', { class: 'badge info' }, 'optimising'), ' d and Γ…'));
    try {
      opt = await post('/api/euv/optimize', { stack: st });
      const nm = st.name; st = opt.stack; st.name = nm; renderLeft();
      toast(`optimised: d = ${opt.d_nm.toFixed(3)} nm, Γ = ${opt.gamma.toFixed(3)}, R = ${pct(opt.R)} (was ${pct(opt.before.R)})`, 'success');
      await compute();
    } catch (e) { clear(head).append(h('div', { class: 'err' }, e.message)); toast(e.message); }
  }
  async function runSens() {
    sens = 'busy'; T.refresh();
    try { sens = await post('/api/euv/sensitivity', { stack: st }); } catch (e) { sens = null; toast(e.message); }
    T.refresh();
  }
  async function runCmp() {
    cmp = 'busy'; T.refresh();
    try { cmp = await post('/api/euv/compare', { stacks: presets }); } catch (e) { cmp = null; toast(e.message); }
    T.refresh();
  }

  // ------------------------------------------------------------ result header
  function renderHead() {
    const m = res.metrics, c = res.checks;
    clear(head).append(h('div', { class: 'cards euv-cards' },
      stat(`R at ${st.lambda_nm} nm, ${st.theta_deg}°`, pct(m.R), `s ${pct(m.Rs)} · p ${pct(m.Rp)}`),
      stat('peak R', pct(m.R_peak), `at λ = ${fmt.num(m.lambda_peak_nm, 4)} nm`),
      stat('bandwidth (FWHM)', fmt.num(m.fwhm_nm, 3) + ' nm', `λ/Δλ = ${fmt.num(m.resolving_power, 3)}`),
      stat('angular acceptance', `0 … ${fmt.num(m.theta_half_hi_deg, 3)}°`, 'R ≥ ½ R_max at λ0'),
      stat('period d, Γ', `${fmt.num(m.period_nm, 4)} nm, ${fmt.num(m.gamma, 2)}`, `Bragg (refraction-corrected) λ = ${fmt.num(m.lambda_bragg_nm, 4)} nm`),
      stat('N → ∞', pct(m.R_inf), m.N99 ? `99 % of R∞ at N = ${m.N99}` : ''),
      stat('transmitted / absorbed', `${pct(m.T, 1)} / ${pct(m.A, 1)}`, m.sharp ? 'sharp interfaces' : 'absorbed includes roughness loss')),
      h('div', { class: 'note' }, 'checks: Parratt vs transfer matrix ', fmt.num(c.parratt_vs_tmm, 2), ' ', badge(c.parratt_vs_tmm < 1e-12),
        ' · Parratt vs Abelès (σ = 0) ', fmt.num(c.parratt_vs_abeles_sharp, 2), ' ', badge(c.parratt_vs_abeles_sharp < 1e-12),
        ' · R + T + ΣA − 1 (σ = 0) ', fmt.num(c.energy_balance_sharp, 2), ' ', badge(c.energy_balance_sharp < 1e-10)));
  }
  const needRes = (el) => { if (!res) { el.append(h('div', { class: 'note' }, 'Press Compute.')); return false; } return true; };

  function renderSpec(el) {
    if (!needRes(el)) return;
    const s = res.spectrum, m = res.metrics;
    el.append(h('div', { class: 'euv-grid' },
      lineplot({ series: [{ name: 'R (' + st.pol + ')', x: s.lambda_nm, y: s.R }, { name: 'Rs', x: s.lambda_nm, y: s.Rs, dash: '4 3' }, { name: 'Rp', x: s.lambda_nm, y: s.Rp, dash: '2 3' }],
        xlabel: 'λ (nm)', ylabel: 'reflectance', width: 760, height: 330, title: `R(λ) at θ = ${st.theta_deg}°`,
        vlines: [{ x: Number(st.lambda_nm), label: 'λ0' }, { x: m.lambda_bragg_nm, color: '#ff6b6b' }], hlines: [{ y: m.R_peak / 2 }] })),
      h('div', { class: 'note' }, `Dashed red line: modified Bragg law m λ = 2 d cos θ √(1 − 2δ̄/cos²θ) with the thickness-averaged δ̄ = ${fmt.num(m.delta_bar, 4)}; it ignores absorption and the standing-wave weighting, so the true peak sits ${fmt.num(m.lambda_peak_nm - m.lambda_bragg_nm, 3)} nm away.`),
      (res.notes || []).map((n) => h('div', { class: 'note' }, n)));
  }
  function renderAng(el) {
    if (!needRes(el)) return;
    const a = res.angular;
    el.append(lineplot({ series: [{ name: 'R', x: a.theta_deg, y: a.R }, { name: 'Rs', x: a.theta_deg, y: a.Rs, dash: '4 3' }, { name: 'Rp', x: a.theta_deg, y: a.Rp, dash: '2 3' }],
      xlabel: 'angle of incidence θ (°)', ylabel: 'reflectance', width: 760, height: 330, title: `R(θ) at λ = ${st.lambda_nm} nm`,
      vlines: [{ x: Number(st.theta_deg) }], hlines: [{ y: Math.max(...a.R) / 2 }] }),
      h('div', { class: 'note' }, 'Near normal incidence s and p are degenerate; p falls faster at larger angles (towards the EUV Brewster angle ≈ 45°).'));
  }
  function renderField(el) {
    if (!needRes(el)) return;
    const f = res.field;
    const W = 760, Lm = 62, Rm = 14;
    const z0 = f.z_nm[0], z1 = f.z_nm[f.z_nm.length - 1];
    const X = (z) => Lm + (z - z0) / (z1 - z0) * (W - Lm - Rm);
    const strip = h('svg', { class: 'plot euv-strip', width: W, height: 26, viewBox: `0 0 ${W} 26`, style: { maxWidth: '100%' } },
      f.bands.map((b) => h('rect', { x: X(b.z0), y: 2, width: Math.max(0.5, X(Math.min(b.z1, z1)) - X(b.z0)), height: 20, fill: colOf(b.material) }, h('title', null, `${b.material} ${fmt.num(b.z0, 4)}–${fmt.num(b.z1, 4)} nm`))));
    const used = [...new Set(f.bands.map((b) => b.material))];
    el.append(lineplot({ series: [{ name: '|E|² / |E_inc|²', x: f.z_nm, y: f.I, color: '#f0b429' }], xlabel: 'depth z (nm), 0 = top surface', ylabel: '|E|²', width: W, height: 300,
      title: `standing wave at λ = ${st.lambda_nm} nm, θ = ${st.theta_deg}°`, vlines: [{ x: 0 }] }), strip,
    h('div', { class: 'legend' }, used.map((m) => h('span', null, h('span', { class: 'euv-sw', style: { background: colOf(m) } }), ' ', m, ' '))),
    h('div', { class: 'note' }, 'At the Bragg peak the standing wave has one node and one antinode per period: for Mo/Si the nodes sit near the bottom (Mo-on-Si) interface of each Mo layer and the antinodes in the Si, so a thin Mo (Γ ≈ 0.4) loses little to absorption. A cap absorbs least where |E|² is low; a mask absorber, placed above the antinode at the surface, absorbs most.'),
    res.metrics.absorbed_by_material_sharp ? h('div', { class: 'note' }, 'absorbed fraction by material (σ = 0): ',
      Object.entries(res.metrics.absorbed_by_material_sharp).map(([k, v]) => `${k} ${pct(v)}`).join(' · ')) : null);
  }
  function renderN(el) {
    if (!needRes(el)) return;
    const v = res.vs_N, m = res.metrics;
    el.append(lineplot({ series: [{ name: 'R(N)', x: v.N, y: v.R, points: true }], xlabel: 'number of periods N', ylabel: `R at ${st.lambda_nm} nm`, width: 760, height: 320,
      hlines: [{ y: m.R_inf, color: '#ff6b6b' }], vlines: m.N99 ? [{ x: m.N99 }] : [] }),
    h('div', { class: 'note' }, `Red line: semi-infinite stack (Bloch eigenvector of the period matrix), R∞ = ${pct(m.R_inf, 3)}. N99 = ${m.N99 ?? '–'} periods reach 99 % of it; more periods only narrow the bandwidth.`));
  }
  function renderSens(el) {
    if (sens === 'busy') { el.append(h('div', { class: 'note' }, h('span', { class: 'badge info' }, 'computing'), ' roughness, period, Γ, cap and Monte Carlo scans…')); return; }
    if (!sens) { el.append(h('button', { class: 'primary', onclick: runSens }, 'Run sensitivity analysis')); return; }
    const s = sens;
    el.append(h('div', { class: 'euv-grid' },
      lineplot({ series: [{ name: 'R', x: s.sigma.sigma_nm, y: s.sigma.R }], xlabel: 'interface roughness σ (nm, all interfaces)', ylabel: 'R at λ0', width: 470, height: 260 }),
      lineplot({ series: [{ name: 'R', x: s.period_error.pct, y: s.period_error.R }], xlabel: 'period error Δd/d (%)', ylabel: 'R at λ0', width: 470, height: 260, hlines: [{ y: s.R0 - 0.01 }] }),
      lineplot({ series: [{ name: 'R', x: s.gamma.gamma, y: s.gamma.R }], xlabel: 'Γ = d_absorber / d (d fixed)', ylabel: 'R at λ0', width: 470, height: 260 }),
      s.cap ? lineplot({ series: [{ name: 'R', x: s.cap.d_nm, y: s.cap.R }], xlabel: `${s.cap.material} cap thickness (nm)`, ylabel: 'R at λ0', width: 470, height: 260 }) : null),
    h('h3', null, `Random layer-thickness errors (Gaussian, every layer independent; ${s.nmc} samples, seed ${s.seed})`),
    table([{ k: 'tau_nm', t: 'rms error τ (nm)', num: true }, { k: 'mean', t: 'mean R', num: true }, { k: 'std', t: 'std R', num: true }, { k: 'min', t: 'worst R', num: true }], s.monte_carlo),
    h('div', { class: 'note' }, `Design R = ${pct(s.R0)}. Period tolerance for −1 % (absolute) R at λ0: ±${fmt.num(s.period_error.tol_pct_1pt, 2)} %.` + (s.cap ? ` Best ${s.cap.material} cap: ${fmt.num(s.cap.best_d_nm, 2)} nm (R = ${pct(s.cap.best_R)}).` : '')));
  }
  async function renderNK(el) {
    const ms = [...new Set([...st.cap, ...st.period].map((l) => l.material).concat(['Mo', 'Si', 'MoS2', 'S']))];
    el.append(h('div', { class: 'note' }, 'loading…'));
    try {
      const [c, tab] = await Promise.all([post('/api/euv/constants', { materials: ms, lmin: 11, lmax: 15, n: 201 }), api('/api/euv/materials?lambda_nm=13.5')]);
      clear(el).append(h('div', { class: 'euv-grid' },
        lineplot({ series: c.series.map((s) => ({ name: s.name, x: c.lambda_nm, y: s.delta, color: colOf(s.name) })), xlabel: 'λ (nm)', ylabel: 'δ = 1 − Re n', width: 470, height: 280, legend: true, vlines: [{ x: 13.5 }] }),
        lineplot({ series: c.series.map((s) => ({ name: s.name, x: c.lambda_nm, y: s.beta, color: colOf(s.name) })), xlabel: 'λ (nm)', ylabel: 'β = Im n', width: 470, height: 280, legend: true, vlines: [{ x: 13.5 }] })),
      h('h3', null, 'Library at 13.5 nm: Henke f1, f2 + formula + density, against CXRO\'s own calculator'),
      table([{ k: 'name', t: 'material' }, { k: 'formula', t: 'formula' }, { k: 'density', t: 'ρ (g/cm³)', num: true }, { k: 'delta', t: 'δ', num: true, d: 5 }, { k: 'cxro_delta', t: 'δ CXRO', num: true, d: 5 },
        { k: 'beta', t: 'β', num: true, d: 5 }, { k: 'cxro_beta', t: 'β CXRO', num: true, d: 5 }, { k: 'errpct', t: 'max rel. diff', num: true }, { k: 'note', t: 'note' }],
      tab.materials.map((m) => Object.assign({}, m, { errpct: m.err_delta !== undefined ? Math.max(Math.abs(m.err_delta), Math.abs(m.err_beta)) : undefined }))),
      h('div', { class: 'note' }, 'Source: ' + tab.source + '. The Si L2,3 edge (99.8 eV, 12.4 nm) sets the short-wavelength end of the Mo/Si window; sulfur adds absorption but little refractive contrast at 13.5 nm.'));
    } catch (e) { clear(el).append(h('div', { class: 'err' }, e.message)); }
  }
  function renderCmp(el) {
    if (cmp === 'busy') { el.append(h('div', { class: 'note' }, h('span', { class: 'badge info' }, 'computing'), ' every preset…')); return; }
    if (!cmp) { el.append(h('button', { class: 'primary', onclick: runCmp }, 'Compare all preset designs')); return; }
    el.append(table([{ k: 'name', t: 'design' }, { k: 'Rp', t: 'R(13.5 nm, 6°)' }, { k: 'Rpk', t: 'peak R' }, { k: 'lambda_peak_nm', t: 'λ peak (nm)', num: true, d: 4 }, { k: 'fwhm_nm', t: 'FWHM (nm)', num: true, d: 3 },
      { k: 'theta_half_hi_deg', t: 'θ½ (°)', num: true, d: 3 }, { k: 'Ri', t: 'R∞' }, { k: 'N99', t: 'N99' }, { k: 'period_nm', t: 'd (nm)', num: true, d: 4 }, { k: 'gamma', t: 'Γ', num: true, d: 3 }, { k: 'R3', t: 'R at σ = 0.3 nm' }],
    cmp.rows.map((r) => Object.assign({}, r, { Rp: pct(r.R), Rpk: pct(r.R_peak), Ri: pct(r.R_inf), R3: pct(r.R_sigma03) })), { onclick: (r) => { const p = presets.find((x) => x.name === r.name); if (p) { st = clone(p); renderLeft(); compute(); } } }),
    h('div', { class: 'note' }, 'Click a row to load the design. "R at σ = 0.3 nm" puts the same Névot–Croce roughness on every interface of every design, for a like-for-like comparison.'));
  }

  // ------------------------------------------------------------ independent verification
  async function runFdtd() {
    try {
      const p = await post('/api/euv/fdtd_params', { stack: st, h_nm: [0.5, 0.25] });
      const j = await post('/api/jobs', { solver: 'euv_ml_fdtd', node: 'local', structure: {}, params: p });
      fdtd = { id: j.jobs[0].id, state: 'running', params: p }; T.refresh();
      const poll = async () => {
        const r = await api('/api/job?id=' + fdtd.id);
        fdtd.state = r.status.state; fdtd.result = r.result; fdtd.log = r.log;
        if (T.current() === 'ver') T.refresh();
        if (fdtd.state === 'running' || fdtd.state === 'queued') setTimeout(poll, 3000);
      };
      setTimeout(poll, 2000);
    } catch (e) { toast('FDTD job: ' + e.message); }
  }
  function renderVer(el) {
    el.append(h('h3', null, 'Independent methods on this stack'));
    if (res) {
      const c = res.checks;
      el.append(table([{ k: 'k', t: 'check' }, { k: 'v', t: 'max |Δr|', num: true }, { k: 'ok', t: '' }], [
        { k: 'Parratt recursion vs 2×2 transfer matrices (with roughness)', v: c.parratt_vs_tmm, ok: badge(c.parratt_vs_tmm < 1e-12) },
        { k: 'Parratt vs Abelès characteristic matrix (σ = 0)', v: c.parratt_vs_abeles_sharp, ok: badge(c.parratt_vs_abeles_sharp < 1e-12) },
        { k: 'R + T + Σ k0 Im ε ∫|E|² dz / cos θ − 1 (σ = 0)', v: c.energy_balance_sharp, ok: badge(c.energy_balance_sharp < 1e-10) }]));
    }
    el.append(h('h3', null, 'Full-wave check: CW complex-field FDTD (src/euv_fdtd.jl) with every layer gridded'),
      h('div', { class: 'note' }, 'Runs as a local job (solver euv_ml_fdtd, compact4, h = 0.5 and 0.25 nm; single-threaded, roughly 10 min for h = 0.5 and 40 min for h = 0.25 on a busy laptop). Sharp interfaces: the FDTD has no roughness model, so it checks the σ = 0 stack.'),
      h('div', { class: 'row' }, h('button', { class: 'primary', onclick: runFdtd, disabled: fdtd && fdtd.state === 'running' }, 'Run FDTD check (job)'),
        fdtd ? h('button', { onclick: () => go('jobs', { id: fdtd.id }) }, 'open job') : null));
    if (!fdtd) return;
    el.append(h('div', { class: 'note' }, `job ${fdtd.id}: `, h('span', { class: 'badge ' + (fdtd.state === 'done' ? 'ok' : fdtd.state === 'failed' ? 'bad' : 'info') }, fdtd.state)));
    const r = fdtd.result;
    if (r && r.rows) {
      const m = r.metrics;
      el.append(table([{ k: 'h_nm', t: 'h (nm)', num: true }, { k: 'nz', t: 'nz', num: true }, { k: 'Rs', t: 'R_s FDTD', num: true, d: 6 }, { k: 'Rp', t: 'R_p FDTD', num: true, d: 6 },
        { k: 'err_rs', t: '|Δr_s| vs TMM', num: true }, { k: 'err_rp', t: '|Δr_p| vs TMM', num: true }, { k: 'wall_s', t: 'wall (s)', num: true }], r.rows),
      h('div', { class: 'note' }, `TMM (EUVFDTD.tmm_gamma): R_s = ${fmt.num(m.R_s_tmm, 6)}, R_p = ${fmt.num(m.R_p_tmm, 6)}; studio Parratt vs EUVFDTD TMM ${fmt.num(m.parratt_vs_euvtmm, 2)}. ` +
        `Observed order ${fmt.num(m.order, 3)}; Richardson-extrapolated |Δr| = ${fmt.num(m.err_r_richardson, 2)}.`));
    } else if (fdtd.state === 'failed') el.append(h('pre', { class: 'err' }, (fdtd.log || '').slice(-2000)));
  }

  // ------------------------------------------------------------ init
  // URL parameters (used by the guide's links and screenshots): #/euv?preset=<index>&tab=<spec|ang|field|nper|sens|nk|cmp|ver>
  async function applyParams(params) {
    if (params.preset !== undefined && presets[Number(params.preset)]) { st = clone(presets[Number(params.preset)]); res = opt = sens = fdtd = null; renderLeft(); }
    if (params.optimize) { await optimize(); } else { await compute(); }
    if (params.tab) {
      T.show(params.tab);
      if (params.tab === 'sens') await runSens();
      if (params.tab === 'cmp') await runCmp();
    }
  }
  async function init(params) {
    try {
      const [p, m] = await Promise.all([api('/api/euv/presets'), api('/api/euv/materials?lambda_nm=13.5')]);
      presets = p.presets; mats = m.materials;
      let saved = null; try { saved = JSON.parse(localStorage.getItem('ms.euv.stack') || 'null'); } catch (e) { /* none */ }
      st = saved && saved.period ? saved : clone(presets[0]);
      renderLeft();
      await applyParams(params || {});
    } catch (e) { clear(left).append(h('div', { class: 'err' }, e.message)); }
  }
  let started = false;
  return {
    show(params) { if (!started) { started = true; renderLeft(); return init(params); } if (params && Object.keys(params).length) return applyParams(params); },
    context() { return st ? h('span', null, 'EUV ', h('b', null, st.name || 'stack'), h('span', { class: 'dim' }, ` · ${st.N} periods · λ0 = ${st.lambda_nm} nm · θ0 = ${st.theta_deg}°`)) : null; },
  };
}
