// Cloaking-device designer: scattering-cancellation (plasmonic / ENZ shell) cloaks of cylinders and spheres, mantle
// (metasurface) cloaks, and the reduced-parameter transformation-optics cylinder cloak, by exact multilayer Mie series
// (server/cloak_api.jl, src/cloak.jl). Full-wave check: MEEP 2D FDTD job (solver meep_cloak on spark).
import { api, post, h, clear, toast, tabs, numField, selField, fmt, go, refreshContext } from '../app.js';
import { lineplot, heatmap, colorbar, table } from '../plot.js';

const UNITS = { nm: 1e-3, 'µm': 1, mm: 1e3, cm: 1e4 };
const stat = (k, v, s, cls) => h('div', { class: 'card stat' + (cls ? ' ' + cls : '') }, h('div', { class: 'k' }, k), h('div', { class: 'v' }, v), s ? h('div', { class: 's' }, s) : null);
const badge = (ok, t) => h('span', { class: 'badge ' + (ok ? 'ok' : 'bad') }, t || (ok ? 'pass' : 'FAIL'));

export function create(root) {
  // o holds lengths in the display unit (o.unit); spec() converts to µm
  const o = { unit: 'nm', geometry: 'cylinder', pol: 'TM', kind: 'shell', lam: 500, lo: 400, hi: 700, npts: 151, eps_b: 1,
    core_re: 4, core_im: 0, core_pec: 'no', a: 50, mat: 'Ag', sh_re: 0.1, sh_im: 0, dr_inf: 1, dr_wp: 9, dr_g: 0.05, b: 61.5,
    mr: 55, X: 100, R: 0, disp: 'inductive', R2: 100, loss: 0, goal: 'point', meep_res: 400 };
  let res = null, presets = [], busy = false, lastSpec = null;
  const left = h('div', { class: 'left', style: { width: '330px' } });
  const T = tabs([
    { id: 'spec', label: 'Scattering spectrum', render: renderSpec },
    { id: 'orders', label: 'Multipole orders', render: renderOrders },
    { id: 'fields', label: 'Near field', render: renderFields },
    { id: 'far', label: 'Far field', render: renderFar },
    { id: 'checks', label: 'Checks & tolerance', render: renderChecks },
  ]);
  root.append(h('div', { class: 'split' }, left, h('div', { class: 'right' }, T.bar, T.body)));

  const U = () => UNITS[o.unit];
  function spec() {
    const u = U();
    const s = { geometry: o.geometry, pol: o.pol, kind: o.kind, lambda_um: o.lam * u, band: [o.lo * u, o.hi * u], npts: o.npts, eps_b: o.eps_b,
      core: { eps: o.core_pec === 'yes' ? 'pec' : [o.core_re, o.core_im], radius_um: o.a * u } };
    if (o.kind === 'shell') {
      const m = o.mat === 'const' ? { eps: [o.sh_re, o.sh_im] } : o.mat === 'drude' ? { drude: [o.dr_inf, o.dr_wp, o.dr_g] } : o.mat;
      s.shell = { material: m, radius_um: o.b * u };
    }
    if (o.kind === 'mantle') s.mantle = { radius_um: o.mr * u, X_ohm: o.X, R_ohm: o.R, dispersion: o.disp };
    if (o.kind === 'to_reduced') s.to = { R2_um: o.R2 * u, loss_tan: o.loss };
    return s;
  }
  function loadSpec(s) {
    const L = [s.lambda_um, s.core.radius_um];
    o.unit = L[0] >= 5000 ? 'mm' : L[0] >= 2 ? 'µm' : 'nm';
    const u = U();
    o.geometry = s.geometry || 'cylinder'; o.pol = s.pol || 'TM'; o.kind = s.kind || 'shell';
    const r = (x) => Number(x.toPrecision(9));
    o.lam = r(s.lambda_um / u); o.lo = r(s.band[0] / u); o.hi = r(s.band[1] / u); o.npts = s.npts || 121; o.eps_b = s.eps_b || 1;
    if (s.core.eps === 'pec') o.core_pec = 'yes'; else { o.core_pec = 'no'; o.core_re = s.core.eps[0]; o.core_im = s.core.eps[1] || 0; }
    o.a = r(s.core.radius_um / u);
    if (s.shell) {
      const m = s.shell.material;
      if (typeof m === 'string') o.mat = m; else if (m.eps) { o.mat = 'const'; o.sh_re = m.eps[0]; o.sh_im = m.eps[1] || 0; } else if (m.drude) { o.mat = 'drude'; [o.dr_inf, o.dr_wp, o.dr_g] = m.drude; }
      o.b = r(s.shell.radius_um / u);
    }
    if (s.mantle) { o.mr = r(s.mantle.radius_um / u); o.X = s.mantle.X_ohm; o.R = s.mantle.R_ohm || 0; o.disp = s.mantle.dispersion || 'inductive'; }
    if (s.to) { o.R2 = r(s.to.R2_um / u); o.loss = s.to.loss_tan || 0; }
  }
  function setUnit(nu) {
    const f = U() / UNITS[nu];
    ['lam', 'lo', 'hi', 'a', 'b', 'mr', 'R2'].forEach((k) => { o[k] = Number((o[k] * f).toPrecision(8)); });
    o.unit = nu; renderLeft();
  }

  function renderLeft() {
    const un = o.unit;
    clear(left).append(
      h('h2', null, 'Cloak designer'),
      presets.length ? selField('worked example', o, 'preset', [['', '— choose —'], ...presets.map((p) => [p.id, p.label])], { onchange: (id) => { const p = presets.find((x) => x.id === id); if (p) { loadSpec(p.spec); renderLeft(); solve(); } } }) : null,
      h('div', { class: 'form' },
        selField('geometry', o, 'geometry', [['cylinder', 'cylinder (2D)'], ['sphere', 'sphere']], { onchange: renderLeft }),
        o.geometry === 'cylinder' ? selField('polarisation', o, 'pol', [['TM', 'TM: E along axis (Ez)'], ['TE', 'TE: H along axis (Hz)']]) : null,
        selField('cloak', o, 'kind', o.geometry === 'cylinder' ?
          [['shell', 'scattering-cancellation shell'], ['mantle', 'mantle (metasurface sheet)'], ['to_reduced', 'reduced TO cloak (PEC core)'], ['none', 'none (bare object)']] :
          [['shell', 'scattering-cancellation shell'], ['none', 'none (bare object)']], { onchange: renderLeft }),
        selField('length unit', o, 'unit', Object.keys(UNITS), { onchange: setUnit })),
      h('h3', null, 'Source'),
      h('div', { class: 'form' }, numField('design λ0', o, 'lam', { unit: un }), numField('band from', o, 'lo', { unit: un }), numField('band to', o, 'hi', { unit: un }),
        numField('points', o, 'npts', { step: 1 }), numField('host ε_b', o, 'eps_b'),
        h('div', { class: 'note' }, (() => { const f = 299.792458 / (o.lam * U()); return f >= 1 ? `f0 = ${fmt.num(f, 4)} THz` : `f0 = ${fmt.num(1000 * f, 4)} GHz`; })())),
      h('h3', null, 'Object to hide (core)'),
      h('div', { class: 'form' },
        selField('PEC core', o, 'core_pec', ['no', 'yes'], { onchange: renderLeft }),
        o.core_pec === 'no' ? [numField('Re ε_core', o, 'core_re'), numField('Im ε_core', o, 'core_im')] : null,
        numField('core radius a', o, 'a', { unit: un }),
        h('div', { class: 'note' }, `D = ${fmt.num(2 * o.a, 4)} ${un} = λ0/${fmt.num(o.lam / (2 * o.a), 3)}`)),
      o.kind === 'shell' ? [h('h3', null, 'Cloak shell'), h('div', { class: 'form' },
        selField('material', o, 'mat', [['Ag', 'Ag (Rakić LD)'], ['Au', 'Au (Rakić LD)'], ['const', 'constant ε'], ['drude', 'Drude (εinf, ωp, γ)']], { onchange: renderLeft }),
        o.mat === 'const' ? [numField('Re ε_shell', o, 'sh_re'), numField('Im ε_shell', o, 'sh_im')] : null,
        o.mat === 'drude' ? [numField('ε∞', o, 'dr_inf'), numField('ωp', o, 'dr_wp', { unit: 'eV' }), numField('γ', o, 'dr_g', { unit: 'eV' })] : null,
        numField('outer radius b', o, 'b', { unit: un }),
        h('div', { class: 'note' }, `thickness ${fmt.num(o.b - o.a, 4)} ${un}, γ = a/b = ${fmt.num(o.a / o.b, 4)}`))] : null,
      o.kind === 'mantle' ? [h('h3', null, 'Mantle (surface impedance Z_s = R + jX)'), h('div', { class: 'form' },
        numField('sheet radius a_c', o, 'mr', { unit: un }), numField('X_s at λ0', o, 'X', { unit: 'Ω' }), numField('R_s', o, 'R', { unit: 'Ω' }),
        selField('X(ω)', o, 'disp', [['inductive', 'inductive (X ~ ω)'], ['capacitive', 'capacitive (X ~ 1/ω)'], ['constant', 'constant']])),
        h('div', { class: 'note' }, 'e^{+jωt} convention: X > 0 inductive, X < 0 capacitive.')] : null,
      o.kind === 'to_reduced' ? [h('h3', null, 'Reduced TO shell (Schurig 2006)'), h('div', { class: 'form' },
        numField('outer radius R2', o, 'R2', { unit: un }), numField('loss tangent', o, 'loss')),
        h('div', { class: 'note' }, 'μ_r = ((r−R1)/r)², μ_φ = 1, ε_z = (R2/(R2−R1))², around the PEC core R1 = a; E ∥ axis only.')] : null,
      h('div', { class: 'row', style: { flexWrap: 'wrap', gap: '6px' } },
        h('button', { class: 'primary', onclick: solve }, 'Solve'),
        (o.kind === 'shell' || o.kind === 'mantle') ? [
          selField('optimise for', o, 'goal', [['point', 'λ0 only'], ['band', 'whole band (mean)']]),
          h('button', { onclick: design, title: 'quasi-static start, then golden-section search of the exact σ_sca' }, o.kind === 'shell' ? 'Optimise shell radius' : 'Optimise X_s'),
          h('button', { onclick: useQS, title: 'set the parameter to the quasi-static cancellation value' }, 'Quasi-static value')] : null),
      (o.geometry === 'cylinder' && (o.kind === 'shell' || o.kind === 'none') && o.core_pec === 'no') ? [h('h3', null, 'Full-wave check'),
        h('div', { class: 'form' }, numField('MEEP px/µm', o, 'meep_res', { step: 1 })),
        h('button', { onclick: verify, title: 'POST /api/jobs solver meep_cloak on spark (empty, bare and cloaked 2D FDTD runs)' }, 'Verify with MEEP (job)')] : null,
      h('div', { class: 'wv-warn' }, 'Exact series for ideal circular geometry, isotropic local materials. A 2D cylinder σ is a scattering width (per unit length).'));
  }

  async function run(path, body, what) {
    if (busy) return; busy = true;
    clear(T.body).append(h('div', { class: 'note' }, h('span', { class: 'badge info' }, 'computing'), ` ${what}…`));
    const t = performance.now();
    try {
      lastSpec = body; res = await post(path, body); res._rt = (performance.now() - t) / 1000;
      if (res.design) { applyDesign(res.design); renderLeft(); }
      T.refresh(); refreshContext();
    } catch (e) { clear(T.body).append(h('div', { class: 'err' }, e.message)); toast(e.message); }
    busy = false;
  }
  const solve = () => run('/api/cloak/solve', spec(), 'Mie series over the band, near fields, checks');
  const design = () => run('/api/cloak/design', { ...spec(), goal: o.goal }, 'optimising');
  function applyDesign(d) {
    const u = U();
    if (d.key === 'shell.radius_um') o.b = Number((d.value / u).toPrecision(6));
    if (d.key === 'mantle.X_ohm') o.X = Number(d.value.toPrecision(6));
  }
  function useQS() {
    const q = res && res.quasi_static;
    if (!q) { toast('solve first', 'warning'); return; }
    if (o.kind === 'shell' && q.radius_um) o.b = Number((q.radius_um / U()).toPrecision(6));
    else if (o.kind === 'mantle' && q.X_ohm) o.X = Number(q.X_ohm.toPrecision(6));
    else { toast(q.note || 'no quasi-static value', 'warning'); return; }
    renderLeft(); solve();
  }
  async function verify() {
    if (!res || !res.bare) { toast('solve first', 'warning'); return; }
    try {
      const j = await post('/api/jobs', { solver: 'meep_cloak', node: 'spark', structure: { name: 'cloak' },
        params: { cloak: spec(), resolution: o.meep_res, npts: 61, mie: { lambda_um: res.lambda_um, sca_bare: res.bare.sca, sca_cloak: res.cloak.sca } } });
      toast(`MEEP job ${j.jobs[0].id} started on spark`, 'success'); go('jobs', { id: j.jobs[0].id });
    } catch (e) { toast('MEEP job: ' + e.message); }
  }

  // ------------------------------------------------------------ result tabs
  const L = () => UNITS[o.unit];
  const lamX = () => res.lambda_um.map((x) => x / L());
  function header() {
    const m = res.metrics, sph = res.spec.geometry === 'sphere', un = o.unit;
    const b10 = m.band10;
    return [h('div', { class: 'note' }, h('span', { class: 'badge ok' }, 'done'), ` ${fmt.num(res._rt)} s · ${res.units} · N = ${m.N} orders` + (res.design ? ` · optimised ${res.design.name} = ${fmt.num(res.design.value / (res.design.unit === 'µm' ? L() : 1), 5)} ${res.design.unit === 'µm' ? un : res.design.unit} (quasi-static ${fmt.num(res.design.qs === null ? NaN : res.design.qs / (res.design.unit === 'µm' ? L() : 1), 5)})` : '')),
      h('div', { class: 'cards' },
        stat('σ_sca reduction at λ0', fmt.num(m.reduction_dB, 3) + ' dB', `bare ${fmt.num(m.sca_bare_norm, 3)} → cloaked ${fmt.num(m.sca_cloak_norm, 3)} × ${sph ? 'πa²' : '2a'}`, m.reduction_dB >= 10 ? 'cloak-good' : 'cloak-bad'),
        stat('10 dB bandwidth', b10 ? fmt.num(b10.frac_pct, 3) + ' %' : '—', b10 ? `${fmt.num(b10.lo_um / L(), 4)} – ${fmt.num(b10.hi_um / L(), 4)} ${un}${b10.open_lo || b10.open_hi ? ' (band edge reached)' : ''}` : 'reduction < 10 dB at λ0'),
        (Math.abs(m.abs_cloak) < 1e-10 * m.sca_bare ? stat('absorption (cloaked)', '0', 'lossless (|σ_abs| < 1e-10 σ_sca,bare)') :
          stat('absorption (cloaked)', fmt.num(m.abs_cloak / (sph ? Math.PI * o.a * o.a * L() * L() : 2 * o.a * L()), 3) + (sph ? ' πa²' : ' × 2a'), `σ_abs / σ_sca,bare = ${fmt.num(m.abs_over_bare_sca, 3)}`)),
        stat('σ_ext reduction', fmt.num(m.ext_reduction_dB, 3) + ' dB', 'extinction = scattering + absorption'),
        stat(sph ? 'σ_sca / λ0² (bare → cloak)' : 'σ_sca / λ0 (bare → cloak)', `${fmt.num(m.sca_bare_over_lambda, 3)} → ${fmt.num(m.sca_cloak_over_lambda, 3)}`, '')),
    ];
  }
  function empty(el) { if (!res) { el.append(h('div', { class: 'note' }, 'Choose a worked example or set the spec and press Solve.')); return true; } return false; }

  function renderSpec(el) {
    if (empty(el)) return;
    const x = lamX(), un = o.unit, m = res.metrics;
    const vl = [{ x: res.spec.lambda_um / L(), color: '#8b95a5' }];
    const bw = m.band10 ? [{ x: m.band10.lo_um / L(), color: '#3ecf8e' }, { x: m.band10.hi_um / L(), color: '#3ecf8e' }] : [];
    el.append(header(),
      h('div', { class: 'ml-grid' },
        lineplot({ title: 'scattering ' + (res.spec.geometry === 'sphere' ? 'cross section (µm²)' : 'width (µm)'), series: [
          { name: 'σ_sca bare', x, y: res.bare.sca, color: '#8b95a5' }, { name: 'σ_sca cloaked', x, y: res.cloak.sca, color: '#5aa9ff', width: 2.2 },
          { name: 'σ_abs cloaked', x, y: res.cloak.abs.map((v, i) => (v > 1e-10 * res.bare.sca[i] ? v : null)), color: '#ff9f5a', dash: '4 3' },
          { name: 'σ_ext cloaked', x, y: res.cloak.ext, color: '#b48cff', dash: '2 2' }],
        xlabel: `λ (${un})`, ylabel: 'σ', logy: true, width: 560, height: 300, vlines: vl }),
        lineplot({ title: 'reduction 10 log10(σ_bare/σ_cloak)', series: [{ name: 'σ_sca', x, y: res.reduction_dB, color: '#5aa9ff', width: 2.2 }, { name: 'σ_ext', x, y: res.ext_reduction_dB, color: '#b48cff', dash: '4 3' }],
          xlabel: `λ (${un})`, ylabel: 'dB', width: 560, height: 300, hlines: [{ y: 10, color: '#3ecf8e' }, { y: 0 }], vlines: vl.concat(bw) })),
      (res.notes || []).map((n) => h('div', { class: 'note' }, n)));
  }

  function renderOrders(el) {
    if (empty(el)) return;
    const x = lamX(), un = o.unit, O = res.orders;
    const sph = res.spec.geometry === 'sphere';
    const rows = sph ? O.n.map((n, i) => ({ n, be: O.bare_E[i], ce: O.cloak_E[i], bm: O.bare_M[i], cm: O.cloak_M[i] })) :
      O.n.map((n, i) => ({ n: n === 0 ? '0' : '±' + n, b: O.bare[i], c: O.cloak[i], r: O.bare[i] > 0 && O.cloak[i] > 0 ? 10 * Math.log10(O.bare[i] / O.cloak[i]) : null }));
    const cols = sph ? [{ k: 'n', t: 'n' }, { k: 'be', t: 'electric (a_n) bare', num: true }, { k: 'ce', t: 'a_n cloaked', num: true }, { k: 'bm', t: 'magnetic (b_n) bare', num: true }, { k: 'cm', t: 'b_n cloaked', num: true }] :
      [{ k: 'n', t: 'order n' }, { k: 'b', t: 'σ_n bare', num: true }, { k: 'c', t: 'σ_n cloaked', num: true }, { k: 'r', t: 'reduction (dB)', num: true }];
    const OV = res.orders_vs_lambda;
    el.append(header(), h('div', { class: 'ml-grid' },
      h('div', null, h('h3', null, `Contributions at λ0 (${res.units})`), table(cols, rows.filter((r, i) => i < 8))),
      lineplot({ title: 'cloaked: per-order σ vs λ', series: Object.keys(OV).sort().map((k) => ({ name: sph ? k.replace('E', 'a').replace('M', 'b') : 'n = ' + k.slice(1), x, y: OV[k].map((v) => (v > 0 ? v : null)) })).concat([{ name: 'total', x, y: res.cloak.sca, color: '#ffffff', dash: '3 3' }]),
        xlabel: `λ (${un})`, ylabel: 'σ_n', logy: true, width: 560, height: 300, legend: true, vlines: [{ x: res.spec.lambda_um / L() }] })),
      h('div', { class: 'note' }, sph ? 'Sphere: σ = 2π/k² Σ (2n+1)(|a_n|²+|b_n|²); a_1 is the electric dipole the shell is designed to cancel.' :
        res.spec.pol === 'TM' ? 'Cylinder, E ∥ axis: σ_n = (4/k)|c_n|² (×2 for ±n). n = 0 is the axial electric line dipole the shell cancels.' :
          'Cylinder, H ∥ axis: n = ±1 is the in-plane electric dipole; n = 0 is the axial magnetic dipole (not touched by an ε-shell).'));
  }

  function renderFields(el) {
    if (empty(el)) return;
    const M = res.maps;
    if (!M) { el.append(h('div', { class: 'note' }, res.spec.geometry === 'sphere' ? 'Near-field maps are drawn for the cylinder only.' : 'maps disabled')); return; }
    const n = M.n, X = M.x_um[1] / L();
    const W = 300;
    const one = (data, title, hi, cmap) => {
      const cv = h('canvas', { class: 'ml-map', width: W, height: W, style: { maxWidth: W + 'px' } });
      setTimeout(() => {
        heatmap(cv, { nx: n, ny: n, data: data.map((v) => (v === null ? NaN : v)), cmap, lo: 0, hi });
        const c = cv.getContext('2d'); c.strokeStyle = 'rgba(255,255,255,0.7)'; c.setLineDash([3, 3]);
        M.radii_um.forEach((r) => { c.beginPath(); c.arc(W / 2, W / 2, r / L() / X * W / 2, 0, 2 * Math.PI); c.stroke(); });
      }, 0);
      return h('div', { class: 'col' }, h('div', { class: 'k' }, title), cv);
    };
    const tmax = Math.max(...M.bare_total.filter((v) => v !== null), ...M.cloak_total.filter((v) => v !== null));
    const smax = M.scat_max_bare;
    el.append(h('div', { class: 'note' }, `${M.quantity} at λ0, plane wave from the left, unit amplitude; x, y ∈ ±${fmt.num(X, 4)} ${o.unit}. Same colour scale within each row. Dashed: core and cloak radii.`),
      h('div', { class: 'cloak-maps' }, one(M.bare_total, 'total field, bare', tmax, 'inferno'), one(M.cloak_total, 'total field, cloaked', tmax, 'inferno')),
      colorbar('inferno', 0, tmax, { width: 220, label: M.quantity + ' (total)' }),
      h('div', { class: 'cloak-maps' }, one(M.bare_scat, 'scattered field, bare', smax, 'viridis'), one(M.cloak_scat, 'scattered field, cloaked', smax, 'viridis')),
      colorbar('viridis', 0, smax, { width: 220, label: `${M.quantity} (scattered, outside); max cloaked / bare = ${fmt.num(M.scat_max_cloak / M.scat_max_bare, 3)}` }));
  }

  function renderFar(el) {
    if (empty(el)) return;
    const F = res.farfield;
    if (!F) { el.append(h('div', { class: 'note' }, 'Far-field pattern: cylinder only.')); return; }
    el.append(header(), lineplot({ title: 'bistatic scattering width σ(φ) = (4/k)|Σ c_n e^{inφ}|²  (φ = 0: forward)', series: [
      { name: 'bare', x: F.phi_deg, y: F.bare, color: '#8b95a5' }, { name: 'cloaked', x: F.phi_deg, y: F.cloak, color: '#5aa9ff', width: 2.2 }],
    xlabel: 'φ (deg)', ylabel: 'σ(φ) (µm)', logy: true, width: 760, height: 320 }), polar(F));
  }
  function polar(F) {
    // dB polar plot relative to the bare maximum, 40 dB dynamic range
    const S = 320, c = S / 2, Rr = S / 2 - 20, mx = Math.max(...F.bare);
    const rad = (v) => Math.max(0, 1 + 10 * Math.log10(Math.max(v, 1e-30) / mx) / 40) * Rr;
    const path = (y) => F.phi_deg.map((p, i) => { const r = rad(y[i]), a = p * Math.PI / 180; return (i ? 'L' : 'M') + (c + r * Math.cos(a)).toFixed(1) + ' ' + (c - r * Math.sin(a)).toFixed(1); }).join('');
    return h('svg', { class: 'plot', width: S, height: S, viewBox: `0 0 ${S} ${S}` },
      [0, 10, 20, 30].map((d) => h('circle', { cx: c, cy: c, r: (1 - d / 40) * Rr, fill: 'none', stroke: '#46505f', 'stroke-dasharray': '2 3' })),
      h('text', { x: c + 4, y: c - Rr + 12 }, '0 dB'), h('text', { x: c + 4, y: c - 0.5 * Rr + 12 }, '−20'),
      h('path', { d: path(F.bare), fill: 'none', stroke: '#8b95a5', 'stroke-width': 1.5 }),
      h('path', { d: path(F.cloak), fill: 'none', stroke: '#5aa9ff', 'stroke-width': 2 }),
      h('text', { x: S - 70, y: c - 4 }, 'forward →'));
  }

  function renderChecks(el) {
    if (empty(el)) return;
    const q = res.quasi_static || {};
    el.append(h('h3', null, 'Numerical checks at λ0'),
      table([{ k: 'check', t: 'check' }, { k: 'v', t: 'value', num: true }, { k: 't', t: 'tolerance', num: true }, { k: 'ok', t: '' }],
        res.checks.map((c) => ({ check: c.check, v: c.value, t: c.tol, ok: badge(c.ok) }))),
      h('h3', null, 'Quasi-static cancellation'),
      q.formula ? h('div', { class: 'note' }, q.formula) : h('div', { class: 'note' }, 'no closed form for this cloak type'),
      q.gamma !== undefined ? h('div', { class: 'note' }, `ε_shell(λ0) = ${fmt.num(q.eps_shell[0], 4)} + ${fmt.num(q.eps_shell[1], 3)}i → γ = ${fmt.num(q.gamma, 5)}, b = ${q.radius_um ? fmt.num(q.radius_um / L(), 5) + ' ' + o.unit : '—'}`) : null,
      q.X_ohm !== undefined ? h('div', { class: 'note' }, `X_s = ${fmt.num(q.X_ohm, 5)} Ω`) : null,
      q.note ? h('div', { class: 'wv-warn' }, q.note) : null,
      res.tolerance ? [h('h3', null, 'Fabrication tolerance at λ0'),
        table([{ k: 'case', t: 'perturbation' }, { k: 'reduction_dB', t: 'reduction (dB)', num: true }], [{ case: 'nominal', reduction_dB: res.metrics.reduction_dB }, ...res.tolerance])] : null);
  }

  return {
    context() {
      const s = spec();
      return h('span', null, 'cloak ', h('b', null, `${s.geometry} ${s.geometry === 'cylinder' ? s.pol : ''} ${s.kind}`),
        h('span', { class: 'dim' }, ` · λ0 = ${fmt.num(o.lam, 5)} ${o.unit} · a = ${fmt.num(o.a, 4)} ${o.unit}` + (res && res.metrics ? ` · ${fmt.num(res.metrics.reduction_dB, 3)} dB` : '')));
    },
    // #/cloak?preset=<id>[&design=point|band][&tab=spec|orders|fields|far|checks]  (links from the user guide)
    async show(params = {}) {
      if (!presets.length) { try { presets = (await api('/api/cloak/presets')).presets; } catch (e) { toast(e.message); } }
      const p = params.preset && presets.find((x) => x.id === params.preset);
      if (p) {
        o.preset = p.id; loadSpec(p.spec); renderLeft();
        if (params.design === 'point' || params.design === 'band') { o.goal = params.design; renderLeft(); await design(); } else await solve();
      } else {
        renderLeft();
        if (!res && presets.length) { loadSpec(presets[0].spec); renderLeft(); await solve(); }
      }
      if (params.tab) T.show(params.tab);
    },
  };
}
