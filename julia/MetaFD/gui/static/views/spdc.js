// SPDC & squeezed light: pair-rate spectrum and (λ, angle) map of the current structure, JSA / Schmidt number,
// degenerate squeezing from the reciprocal SHG efficiency (r = √(η_I I_p)), its limits, and the Hadamard-state view of the
// emitted squeezed light against the Ford–Roman / Fewster quantum energy inequality.
import { api, post, h, clear, toast, tabs, numField, selField, store, fmt } from '../app.js';
import { lineplot, heatmap, colorbar, table } from '../plot.js';

const stat = (k, v, s) => h('div', { class: 'card stat' }, h('div', { class: 'k' }, k), h('div', { class: 'v' }, v), s ? h('div', { class: 's' }, s) : null);
const badge = (ok, t) => h('span', { class: 'badge ' + (ok ? 'ok' : 'bad') }, t || (ok ? 'pass' : 'FAIL'));

export function create(root) {
  const st = { M: 15, lo: 1.5, hi: 1.6, n: 41, mlo: 1.546, mhi: 1.554, nl: 21, ns: 11, smax: 0.05, axis: 'x', span: 2, nj: 25, pfw: 0.1,
    eta_I: 3.58983e-9, w_um: 30, P_W: 1, eta_det: 0.9, Q: 5650, damage: 1, pulse_ps: 0, r: 0.5, lam: 1.55, V: 3.724, two: 'no', ls: 1.5, li: 1.6 };
  const res = { spec: null, map: null, jsa: null, sq: null, qei: null, ref: null };
  const left = h('div', { class: 'left', style: { width: '320px' } });
  const T = tabs([
    { id: 'rate', label: 'Pair rate', render: renderRate },
    { id: 'jsa', label: 'JSA / Schmidt', render: renderJSA },
    { id: 'sq', label: 'Squeezing', render: renderSq },
    { id: 'qei', label: 'Hadamard state / QEI', render: renderQEI },
  ]);
  root.append(h('div', { class: 'split' }, left, h('div', { class: 'right' }, T.bar, T.body)));
  const sb = () => ({ structure: store.structure, M: st.M });

  function renderLeft() {
    clear(left).append(
      h('h2', null, 'SPDC source'),
      h('div', { class: 'note' }, `structure: ${store.structure ? store.structure.name : 'default'} · pump λF/2 normal from air, both photons into air`),
      h('div', { class: 'form' }, numField('Fourier orders M', st, 'M', { step: 1 }), numField('λs from', st, 'lo', { unit: 'µm' }), numField('λs to', st, 'hi', { unit: 'µm' }), numField('points', st, 'n', { step: 1 })),
      h('button', { class: 'primary', onclick: runSpec }, 'Spectrum (normal)'),
      h('div', { class: 'form' }, numField('map λ from', st, 'mlo', { unit: 'µm' }), numField('map λ to', st, 'mhi', { unit: 'µm' }), numField('nλ', st, 'nl', { step: 1 }), numField('n angle', st, 'ns', { step: 1 }), numField('max sinθ', st, 'smax'),
        selField('tilt plane', st, 'axis', [['x', 'x (across the grating)'], ['y', 'y (along the lines)']])),
      h('button', { onclick: runMap }, 'λ × angle map'),
      h('div', { class: 'form' }, numField('JSA span', st, 'span', { unit: 'nm' }), numField('grid n', st, 'nj', { step: 1 }), numField('pump FWHM (0 = CW)', st, 'pfw', { unit: 'nm' })),
      h('button', { onclick: runJSA }, 'JSA + Schmidt K'),
      h('h2', null, 'Squeezing'),
      res.ref ? selField('η_I preset', st, 'preset', res.ref.eta_presets.map((p, i) => [i, p.label]), { onchange: (i) => { const p = res.ref.eta_presets[i]; st.eta_I = p.eta_I; st.Q = p.Q; renderLeft(); } }) : null,
      h('div', { class: 'form' }, numField('η_I = η_SHG,0/I', st, 'eta_I', { unit: 'cm²/W' }), numField('beam waist w', st, 'w_um', { unit: 'µm' }), numField('pump power', st, 'P_W', { unit: 'W' }),
        numField('detection η', st, 'eta_det'), numField('resonance Q', st, 'Q'), numField('damage', st, 'damage', { unit: 'GW/cm²' }), numField('pulse (0 = 3τ)', st, 'pulse_ps', { unit: 'ps' })),
      h('button', { class: 'primary', onclick: runSq }, 'Squeezing budget'),
      h('h2', null, 'QEI view'),
      h('div', { class: 'form' }, numField('squeezing r', st, 'r'), numField('λ', st, 'lam', { unit: 'µm' }), numField('mode volume V', st, 'V', { unit: 'µm³' }),
        selField('state', st, 'two', [['no', 'single-mode squeezed vacuum'], ['yes', 'two-mode squeezed vacuum']]), numField('λs (2-mode)', st, 'ls', { unit: 'µm' }), numField('λi (2-mode)', st, 'li', { unit: 'µm' })),
      h('button', { onclick: runQEI }, 'Check QEI'));
  }
  async function run(key, path, b, tab) {
    T.show(tab); T.body.prepend(h('div', { class: 'note' }, 'computing… (RCWA pump solve is cached per structure; first call compiles)'));
    try { res[key] = await post(path, b); } catch (e) { toast(e.message); }
    T.show(tab);
  }
  const runSpec = () => run('spec', '/api/spdc/spectrum', { ...sb(), lo: st.lo, hi: st.hi, n: st.n }, 'rate');
  const runMap = () => run('map', '/api/spdc/map', { ...sb(), lo: st.mlo, hi: st.mhi, nl: st.nl, ns: st.ns, smax: st.smax, axis: st.axis }, 'rate');
  const runJSA = () => run('jsa', '/api/spdc/jsa', { ...sb(), span_nm: st.span, n: st.nj, pump_fwhm_nm: st.pfw }, 'jsa');
  const runSq = () => run('sq', '/api/spdc/squeeze', { eta_I: st.eta_I, w_um: st.w_um, P_W: st.P_W, eta_det: st.eta_det, Q: st.Q, damage_GW_cm2: st.damage, pulse_ps: st.pulse_ps }, 'sq');
  const runQEI = () => run('qei', '/api/spdc/qei', { r: st.r, lambda_um: st.lam, V_um3: st.V, two_mode: st.two === 'yes', lambda_s: st.ls, lambda_i: st.li }, 'qei');

  function renderRate(el) {
    const s = res.spec, m = res.map, ref = res.ref && res.ref.best;
    if (ref) el.append(h('div', { class: 'note' }, `Reference (${ref.source}): best SPDC design dimer α = ${ref.alpha}, Λ = ${ref.Lambda.toFixed(5)} µm: peak ${fmt.num(ref.peak_density)} pairs/s/sr/nm/mW, ∫dλ ${fmt.num(ref.int_dl_normal)} pairs/s/sr/mW, collected into NA 0.3 ≈ ${fmt.num(ref.pairs_NA03)} pairs/s/mW, Q ≈ ${ref.Q}.`));
    if (!s && !m) { el.append(h('div', { class: 'empty' }, 'Press “Spectrum (normal)” for the pair-rate line of the current structure, or “λ × angle map”.')); return; }
    if (s) {
      el.append(h('div', { class: 'cards' },
        stat('peak density', fmt.num(s.peak), `pairs/s/sr/nm/mW at ${s.peak_lambda.toFixed(5)} µm`),
        stat('FWHM / Q', `${fmt.num(s.fwhm_nm)} nm (pair-rate line)`, s.Q ? `mode Q ≈ ${fmt.num(s.Q)} (line ${fmt.num(s.Q_line)}; Lorentzian² line)` : 'unresolved'),
        stat('∫ dλ (normal)', fmt.num(s.int_dl), 'pairs/s/sr/mW'),
        stat('degenerate rate', fmt.num(s.degenerate.rate), `λs = λi = ${s.degenerate.lambda_s.toFixed(4)} µm`),
        stat('η_SHG,0 / I', fmt.num(s.degenerate.eta0_I_cm2_W), 'cm²/W (yy, by reciprocity)'),
        s.enhancement ? stat('vs unpatterned film', fmt.num(s.enhancement) + '×', `film ${fmt.num(s.film_degenerate)}`) : null,
        s.reference ? stat('ratio to reference', fmt.num(s.reference.ratio, 6), h('span', null, badge(Math.abs(s.reference.ratio - 1) < 1e-3, 'results/ln_design'))) : null));
      el.append(lineplot({ width: 760, height: 280, title: 'pair-rate density vs signal wavelength (normal direction)', xlabel: 'λs (µm)', ylabel: 'pairs/s/sr/nm/mW', logy: true,
        series: [{ name: 'all polarisations', x: s.lambda, y: s.rate }, { name: 'yy', x: s.lambda, y: s.rate_yy, dash: '4 3' }] }));
      el.append(h('div', { class: 'note' }, `${s.units}. M = ${s.M}, λp = ${s.lambda_p} µm. ${(s.notes || []).join(' · ')}`));
    }
    if (m) {
      const cv = h('canvas', { width: 520, height: 260, class: 'spdc-map' });
      const mm = heatmap(cv, { nx: m.nx, ny: m.ny, data: m.data, cmap: 'inferno' });
      el.append(h('h3', null, `rate density map: λs (horizontal ${m.lambda[0].toFixed(4)}–${m.lambda[m.nx - 1].toFixed(4)} µm) × sinθ in ${m.axis} (vertical 0–${m.sin[m.ny - 1]})`),
        h('div', { class: 'row', style: { alignItems: 'flex-start' } }, h('div', null, cv, colorbar('inferno', mm.lo, mm.hi, { label: 'pairs/s/sr/nm/mW' })),
          lineplot({ width: 420, height: 260, title: 'λ-integrated angular profile', xlabel: 'sin θ', ylabel: 'pairs/s/sr/mW', series: [{ name: '∫dλ', x: m.sin, y: m.profile_int_dl, points: true }] })),
        h('div', { class: 'note' }, `angular HWHM sinθ ≈ ${fmt.num(m.hwhm_sin)}. ${m.note}. Reference full (λ, kx, ky) integration for the best design: 3.6e3 pairs/s/mW (results/ln_design/spdc_map.txt).`));
    }
  }
  function renderJSA(el) {
    const j = res.jsa;
    if (!j) { el.append(h('div', { class: 'empty' }, 'Joint spectral amplitude |F(λs, λi)| around degeneracy for a CW or Gaussian-pulsed pump, with the Schmidt number K = 1/Σλk².')); return; }
    const cv = h('canvas', { width: 360, height: 360 });
    heatmap(cv, { nx: j.n, ny: j.n, data: j.jsa, cmap: 'viridis' });
    el.append(h('div', { class: 'cards' }, stat('Schmidt number K', fmt.num(j.K), j.cw ? 'CW: grid-limited' : `pump FWHM ${j.pump_fwhm_nm} nm`), stat('heralded purity 1/K', fmt.num(j.purity)),
      stat('largest Schmidt weight', fmt.num(j.schmidt[0]))));
    el.append(h('div', { class: 'row', style: { alignItems: 'flex-start' } }, h('div', null, h('h3', null, '|JSA| (λs → right, λi → up)'), cv),
      lineplot({ width: 400, height: 260, title: 'Schmidt weights λk', xlabel: 'k', logy: true, series: [{ name: 'λk', x: j.schmidt.map((_, i) => i + 1), y: j.schmidt, points: true }] })));
    el.append(h('div', { class: 'note' }, `λ grid ${j.lambda[0].toFixed(5)}–${j.lambda[j.n - 1].toFixed(5)} µm. ` + j.notes.join(' · ')));
    el.append(h('div', { class: 'note' }, 'Heralding: heralded single-photon purity = 1/K; the heralding efficiency is set by collection (NA) and filter transmission. The Q ≈ 5650 resonance (≈ 0.27 nm) dominates the JSA width, so a pulse longer than the photon lifetime approaches K → 1 only with filtering.'));
  }
  function renderSq(el) {
    const s = res.sq;
    el.append(h('div', { class: 'card spdc-conv' }, h('b', null, 'Convention. '),
      'r = √(η P_pump) = √(η_I I_pump), where η = P_SH/P_FF² is the SHG efficiency of the same mode pair (W⁻¹) and η_I = η·A (cm²/W) for a plane-wave metasurface. Squeezing dB = 10 log10(e^{2r}) = 20 r / ln 10; observed V∓ = η_det e^{∓2r} + 1 − η_det.'));
    if (!s) { el.append(h('div', { class: 'empty' }, 'Press “Squeezing budget”.')); return; }
    el.append(h('div', { class: 'cards' }, stat('r', fmt.num(s.r), `I = ${fmt.num(s.I_W_cm2)} W/cm², P = ${fmt.num(s.P_W)} W`), stat('ideal squeezing', fmt.num(s.squeezing_ideal_dB) + ' dB', '10 log10 e^{2r}'),
      stat('observed squeezing', fmt.num(s.squeezing_obs_dB) + ' dB', `η_det = ${s.eta_det}, max ${fmt.num(s.max_obs_dB)} dB`), stat('anti-squeezing', fmt.num(s.antisqueezing_obs_dB) + ' dB'),
      stat('photon lifetime Q/ω', fmt.num(s.photon_lifetime_s * 1e12) + ' ps', `bandwidth ${fmt.num(s.bandwidth_nm)} nm`), stat('min pulse ~3τ', fmt.num(s.min_pulse_s * 1e12) + ' ps')));
    el.append(h('h3', null, 'pump needed'), table([{ k: 'dB', t: 'target (dB)', num: true }, { k: 'r_ideal', t: 'r (η=1)', num: true }, { k: 'I_ideal_W_cm2', t: 'I (η=1) W/cm²', num: true }, { k: 'P_ideal_W', t: 'P (η=1) W', num: true },
      { k: 'r_needed', t: 'r (η_det)', num: true }, { k: 'I_needed_W_cm2', t: 'I (η_det) W/cm²', num: true }, { k: 'P_needed_W', t: 'P (η_det) W', num: true }, { k: 'st', t: 'status' }],
      s.targets.map((t) => ({ ...t, st: !t.reachable ? h('span', { class: 'badge bad' }, 'unreachable with η_det') : t.below_damage ? h('span', { class: 'badge ok' }, 'below damage') : h('span', { class: 'badge warn' }, 'above damage') }))));
    el.append(lineplot({ width: 720, height: 260, logx: true, title: 'squeezing vs pump intensity', xlabel: 'I_pump (W/cm²)', ylabel: 'dB', series: [{ name: 'ideal 20r/ln10', x: s.curve.map((c) => c.I), y: s.curve.map((c) => c.ideal_dB), dash: '4 3' },
      { name: 'observed squeezing', x: s.curve.map((c) => c.I), y: s.curve.map((c) => c.sq_dB) }, { name: 'observed anti-squeezing', x: s.curve.map((c) => c.I), y: s.curve.map((c) => c.anti_dB) }],
      vlines: [{ x: s.damage_W_cm2, color: '#ff6b6b' }], yrange: [0, 30] }));
    el.append(h('h3', null, 'thermal limits (results/ln_phonon)'));
    if (s.thermal_cw.length) el.append(table([{ k: 'design', t: 'design' }, { k: 'absorption', t: 'absorption case' }, { k: 'T0', t: 'T0 (K)', num: true }, { k: 'Pmax_W', t: 'P_max CW (W)', num: true }, { k: 'I_W_cm2', t: 'I (W/cm²)', num: true }, { k: 'dB_ideal', t: 'ideal dB', num: true }, { k: 'dB_obs', t: 'observed dB', num: true }], s.thermal_cw));
    else el.append(h('div', { class: 'note' }, `no CW thermal row for w = ${st.w_um} µm (the table has w = 10, 30, 100 µm)`));
    if (s.thermal_pulsed.length) el.append(table([{ k: 'design', t: 'design' }, { k: 'T0', t: 'T0 (K)', num: true }, { k: 'E_max_J', t: 'E_max (J)', num: true }, { k: 'pulse_s', t: 'pulse (s)', num: true }, { k: 'I_peak_W_cm2', t: 'I_peak (W/cm²)', num: true }, { k: 'dB_ideal', t: 'ideal dB', num: true }, { k: 'dB_obs', t: 'observed dB', num: true }], s.thermal_pulsed));
    el.append(h('details', null, h('summary', null, 'derivation (Manley–Rowe factor of 2)'), h('ol', null, s.derivation.map((d) => h('li', null, d)))));
  }
  function renderQEI(el) {
    const q = res.qei;
    el.append(h('div', { class: 'note' }, 'Hadamard-state view: in the vacuum region the Hadamard parametrix is the Minkowski one, so the renormalised ⟨T00⟩ of the emitted light is the normal-ordered ⟨:T00:⟩. Squeezed states have ⟨:T00:⟩ < 0 at some times. A quantum energy inequality bounds only the time-sampled average.'));
    if (!q) { el.append(h('div', { class: 'empty' }, 'Press “Check QEI”.')); return; }
    el.append(h('div', { class: 'cards' }, stat('pointwise min ⟨:T00:⟩', fmt.num(q.rho_min_pointwise) + ' J/m³', 'allowed to be < 0'), stat('mean ⟨:T00:⟩', fmt.num(q.rho_mean) + ' J/m³'),
      stat('worst sampled / |bound|', fmt.num(q.worst_ratio), h('span', null, badge(q.holds, q.holds ? 'QEI holds (≥ −1)' : 'QEI VIOLATED'))), stat('closed form vs quadrature', fmt.num(q.max_closed_numeric_dev, 2), 'max rel. dev.')));
    el.append(h('div', { class: 'row', style: { alignItems: 'flex-start' } },
      lineplot({ width: 460, height: 260, title: '⟨:T00:⟩(t) at the worst phase', xlabel: 't (fs)', ylabel: 'J/m³', series: [{ name: 'ρ(t)', x: q.t.map((t) => t * 1e15), y: q.rho_t }], hlines: [{ y: 0 }] }),
      lineplot({ width: 460, height: 260, logx: true, title: 'Gaussian-sampled ⟨:T00:⟩ / |QEI bound|', xlabel: 'sampling time τ0 (s)', series: [{ name: 'ratio', x: q.rows.map((r) => r.tau0_s), y: q.rows.map((r) => r.ratio) }], hlines: [{ y: -1, color: '#ff6b6b' }, { y: 0 }] })));
    q.notes.forEach((n) => el.append(h('div', { class: 'note' }, n)));
  }

  api('/api/spdc/reference').then((r) => { res.ref = r; renderLeft(); if (T.current() === 'rate') T.show('rate'); }).catch((e) => toast(e.message));
  store.on(() => { res.spec = res.map = res.jsa = null; renderLeft(); T.refresh(); });
  renderLeft();
  T.show('rate');
  let auto = false;
  return { show(p = {}) { if (p.run && !auto) { auto = true; ({ squeeze: runSq, qei: runQEI, spectrum: runSpec, jsa: runJSA, map: runMap })[p.run in { qei: 1, spectrum: 1, jsa: 1, map: 1 } ? p.run : 'squeeze'](); } } };
}
