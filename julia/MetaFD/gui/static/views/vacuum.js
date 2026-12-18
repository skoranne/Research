// Vacuum QED (Hadamard / Lifshitz): planar point-split Green function engine (src/vacuumqed.jl) on canonical cases or on the
// current structure (patterned layers volume-averaged).  ρ(z), P_zz, P_xx, tangential and normal T(k,k), Casimir pressure,
// pull-in, torque between twisted X-cut LiNbO3 plates, Matsubara temperature.
import { api, post, h, clear, toast, tabs, numField, selField, store, fmt } from '../app.js';
import { lineplot, table } from '../plot.js';

const badge = (ok, t) => h('span', { class: 'badge ' + (ok ? 'ok' : 'bad') }, t || (ok ? 'pass' : 'FAIL'));
const info = (t) => h('span', { class: 'badge info' }, t);
const e3 = (v) => fmt.num(v, 4);

export function create(root) {
  const st = { src: 'case', case: 'pec_pec', upper: 'Au', a: 0.1, nz: 15, T_K: 0, quad: 'fast', zmin: 0.02, zmax: 0.5,
    amin: 0.02, amax: 2, n: 16, k_N_m: 1, area_um2: 1e4, g0_um: 0.2, ta: 0.1, phonons: 'barker', nang: 7 };
  let cases = [];
  const res = { profile: null, pressure: null, torque: null };
  const left = h('div', { class: 'left vac-left', style: { width: '320px' } });
  const T = tabs([
    { id: 'profile', label: 'ρ, P, T(k,k) across the gap', render: renderProfile },
    { id: 'pressure', label: 'Casimir pressure & pull-in', render: renderPressure },
    { id: 'torque', label: 'Torque (X-cut LN)', render: renderTorque },
    { id: 'about', label: 'What is computed', render: renderAbout },
  ]);
  root.append(h('div', { class: 'split' }, left, h('div', { class: 'right' }, T.bar, T.body)));

  function body() {
    const b = { nz: st.nz, T_K: st.T_K, quad: st.quad, zmin: st.zmin, zmax: st.zmax };
    if (st.src === 'case') b.case = st.case;
    else { b.structure = store.structure; b.upper = st.upper; }
    b.a = st.a;
    return b;
  }
  function renderLeft() {
    clear(left).append(
      h('h2', null, 'Geometry'),
      selField('source', st, 'src', [['case', 'canonical case'], ['structure', 'current structure (Ω above it)']], { onchange: renderLeft }),
      st.src === 'case'
        ? selField('case', st, 'case', cases.map((c) => [c.id, c.label]))
        : h('div', { class: 'col' },
          selField('upper body across the gap', st, 'upper', [['none', 'none: vacuum half-space Ω'], ['Au', 'Au mirror (Drude)'], ['PEC', 'PEC mirror'], ['Si', 'Si'], ['SiO2', 'SiO2'], ['mirror', 'same structure, mirrored']]),
          h('div', { class: 'note' }, `structure: ${store.structure ? store.structure.name : '–'}; patterned layer → volume-average film (the Invariants page uses the true unit cell).`)),
      h('div', { class: 'form' },
        numField('gap a', st, 'a', { unit: 'µm', step: 0.01 }), numField('z points', st, 'nz', { step: 1 }),
        numField('T (Matsubara)', st, 'T_K', { unit: 'K', step: 10 }),
        numField('half-space z min', st, 'zmin', { unit: 'µm' }), numField('z max', st, 'zmax', { unit: 'µm' })),
      selField('quadrature (anisotropic)', st, 'quad', [['fast', 'fast (h 0.1, nθ 24, nφ 8)'], ['accurate', 'accurate (h 0.05, nθ 48, nφ 24)']]),
      h('div', { class: 'row' }, h('button', { class: 'primary', onclick: runProfile }, 'Compute profile')),
      h('h2', null, 'Pressure / pull-in'),
      h('div', { class: 'form' }, numField('a min', st, 'amin', { unit: 'µm' }), numField('a max', st, 'amax', { unit: 'µm' }), numField('points', st, 'n', { step: 1 }),
        numField('spring k', st, 'k_N_m', { unit: 'N/m', title: 'effective spring constant of the suspended plate / membrane' }),
        numField('plate area', st, 'area_um2', { unit: 'µm²' }), numField('rest gap g0', st, 'g0_um', { unit: 'µm' })),
      h('button', { onclick: runPressure }, 'Compute P(a)'),
      h('h2', null, 'Torque'),
      h('div', { class: 'form' }, numField('gap', st, 'ta', { unit: 'µm' }), numField('angles', st, 'nang', { step: 1 }),
        selField('LN IR model', st, 'phonons', [['barker', 'UV + Barker–Loudon (passive)'], ['uv', 'UV only'], ['legacy', 'legacy TO/LO (non-passive)']])),
      h('button', { onclick: runTorque }, 'Compute torque'),
      h('div', { class: 'note' }, 'Units: J/m³ = Pa. Natural-unit engine (ħ = c = 1, µm); × ħc/µm⁴ = 0.0316 J/m³.'));
  }
  async function run(key, path, b, tab) {
    const busy = h('div', { class: 'note' }, 'computing… (first call compiles; anisotropic stacks take seconds per point)');
    T.show(tab); T.body.prepend(busy);
    try { res[key] = await post(path, b); } catch (e) { toast(e.message); }
    T.show(tab);
  }
  const runProfile = () => run('profile', '/api/vacuum/profile', body(), 'profile');
  const runPressure = () => run('pressure', '/api/vacuum/pressure', { ...body(), amin: st.amin, amax: st.amax, n: st.n, k_N_m: st.k_N_m, area_um2: st.area_um2, g0_um: st.g0_um }, 'pressure');
  const runTorque = () => run('torque', '/api/vacuum/torque', { a: st.ta, phonons: st.phonons, n_angles: st.nang }, 'torque');

  function renderProfile(el) {
    const r = res.profile;
    if (!r) { el.append(h('div', { class: 'empty' }, 'Choose a geometry and press “Compute profile”. Start with PEC | PEC: the Brown–Maclay check is printed.')); return; }
    const z = r.z, half = r.half_space;
    const xl = half ? 'z above the surface (µm)' : 'z in the gap (µm)';
    if (r.check) {
      const c = r.check;
      el.append(h('div', { class: 'card vac-check' }, c.kind === 'Brown–Maclay'
        ? [h('b', null, 'Brown–Maclay check '), badge(c.rho_relerr < 1e-6 && c.P_relerr < 1e-6),
          h('div', null, `ρ = ${e3(r.rho[0])} J/m³ (analytic −π²ħc/720a⁴ = ${e3(r.brown_maclay.rho)}), rel. error ${fmt.num(c.rho_relerr, 2)}`),
          h('div', null, `P = ${e3(r.P[0])} Pa (analytic −π²ħc/240a⁴ = ${e3(r.brown_maclay.P)}), rel. error ${fmt.num(c.P_relerr, 2)}`),
          h('div', null, `normal-direction T(k,k) = ρ + P = ${e3(c.normal_Tkk)} J/m³ = 4ρ to ${fmt.num(c.normal_Tkk_over_4rho, 2)} `, info('information, not a test'))]
        : [h('b', null, 'Boyer check (PEC | PMC) '), badge(c.relerr < 1e-6), h('div', null, `ρ/ρ_PEC = ${fmt.num(c.rho_ratio, 8)}, P/P_PEC = ${fmt.num(c.P_ratio, 8)} (target −7/8 = −0.875), rel. error ${fmt.num(c.relerr, 2)}`)]));
    }
    const allTan = r.flags.every((f) => f.nec_tangential), all3 = r.flags.every((f) => f.three_rho_P);
    el.append(h('div', { class: 'row', style: { margin: '8px 0' } }, 'tangential NEC ', badge(allTan), ' 3ρ ≥ P ', badge(all3),
      ' dP/dz = 0 ', badge(r.flags.every((f) => f.dPdz)), ' T0i = 0 ', badge(r.flags.every((f) => f.T0i)),
      half ? [' ρ ≥ 0 (isolated half-space) ', badge(r.flags.every((f) => f.rho_nonneg))] : [' ρ ≥ 0 ', info('not required in a gap')],
      h('span', { class: 'dim' }, `  ${fmt.secs(r.seconds)}${r.T_um ? ' · Matsubara T' : ''}`)));
    const opts = { logx: half, width: 560, height: 260, xlabel: xl };
    el.append(h('div', { class: 'row', style: { alignItems: 'flex-start' } },
      lineplot({ ...opts, title: 'energy density and stresses (J/m³ = Pa)', series: [{ name: 'ρ', x: z, y: r.rho }, { name: 'P = T^zz', x: z, y: r.P }, { name: 'P_xx', x: z, y: r.P1, dash: '4 3' }, { name: 'P_yy', x: z, y: r.P2, dash: '1 3' }] }),
      lineplot({ ...opts, title: 'null contractions T(k,k) (J/m³)', series: [{ name: 'tangential min (test ≥ 0)', x: z, y: r.Tkk_tan_min, color: '#3ecf8e' }, { name: 'normal k ∥ ẑ (information)', x: z, y: r.Tkk_normal_plus, color: '#ff6b6b', dash: '5 3' }, { name: '3ρ − P (test ≥ 0)', x: z, y: r.three_rho_minus_P, color: '#f0b429' }], hlines: [{ y: 0 }] })));
    el.append(h('div', { class: 'note vac-why' }, 'Why the normal direction is not a test: for null k along the plate normal, T(k,k) = ρ + P_zz. For ideal plates this is 4ρ = −4π²ħc/(720a⁴) < 0 (−17.3 J/m³ at 100 nm). Pointwise negative null energy is allowed in quantum field theory; quantum energy inequalities bound only sampled averages. The tangential NEC and 3ρ ≥ P hold for stationary, tangentially homogeneous, passive reciprocal media, and they are what a solver audit can test.'));
    el.append(h('h3', null, 'Values'), table([{ k: 'z', t: 'z (µm)', num: true }, { k: 'rho', t: 'ρ (J/m³)', num: true }, { k: 'P', t: 'P_zz (Pa)', num: true }, { k: 'P1', t: 'P_xx', num: true },
      { k: 'tan', t: 'T(k,k) tang. min', num: true }, { k: 'nor', t: 'T(k,k) normal', num: true }, { k: 'tr', t: '3ρ − P', num: true }, { k: 'dP', t: 'dP/dz', num: true }, { k: 'fl', t: 'flags' }],
      z.map((x, i) => ({ z: x, rho: r.rho[i], P: r.P[i], P1: r.P1[i], tan: r.Tkk_tan_min[i], nor: r.Tkk_normal_plus[i], tr: r.three_rho_minus_P[i], dP: r.dPdz[i],
        fl: h('span', null, Object.entries(r.flags[i]).map(([k, v]) => h('span', { class: 'badge ' + (v ? 'ok' : (k === 'rho_nonneg' && !half ? 'info' : 'bad')), style: { marginRight: '3px' } }, k))) }))));
    (r.notes || []).forEach((n) => el.append(h('div', { class: 'note' }, n)));
    el.append(h('details', null, h('summary', null, 'geometry sent to the engine'), h('pre', { class: 'code' }, JSON.stringify(r.geometry, null, 1))));
  }

  function renderPressure(el) {
    const r = res.pressure;
    if (!r) { el.append(h('div', { class: 'empty' }, 'Lifshitz pressure P(a) for the chosen geometry (needs an upper body), with the ideal-conductor reference and a spring pull-in model.')); return; }
    const neg = r.P.map((v) => -v);
    el.append(h('div', { class: 'row', style: { alignItems: 'flex-start' } },
      lineplot({ logx: true, logy: true, width: 560, height: 280, title: '|P| (Pa), attractive', xlabel: 'gap a (µm)', series: [{ name: '|P| this stack', x: r.gap, y: neg }, { name: 'ideal PEC π²ħc/240a⁴', x: r.gap, y: r.P_PEC.map((v) => -v), dash: '4 3' }] }),
      lineplot({ logx: true, width: 520, height: 280, title: 'η = P / P_PEC', xlabel: 'gap a (µm)', series: [{ name: 'η', x: r.gap, y: r.eta }] })));
    const p = r.pullin;
    if (p) {
      el.append(h('div', { class: 'card' }, h('b', null, 'Pull-in (plate on a spring) '), p.collapses ? h('span', { class: 'badge bad' }, 'collapses') : h('span', { class: 'badge ok' }, 'stable'),
        h('div', null, `k = ${p.k_N_m} N/m, area = ${fmt.num(p.area_m2 * 1e12)} µm², rest gap g0 = ${p.g0_um} µm`),
        h('div', null, `pull-in gap g* = ${fmt.num(p.pullin_gap_um)} µm; smallest rest gap that survives g0* = ${fmt.num(p.critical_rest_gap_um)} µm; equilibrium gap = ${p.equilibrium_gap_um ? fmt.num(p.equilibrium_gap_um) + ' µm' : '–'}`),
        h('div', { class: 'note' }, p.rule)),
        lineplot({ logx: true, width: 560, height: 240, title: 'rest gap g0 needed for equilibrium at g', xlabel: 'g (µm)', ylabel: 'g0 (µm)', series: [{ name: 'g0(g)', x: p.curve_g, y: p.curve_g0 }], hlines: [{ y: p.g0_um, label: 'g0' }] }));
    }
    el.append(table([{ k: 'a', t: 'a (µm)', num: true }, { k: 'P', t: 'P (Pa)', num: true }, { k: 'pid', t: 'P_PEC (Pa)', num: true }, { k: 'eta', t: 'η', num: true }],
      r.gap.map((a, i) => ({ a, P: r.P[i], pid: r.P_PEC[i], eta: r.eta[i] }))));
    el.append(h('div', { class: 'note' }, `computed in ${fmt.secs(r.seconds)}. Reference (results/vacuumqed): Au|Au Drude η = 0.437 (100 nm), 0.791 (500 nm), 0.878 (1 µm); LN film over Si −2.67 Pa at 100 nm.`));
  }

  function renderTorque(el) {
    const r = res.torque;
    if (!r) { el.append(h('div', { class: 'empty' }, 'Casimir energy E(θ) between two X-cut LiNbO3 half-spaces whose optic axes are twisted by θ; torque τ = −dE/dθ.')); return; }
    el.append(h('div', { class: 'row', style: { alignItems: 'flex-start' } },
      lineplot({ width: 520, height: 260, title: 'E(θ) − E(0) (J/m²)', xlabel: 'twist θ (deg)', series: [{ name: 'Lifshitz', x: r.theta_deg, y: r.dE, points: true }, { name: 'fit ΔE sin²θ', x: r.theta_deg, y: r.theta_deg.map((t) => r.fit_dE90 * Math.sin(t * Math.PI / 180) ** 2), dash: '4 3' }] }),
      lineplot({ width: 520, height: 260, title: 'torque per area (N·m/m²)', xlabel: 'twist θ (deg)', series: [{ name: 'τ(θ)', x: r.theta_deg, y: r.torque }] })));
    el.append(h('div', { class: 'card' }, `gap ${r.a} µm, model ${r.phonons}: |τ(45°)| = ${fmt.num(Math.abs(r.torque45))} N·m/m² (${fmt.num(Math.abs(r.torque_on_1um2_45))} N·m on a 1 µm² plate); sin²θ fit residual ${fmt.num(r.fit_resid, 2)}; ${fmt.secs(r.seconds)}`));
    r.notes.filter(Boolean).forEach((n) => el.append(h('div', { class: 'note' }, n)));
  }

  function renderAbout(el) {
    el.append(h('div', { class: 'col vac-about' },
      h('p', null, 'Engine: the Lifshitz / macroscopic-QED generalisation of Brown–Maclay. The scattered (vacuum-subtracted) equal-time correlators ⟨E_iE_j⟩, ⟨B_iB_j⟩, ⟨E_iB_j⟩ come from the reflection matrices of the two sides on the imaginary-frequency axis (fluctuation–dissipation theorem + Wick rotation). The stress tensor is T00 = (E² + B²)/2, T0i = (E×B)_i, Tij = δij T00 − EiEj − BiBj. Finite temperature replaces ∫dξ/2π by the Matsubara sum.'),
      h('p', null, 'Hadamard point of view: in the vacuum region Ω the boundary-modified state is a Hadamard state. Its Hadamard parametrix equals the Minkowski one, so Hadamard renormalisation is vacuum subtraction there, and the scattered part is smooth at coincidence (results/vacuumqed/hadamard.txt).'),
      h('p', null, 'Invariants checked (flags returned by vacuum_invariants): tangential NEC T(k,k) ≥ 0 for null k ∥ plates; 3ρ ≥ P; dP/dz = 0 (conservation); T0i = 0 (stationarity); ρ ≥ 0 only outside an isolated half-space. Normal-direction T(k,k) is shown for information only (it is 4ρ < 0 for ideal plates).'),
      h('p', { class: 'note' }, 'Attribution note: the source text called this the “Helfer–Lang theorem”. That is a misattribution. Helfer & Lang (1999) computed the stress tensor outside a non-dispersive dielectric; the positivity / QEI statements here rest on Brown–Maclay (1969), Lifshitz theory / macroscopic QED, and the Ford–Roman / Fewster quantum energy inequalities.'),
      h('p', null, 'Reference numbers: ideal plates at a = 100 nm: |ρ| = 4.33 J/m³, P = −13.0 Pa; normal T(k,k) = −17.3 J/m³; PEC|PMC = −7/8 of these.')));
  }

  api('/api/vacuum/cases').then((r) => { cases = r.cases; renderLeft(); }).catch((e) => { toast(e.message); renderLeft(); });
  store.on(() => { if (st.src === 'structure') renderLeft(); });
  renderLeft();
  T.show('profile');
  let auto = false;
  return { show(p = {}) { if (p.case) st.case = p.case; if (p.run && !auto) { auto = true; renderLeft(); ({ profile: runProfile, pressure: runPressure, torque: runTorque })[p.run in { pressure: 1, torque: 1 } ? p.run : 'profile'](); } } };
}
