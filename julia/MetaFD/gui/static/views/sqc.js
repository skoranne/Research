// Superconducting qubits: Josephson junction (Ambegaokar–Baratoff), transmon spectrum in the charge basis with the
// Mathieu and Koch checks, SQUID tuning, λ/4 CPW readout (g, χ, κ, Purcell), pad capacitances (coplanar estimate and
// the Palace electrostatic job `sqc_palace`), two-qubit coupling / ZZ and a transmon-modality estimate of a QASM circuit.
// Server: server/sqc_api.jl (physics in src/sqc.jl).
import { api, post, h, clear, toast, tabs, numField, selField, fmt, go } from '../app.js';
import { lineplot, table } from '../plot.js';

const stat = (k, v, s, cls) => h('div', { class: 'card stat' + (cls ? ' ' + cls : '') }, h('div', { class: 'k' }, k), h('div', { class: 'v' }, v), s ? h('div', { class: 's' }, s) : null);
const warns = (r) => (r.warnings || []).map((w) => h('div', { class: 'wv-warn' }, '⚠ ' + w));
const notes = (r) => (r.notes || []).map((n) => h('div', { class: 'note' }, n));
const f = (v, d = 4) => fmt.num(v, d);
const errBox = (el, e) => { clear(el).append(h('div', { class: 'err' }, e.message || String(e))); toast(e.message || String(e)); };

export function create(root) {
  // shared design state (the left panel), per-tab inputs below
  const sp = { f01_GHz: 5.0, ratio: 52, Jc_uA_um2: 0.2, Tc: 1.2, cs_fF_um2: 50, fr_GHz: 7.0, g_MHz: 60, w_um: 10, s_um: 6, substrate: 'Si', h_um: 0,
    kappa_MHz: 0, T1_us: 100, T2_us: 100, squid_d: 0.2, f_max_GHz: 5.5 };
  const jn = { Tc: 1.2, T_K: 0.02, mode: 'EJ', value: 13.44, Jc_uA_um2: 0.2, cs_fF_um2: 50, d: 0.2 };
  const tr = { EJ_GHz: 13.44, EC_GHz: 0.2585, ng: 0, N: 25 };
  const tu = { EJsum_GHz: 16.1, d: 0.2, EC_GHz: 0.2585, phi_bias: 0.25, A_phi_uPhi0: 2 };
  const ro = { EJ_GHz: 13.44, EC_GHz: 0.2585, fr_GHz: 7.0, g_MHz: 60, w_um: 10, s_um: 6, substrate: 'Si', h_um: 0, kappa_MHz: 0 };
  const pd = { Lp_um: 100, Wp_um: 456, s_um: 30, gp_um: 30, wc_um: 30, lc_um: 87, sc_um: 30, substrate: 'Si', CJ_fF: 6.7, target_CS_fF: 0,
    h_min: 4, order: 2, np: 16, jobid: '' };
  const cp = { mode: 'direct', f1_GHz: 5.0, f2_GHz: 5.2, a1_MHz: -296, a2_MHz: -296, Cc_fF: 0.3, C1_fF: 74.9, C2_fF: 74.9, g1_MHz: 60, g2_MHz: 60, fr_GHz: 7.0, Omega_MHz: 50 };
  const qa = { example: 'ghz3', native: 'cz', J_MHz: 10, T1_us: 100, T2_us: 100, t1q_ns: 25, Omega_MHz: 50, Delta_MHz: 200, alpha_MHz: -296, t_ro_ns: 500, readout_error: 0.01, qasm: '' };
  const res = {};
  let examples = [];

  const left = h('div', { class: 'left', style: { width: '300px' } });
  const T = tabs([
    { id: 'design', label: 'Design', render: renderDesign },
    { id: 'junction', label: 'Junction', render: renderJunction },
    { id: 'transmon', label: 'Transmon', render: renderTransmon },
    { id: 'tunable', label: 'SQUID tuning', render: renderTunable },
    { id: 'readout', label: 'Readout', render: renderReadout },
    { id: 'pads', label: 'Pads & Palace', render: renderPads },
    { id: 'coupling', label: 'Two qubits', render: renderCoupling },
    { id: 'qasm', label: 'QASM → transmon', render: renderQasm },
  ]);
  root.append(h('div', { class: 'split sqc' }, left, h('div', { class: 'right' }, T.bar, T.body)));

  function renderLeft() {
    clear(left).append(
      h('h2', null, 'Transmon designer'),
      h('div', { class: 'note' }, 'Spec of a fixed-frequency transmon with a λ/4 readout resonator, plus a SQUID (tunable) variant. "Design" solves the chain; the tabs show each step and accept their own inputs.'),
      h('h3', null, 'Qubit'),
      h('div', { class: 'form' }, numField('f01', sp, 'f01_GHz', { unit: 'GHz' }), numField('EJ/EC', sp, 'ratio'),
        numField('Jc', sp, 'Jc_uA_um2', { unit: 'µA/µm²', title: '0.2 µA/µm² = 20 A/cm²' }), numField('Al Tc', sp, 'Tc', { unit: 'K' }),
        numField('C_J / area', sp, 'cs_fF_um2', { unit: 'fF/µm²' })),
      h('h3', null, 'Readout'),
      h('div', { class: 'form' }, numField('f_r', sp, 'fr_GHz', { unit: 'GHz' }), numField('g/2π', sp, 'g_MHz', { unit: 'MHz' }),
        numField('CPW w', sp, 'w_um', { unit: 'µm' }), numField('CPW s', sp, 's_um', { unit: 'µm' }),
        selField('substrate', sp, 'substrate', [['Si', 'Si (11.45)'], ['sapphire', 'sapphire (10.34)']]),
        numField('substrate h (0 = ∞)', sp, 'h_um', { unit: 'µm' }), numField('κ/2π (0 = 2|χ|)', sp, 'kappa_MHz', { unit: 'MHz' })),
      h('h3', null, 'Coherence and tunable variant'),
      h('div', { class: 'form' }, numField('T1', sp, 'T1_us', { unit: 'µs' }), numField('T2', sp, 'T2_us', { unit: 'µs' }),
        numField('SQUID asym. d', sp, 'squid_d'), numField('f_max (SQUID)', sp, 'f_max_GHz', { unit: 'GHz' })),
      h('button', { class: 'primary', onclick: () => { T.show('design'); runDesign(); } }, 'Design'),
      h('button', { onclick: () => pushToTabs(), title: 'copy EJ, EC, f_r, g … of the design into every tab' }, 'Send design to the tabs'),
      h('div', { class: 'wv-warn' }, 'Lumped-element / conformal-mapping models. Not modelled: TLS and dielectric loss, quasiparticles, kinetic inductance, packaging modes. The pad capacitance needs the Palace job (Pads & Palace).'));
  }

  // ---------------------------------------------------------------- Design
  async function runDesign() {
    const el = T.body;
    clear(el).append(h('div', { class: 'note' }, h('span', { class: 'badge info' }, 'computing'), ' design chain…'));
    try { res.design = await post('/api/sqc/design', sp); renderDesign(el); } catch (e) { errBox(el, e); }
  }
  function pushToTabs(quiet = false) {
    const d = res.design; if (!d) { toast('run Design first', 'warning'); return; }
    const q = d.qubit;
    Object.assign(tr, { EJ_GHz: q.EJ_GHz, EC_GHz: q.EC_GHz });
    Object.assign(jn, { mode: 'EJ', value: q.EJ_GHz, Jc_uA_um2: sp.Jc_uA_um2, Tc: sp.Tc, cs_fF_um2: sp.cs_fF_um2, d: sp.squid_d });
    Object.assign(ro, { EJ_GHz: q.EJ_GHz, EC_GHz: q.EC_GHz, fr_GHz: sp.fr_GHz, g_MHz: sp.g_MHz, w_um: sp.w_um, s_um: sp.s_um, substrate: sp.substrate, h_um: sp.h_um, kappa_MHz: sp.kappa_MHz });
    Object.assign(tu, { EJsum_GHz: d.tunable.EJsum_GHz, d: sp.squid_d, EC_GHz: q.EC_GHz });
    Object.assign(pd, { CJ_fF: Math.round(d.junction.CJ_fF * 100) / 100, target_CS_fF: Math.round(q.C_sigma_fF * 100) / 100, substrate: sp.substrate });
    Object.assign(cp, { f1_GHz: q.f01_GHz, a1_MHz: q.alpha_MHz, a2_MHz: q.alpha_MHz, C1_fF: q.C_sigma_fF, C2_fF: q.C_sigma_fF, g1_MHz: sp.g_MHz, g2_MHz: sp.g_MHz, fr_GHz: sp.fr_GHz });
    Object.assign(qa, { T1_us: sp.T1_us, T2_us: sp.T2_us, alpha_MHz: q.alpha_MHz });
    for (const k of ['transmon', 'junction', 'readout', 'tunable', 'pads', 'coupling', 'qasm']) delete res[k];
    if (!quiet) toast('design copied into the tabs', 'success');
  }
  function renderDesign(el) {
    const d = res.design;
    if (!d) { clear(el).append(h('div', { class: 'note' }, 'Press Design.')); return; }
    const q = d.qubit, j = d.junction, r = d.readout, t = d.tunable, c = d.coherence;
    const row = (k, v, u, src) => ({ k, v, u, src });
    clear(el).append(
      h('div', { class: 'cards' },
        stat('f01', f(q.f01_GHz, 5) + ' GHz', `EJ/EC = ${f(q.ratio, 4)}`),
        stat('anharmonicity α/2π', f(q.alpha_MHz, 4) + ' MHz', `−EC = ${f(-1e3 * q.EC_GHz, 4)} MHz`),
        stat('f01 charge dispersion', f(Math.abs(q.f01_dispersion_kHz), 3) + ' kHz', 'peak-to-peak in ng', Math.abs(q.f01_dispersion_kHz) < 10 ? 'sqc-ok' : 'sqc-bad'),
        stat('CΣ', f(q.C_sigma_fF, 4) + ' fF', `EC/h = ${f(1e3 * q.EC_GHz, 4)} MHz`),
        stat('junction', f(j.area_um2, 3) + ' µm²', `Ic = ${f(j.Ic_nA, 4)} nA, Rn = ${f(j.Rn_kOhm, 4)} kΩ`),
        stat('χ/2π', f(r.chi_MHz, 4) + ' MHz', `exact ${f(r.chi_exact_MHz, 4)} MHz`),
        stat('Purcell T1', f(r.T1_purcell_us, 4) + ' µs', `κ/2π = ${f(r.kappa_MHz, 3)} MHz`),
        stat('λ/4 length', f(r.length_mm, 4) + ' mm', `Z0 = ${f(r.Z0_Ohm, 4)} Ω`)),
      h('h3', null, 'Design table'),
      table([{ k: 'k', t: 'quantity' }, { k: 'v', t: 'value', num: true, d: 5 }, { k: 'u', t: 'unit' }, { k: 'src', t: 'from' }], [
        row('EJ/h', q.EJ_GHz, 'GHz', 'exact charge-basis solve for f01 at EJ/EC'), row('EC/h', q.EC_GHz, 'GHz', ''),
        row('CΣ (total)', q.C_sigma_fF, 'fF', 'e²/2EC'), row('pads (CΣ − C_J)', d.pads_target.C_geom_fF, 'fF', 'target for the Palace geometry'),
        row('Ic', j.Ic_nA, 'nA', 'EJ = ħIc/2e'), row('Rn', j.Rn_kOhm, 'kΩ', 'Ambegaokar–Baratoff, Δ0 = 1.764 kTc'),
        row('LJ', j.LJ_nH, 'nH', ''), row('junction area', j.area_um2, 'µm²', `Jc = ${j.Jc_uA_um2} µA/µm² (${f(j.Jc_A_cm2, 3)} A/cm²)`),
        row('C_J', j.CJ_fF, 'fF', `${sp.cs_fF_um2} fF/µm² assumed`),
        row('f01', q.f01_GHz, 'GHz', ''), row('α/2π', q.alpha_MHz, 'MHz', ''), row('|δf01| (charge)', Math.abs(q.f01_dispersion_kHz), 'kHz', 'ng = 0 vs 1/2'),
        row('f_r (λ/4)', r.fr_GHz, 'GHz', ''), row('resonator length', r.length_mm, 'mm', `ε_eff = ${f(r.eeff, 4)}`), row('Z0', r.Z0_Ohm, 'Ω', 'conformal mapping'),
        row('Cr (lumped)', r.Cr_fF, 'fF', 'C′ℓ/2'), row('V⁰rms', r.Vrms0_uV, 'µV', ''),
        row('g/2π', r.g_MHz, 'MHz', ''), row('β = Cg/CΣ', r.beta, '', ''), row('Cg', r.Cg_fF, 'fF', ''),
        row('Δ/2π = f01 − f_r', r.Delta_GHz, 'GHz', ''), row('χ/2π (Koch 3.8)', r.chi_MHz, 'MHz', ''), row('χ/2π (exact, RWA)', r.chi_exact_MHz, 'MHz', ''),
        row('κ/2π', r.kappa_MHz, 'MHz', sp.kappa_MHz > 0 ? 'given' : '= 2|χ|'), row('Q_ext', r.Qext, '', ''),
        row('Purcell T1', r.T1_purcell_us, 'µs', '(Δ/g)²/κ'), row('n_crit', r.n_crit, 'photons', '(Δ/2g)²'),
        row('T1 incl. Purcell', c.T1_total_us, 'µs', `intrinsic T1 = ${c.T1_us} µs`),
        row('SQUID EJΣ', t.EJsum_GHz, 'GHz', `f_max = ${f(t.f_max_GHz, 4)} GHz`), row('SQUID EJ1, EJ2', `${f(t.EJ1_GHz, 4)}, ${f(t.EJ2_GHz, 4)}`, 'GHz', `d = ${t.d}`),
        row('junction areas', `${f(t.area1_um2, 3)}, ${f(t.area2_um2, 3)}`, 'µm²', ''),
        row('f_min (Φ0/2)', t.f_min_GHz, 'GHz', ''), row('|∂f/∂Φ| at Φ0/4', t.dfdphi_quarter_GHz, 'GHz/Φ0', ''), row('Tφ (flux noise) at Φ0/4', t.Tphi_quarter_us, 'µs', 'A_Φ = 2 µΦ0'),
      ]),
      warns(d));
  }

  // ---------------------------------------------------------------- Junction
  async function runJunction(el) { try { res.junction = await post('/api/sqc/junction', jn); renderJunction(el); } catch (e) { errBox(el, e); } }
  function renderJunction(el) {
    const r = res.junction;
    clear(el).append(h('div', { class: 'form sqc-form' },
      numField('Tc', jn, 'Tc', { unit: 'K' }), numField('T', jn, 'T_K', { unit: 'K' }),
      selField('given', jn, 'mode', [['EJ', 'EJ (GHz)'], ['Ic', 'Ic (nA)'], ['Rn', 'Rn (Ω)']]), numField('value', jn, 'value'),
      numField('Jc', jn, 'Jc_uA_um2', { unit: 'µA/µm²' }), numField('C_J / area', jn, 'cs_fF_um2', { unit: 'fF/µm²' }), numField('SQUID asym. d', jn, 'd'),
      h('button', { class: 'primary', onclick: () => runJunction(el) }, 'Compute')));
    if (!r) { runJunction(el); return; }
    el.append(h('div', { class: 'cards' },
      stat('Δ(T)', f(r.Delta_ueV, 4) + ' µeV', `Δ0 = 1.764 kTc = ${f(r.Delta0_ueV, 4)} µeV`), stat('Ic·Rn', f(r.IcRn_uV, 4) + ' µV', 'Ambegaokar–Baratoff'),
      stat('Ic', f(r.Ic_nA, 4) + ' nA'), stat('Rn', f(r.Rn_kOhm, 4) + ' kΩ'), stat('EJ/h', f(r.EJ_GHz, 4) + ' GHz'), stat('LJ', f(r.LJ_nH, 4) + ' nH'),
      stat('area', f(r.area_um2, 3) + ' µm²', `≈ ${f(r.side_nm, 3)} nm square`), stat('C_J', f(r.CJ_fF, 3) + ' fF')),
      h('div', { class: 'sqc-grid' },
        lineplot({ series: [{ name: 'Ic·Rn(T) / Ic·Rn(0)', x: r.ab_curve.T_over_Tc, y: r.ab_curve.IcRn_norm }], xlabel: 'T / Tc', ylabel: 'Ic·Rn (norm.)', width: 480, height: 260, vlines: [{ x: r.T_K / r.Tc }] }),
        lineplot({ series: [{ name: `EJ(Φ)/EJΣ, d = ${r.squid.d}`, x: r.squid.phi, y: r.squid.EJ_norm }], xlabel: 'Φ / Φ0', ylabel: 'EJ / EJΣ', width: 480, height: 260, yrange: [0, 1.05], legend: true })),
      warns(r), notes(r));
  }

  // ---------------------------------------------------------------- Transmon
  async function runTransmon(el) { try { res.transmon = await post('/api/sqc/transmon', tr); renderTransmon(el); } catch (e) { errBox(el, e); } }
  function renderTransmon(el) {
    const r = res.transmon;
    clear(el).append(h('div', { class: 'form sqc-form' },
      numField('EJ/h', tr, 'EJ_GHz', { unit: 'GHz' }), numField('EC/h', tr, 'EC_GHz', { unit: 'GHz' }), numField('ng', tr, 'ng'), numField('charge cutoff N', tr, 'N', { step: 1 }),
      h('button', { class: 'primary', onclick: () => runTransmon(el) }, 'Solve H = 4EC(n−ng)² − EJ cos φ')));
    if (!r) { runTransmon(el); return; }
    const ok = r.mathieu.max_diff_GHz < 1e-9;
    el.append(h('div', { class: 'cards' },
      stat('f01', f(r.f01_GHz, 6) + ' GHz', `asymptotic √(8EJEC) − EC = ${f(r.f01_asym_GHz, 5)}`),
      stat('α/2π', f(r.alpha_MHz, 4) + ' MHz', `−EC = ${f(r.alpha_asym_MHz, 4)} MHz`),
      stat('EJ/EC', f(r.ratio, 4), `CΣ = ${f(r.C_sigma_fF, 4)} fF`),
      stat('f01 charge dispersion', f(Math.abs(r.f01_dispersion_kHz), 3) + ' kHz', `ε1 = ${f(r.dispersion_kHz[1], 3)}, Koch ${f(r.koch_dispersion_kHz[1], 3)} kHz`),
      stat('⟨0|n|1⟩', f(r.n01, 4), `asymptotic (EJ/8EC)^¼/√2 = ${f(r.n01_asym, 4)}`),
      stat('Mathieu check', h('span', { class: 'badge ' + (ok ? 'ok' : 'bad') }, ok ? 'agrees' : 'MISMATCH'), `max |E_matrix − E_Mathieu| = ${fmt.num(r.mathieu.max_diff_GHz, 2)} GHz`),
      stat('phase-grid check', fmt.num(r.phase.max_diff_GHz, 2) + ' GHz', `4th-order finite differences, M = 128, 256 + Richardson; ⟨cos φ⟩0 = ${f(r.phase.cos_expect, 4)}`)),
      h('div', { class: 'sqc-grid' },
        lineplot({ series: r.bands.E.map((y, m) => ({ name: `E${m} − E0(0)`, x: r.bands.ng, y })), xlabel: 'offset charge ng', ylabel: 'E (GHz)', width: 480, height: 300, legend: true, vlines: [{ x: r.ng }] }),
        lineplot({ series: [{ name: '|ε0|/EC exact', x: r.sweep.ratio, y: r.sweep.eps0 }, { name: '|ε1|/EC exact', x: r.sweep.ratio, y: r.sweep.eps1 },
          { name: '|ε0|/EC Koch', x: r.sweep.ratio, y: r.sweep.koch0, dash: '5 3' }, { name: '|ε1|/EC Koch', x: r.sweep.ratio, y: r.sweep.koch1, dash: '5 3' }],
        xlabel: 'EJ/EC', ylabel: 'charge dispersion / EC', logy: true, logx: true, width: 480, height: 300, legend: true, vlines: [{ x: r.ratio }] }),
        lineplot({ series: [{ name: 'V(φ) = −EJ cos φ', x: r.phase.phi, y: r.phase.V_GHz, color: '#8b95a5' },
          ...r.phase.prob.map((p, m) => ({ name: `|ψ${m}(φ)|² (offset E${m})`, x: r.phase.phi, y: p.map((v) => r.levels_GHz[m] + 0.25 * r.EJ_GHz * v) }))],
        xlabel: 'phase φ (rad)', ylabel: 'E (GHz)', width: 480, height: 300, legend: true, yrange: [-r.EJ_GHz * 1.05, Math.min(r.EJ_GHz, r.levels_GHz[3] + 0.6 * r.EJ_GHz)] }),
        lineplot({ series: [{ name: 'α/EC exact', x: r.sweep.ratio, y: r.sweep.alpha_over_EC }], xlabel: 'EJ/EC', ylabel: 'α / EC', logx: true, width: 480, height: 240, hlines: [{ y: -1 }], vlines: [{ x: r.ratio }] }),
        lineplot({ series: [{ name: 'max level error vs N', x: r.convergence.map((c) => c.N), y: r.convergence.map((c) => Math.max(c.err_GHz, 1e-16)) }], xlabel: 'charge cutoff N (|n| ≤ N)', ylabel: 'error (GHz)', logy: true, width: 480, height: 240, points: true })),
      h('h3', null, 'Levels (GHz)'),
      table([{ k: 'm', t: 'm' }, { k: 'E', t: 'charge basis', num: true, d: 10 }, { k: 'M', t: 'Mathieu (continued fraction)', num: true, d: 10 }, { k: 'P', t: 'phase grid (Richardson)', num: true, d: 8 }, { k: 'K', t: 'Koch asymptotic', num: true, d: 6 }, { k: 'e', t: 'ε_m (kHz)', num: true, d: 4 }, { k: 'ek', t: 'ε_m Koch (kHz)', num: true, d: 4 }],
        [0, 1, 2, 3].map((m) => ({ m, E: r.levels_GHz[m], M: r.mathieu.levels_GHz[m], P: r.phase.levels_GHz[m], K: r.koch_levels_GHz[m], e: r.dispersion_kHz[m], ek: r.koch_dispersion_kHz[m] }))),
      h('div', { class: 'note' }, `Mathieu: E = EC·a_ν(q), q = −EJ/2EC = ${f(r.mathieu.q, 5)}, ν = −2ng; characteristic values from the untruncated three-term continued fraction (independent of the matrix truncation).`),
      warns(r));
  }

  // ---------------------------------------------------------------- SQUID tuning
  async function runTunable(el) { try { res.tunable = await post('/api/sqc/tunable', tu); renderTunable(el); } catch (e) { errBox(el, e); } }
  function renderTunable(el) {
    const r = res.tunable;
    clear(el).append(h('div', { class: 'form sqc-form' },
      numField('EJΣ/h', tu, 'EJsum_GHz', { unit: 'GHz' }), numField('asymmetry d', tu, 'd'), numField('EC/h', tu, 'EC_GHz', { unit: 'GHz' }),
      numField('bias Φ/Φ0', tu, 'phi_bias'), numField('A_Φ', tu, 'A_phi_uPhi0', { unit: 'µΦ0' }),
      h('button', { class: 'primary', onclick: () => runTunable(el) }, 'Spectrum vs flux')));
    if (!r) { runTunable(el); return; }
    el.append(h('div', { class: 'cards' },
      stat('f_max (Φ = 0)', f(r.f_max_GHz, 5) + ' GHz'), stat('f_min (Φ0/2)', r.f_min_GHz === null ? '–' : f(r.f_min_GHz, 5) + ' GHz', 'second sweet spot (d ≠ 0)'),
      stat('f01 at bias', f(r.f01_bias_GHz, 5) + ' GHz', `EJ = ${f(r.EJ_bias_GHz, 4)} GHz`),
      stat('|∂f01/∂Φ|', f(r.dfdphi_GHz_per_Phi0, 4) + ' GHz/Φ0'), stat('Tφ (1/f flux)', r.Tphi_flux_us === null ? '∞ (sweet spot)' : f(r.Tphi_flux_us, 4) + ' µs')),
      lineplot({ series: [{ name: 'f01(Φ)', x: r.phi, y: r.f01_GHz }], xlabel: 'Φ / Φ0', ylabel: 'f01 (GHz)', width: 700, height: 300, vlines: [{ x: tu.phi_bias }] }),
      notes(r));
  }

  // ---------------------------------------------------------------- Readout
  async function runReadout(el) { try { res.readout = await post('/api/sqc/readout', ro); renderReadout(el); } catch (e) { errBox(el, e); } }
  function renderReadout(el) {
    const r = res.readout;
    clear(el).append(h('div', { class: 'form sqc-form' },
      numField('EJ/h', ro, 'EJ_GHz', { unit: 'GHz' }), numField('EC/h', ro, 'EC_GHz', { unit: 'GHz' }), numField('f_r', ro, 'fr_GHz', { unit: 'GHz' }),
      numField('g/2π', ro, 'g_MHz', { unit: 'MHz' }), numField('CPW w', ro, 'w_um', { unit: 'µm' }), numField('CPW s', ro, 's_um', { unit: 'µm' }),
      selField('substrate', ro, 'substrate', [['Si', 'Si'], ['sapphire', 'sapphire']]), numField('h (0 = ∞)', ro, 'h_um', { unit: 'µm' }),
      numField('κ/2π (0 = 2|χ|)', ro, 'kappa_MHz', { unit: 'MHz' }),
      h('button', { class: 'primary', onclick: () => runReadout(el) }, 'Resonator, χ, Purcell')));
    if (!r) { runReadout(el); return; }
    el.append(h('div', { class: 'cards' },
      stat('λ/4 length', f(r.length_mm, 4) + ' mm', `ε_eff = ${f(r.eeff, 4)}`), stat('Z0', f(r.Z0_Ohm, 4) + ' Ω'), stat('Cr / Lr', `${f(r.Cr_fF, 4)} fF`, `${f(r.Lr_nH, 4)} nH`),
      stat('g/2π', f(r.g_MHz, 4) + ' MHz', `β = ${f(r.beta, 4)}, Cg = ${f(r.Cg_fF, 3)} fF`), stat('Δ/2π', f(r.Delta_GHz, 4) + ' GHz'),
      stat('χ/2π (Koch 3.8)', f(r.chi_MHz, 4) + ' MHz', `exact ${f(r.chi_exact_MHz, 4)}, 2-level g²/Δ = ${f(r.chi_2level_MHz, 3)}`),
      stat('κ/2π', f(r.kappa_MHz, 4) + ' MHz', `Q_ext = ${f(r.Qext, 4)}`), stat('Purcell T1', f(r.T1_purcell_us, 4) + ' µs', `n_crit = ${f(r.n_crit, 4)}`)),
      warns(r), notes(r));
  }

  // ---------------------------------------------------------------- Pads & Palace
  const padBody = () => ({ Lp_um: pd.Lp_um, Wp_um: pd.Wp_um, s_um: pd.s_um, gp_um: pd.gp_um, wc_um: pd.wc_um, lc_um: pd.lc_um, sc_um: pd.sc_um, substrate: pd.substrate, CJ_fF: pd.CJ_fF, target_CS_fF: pd.target_CS_fF });
  async function runPads(el, Cm) {
    try { res.pads = await post('/api/sqc/pads', Cm ? { ...padBody(), Cm_fF: Cm } : padBody()); renderPads(el); } catch (e) { errBox(el, e); }
  }
  async function palaceJob() {
    try {
      const params = { geometry: 'transmon', Lp: pd.Lp_um, Wp: pd.Wp_um, s: pd.s_um, gp: pd.gp_um, wc: pd.wc_um, lc: pd.lc_um, sc: pd.sc_um,
        eps_r: res.pads ? res.pads.eps_r : 11.45, CJ_fF: pd.CJ_fF, h_min: pd.h_min, order: pd.order, np: pd.np };
      const j = await post('/api/jobs', { solver: 'sqc_palace', node: 'spark', structure: {}, params });
      pd.jobid = j.jobs[0].id; toast(`Palace job ${pd.jobid} started on spark`, 'success');
    } catch (e) { toast('Palace job: ' + e.message); }
  }
  async function loadPalace(el) {
    try {
      let id = pd.jobid;
      if (!id) {
        const L = (await api('/api/jobs')).jobs.filter((x) => x.solver === 'sqc_palace' && x.state === 'done');
        if (!L.length) { toast('no finished sqc_palace job', 'warning'); return; }
        id = L[0].id;
      }
      const j = await api('/api/job?id=' + encodeURIComponent(id));
      const r = j.result;
      if (!r || !r.maxwell_fF) { toast(`job ${id}: ${j.status.state}${r && r.error ? ' — ' + r.error : ''}`, 'warning'); return; }
      const p = j.job.params || {};
      Object.assign(pd, { Lp_um: p.Lp, Wp_um: p.Wp, s_um: p.s, gp_um: p.gp, wc_um: p.wc, lc_um: p.lc, sc_um: p.sc, CJ_fF: p.CJ_fF, jobid: id });
      res.palaceJob = { id, mesh: r.palace_mesh, timing: r.timing_s, names: r.maxwell_fF.names };
      await runPads(el, r.maxwell_fF.C);
    } catch (e) { errBox(el, e); }
  }
  function padSketch() {
    const L = pd.Lp_um, W = pd.Wp_um, s = pd.s_um, g = pd.gp_um, wc = pd.wc_um, lc = pd.lc_um, sc = pd.sc_um;
    const x0 = -s / 2 - L - g, x1 = s / 2 + L + (wc > 0 && lc > 0 ? sc + wc : 0) + g, y0 = -W / 2 - g, y1 = W / 2 + g;
    const m = 24, sw = 300, sc_ = (sw - 2 * m) / Math.max(x1 - x0, y1 - y0);
    const X = (x) => m + (x - x0) * sc_, Y = (y) => m + (y1 - y) * sc_;
    const rect = (a, b, c, d, cls) => h('rect', { x: X(a), y: Y(d), width: (c - a) * sc_, height: (d - b) * sc_, class: cls });
    const hgt = (y1 - y0) * sc_ + 2 * m;
    return h('svg', { class: 'sqc-sketch', width: sw, height: hgt, viewBox: `0 0 ${sw} ${hgt}` },
      h('rect', { x: 0, y: 0, width: sw, height: hgt, class: 'sqc-gnd' }), rect(x0, y0, x1, y1, 'sqc-gap'),
      rect(-s / 2 - L, -W / 2, -s / 2, W / 2, 'sqc-pad'), rect(s / 2, -W / 2, s / 2 + L, W / 2, 'sqc-pad'),
      wc > 0 && lc > 0 ? rect(s / 2 + L + sc, -lc / 2, s / 2 + L + sc + wc, lc / 2, 'sqc-cpl') : null,
      h('line', { x1: X(-s / 2), x2: X(s / 2), y1: Y(0), y2: Y(0), class: 'sqc-jj' }),
      h('text', { x: X(0), y: Y(0) - 6, 'text-anchor': 'middle', class: 'sqc-lbl' }, 'JJ'),
      h('text', { x: X(-s / 2 - L / 2), y: Y(W / 2) + 14, 'text-anchor': 'middle', class: 'sqc-lbl' }, 'pad 1'),
      h('text', { x: X(s / 2 + L / 2), y: Y(W / 2) + 14, 'text-anchor': 'middle', class: 'sqc-lbl' }, 'pad 2'),
      h('text', { x: 6, y: 14, class: 'sqc-lbl' }, `ground plane · pocket ${f(x1 - x0, 4)} × ${f(y1 - y0, 4)} µm`));
  }
  function renderPads(el) {
    const r = res.pads;
    clear(el).append(h('div', { class: 'form sqc-form' },
      numField('pad length Lp', pd, 'Lp_um', { unit: 'µm' }), numField('pad width Wp', pd, 'Wp_um', { unit: 'µm' }), numField('pad gap s', pd, 's_um', { unit: 'µm' }),
      numField('pocket gap', pd, 'gp_um', { unit: 'µm' }), numField('coupler w', pd, 'wc_um', { unit: 'µm' }), numField('coupler l', pd, 'lc_um', { unit: 'µm' }),
      numField('coupler gap', pd, 'sc_um', { unit: 'µm' }), selField('substrate', pd, 'substrate', [['Si', 'Si'], ['sapphire', 'sapphire']]), numField('C_J', pd, 'CJ_fF', { unit: 'fF' }),
      numField('target CΣ (0 = none)', pd, 'target_CS_fF', { unit: 'fF' })),
      h('div', { class: 'row' }, h('button', { class: 'primary', onclick: () => runPads(el) }, 'Analytic estimate'),
        h('span', { class: 'note' }, 'Palace:'), numField('h_min', pd, 'h_min', { unit: 'µm' }), numField('order', pd, 'order', { step: 1 }), numField('MPI ranks', pd, 'np', { step: 1 }),
        h('button', { onclick: palaceJob, title: 'POST /api/jobs solver sqc_palace on spark (Palace runs on 10.0.0.102)' }, 'Run Palace (job)'),
        h('button', { onclick: () => loadPalace(el), title: 'load the Maxwell matrix of the latest (or this) sqc_palace job' }, 'Load Palace result'),
        pd.jobid ? h('a', { href: '#', onclick: (e) => { e.preventDefault(); go('jobs', { id: pd.jobid }); } }, `job ${pd.jobid}`) : null));
    if (!r) { runPads(el); return; }
    const a = r.analytic, p = r.palace;
    const mat = (M, names) => table([{ k: 'n', t: '' }, ...names.map((n, i) => ({ k: 'c' + i, t: n, num: true, d: 4 }))],
      M.map((row, i) => Object.fromEntries([['n', names[i]], ...row.map((v, j) => ['c' + j, v])])));
    const names = ['pad 1', 'pad 2', 'coupler'].slice(0, a.Cm_fF.length);
    el.append(h('div', { class: 'row', style: { alignItems: 'flex-start' } }, padSketch(),
      h('div', { class: 'col' },
        h('div', { class: 'cards' },
          stat('CΣ analytic', f(a.C_sigma_fF, 4) + ' fF', `EC/h = ${f(1e3 * a.EC_GHz, 4)} MHz, β = ${f(a.beta, 3)}`),
          p ? stat('CΣ Palace', f(p.C_sigma_fF, 4) + ' fF', `EC/h = ${f(1e3 * p.EC_GHz, 4)} MHz, β = ${f(p.beta, 3)}`) : null,
          p ? stat('analytic / Palace', f(r.ratio_analytic_over_palace, 4), 'CΣ') : null,
          r.Wp_for_target_um ? stat('Wp for target (analytic)', f(r.Wp_for_target_um, 4) + ' µm', `CΣ = ${pd.target_CS_fF} fF`) : null),
        h('h3', null, 'Maxwell capacitance matrix, analytic (fF)'), mat(a.Cm_fF, names),
        p ? h('h3', null, `Maxwell capacitance matrix, Palace (fF) — job ${res.palaceJob ? res.palaceJob.id : ''}`) : null, p ? mat(p.Cm_fF, names) : null,
        p && res.palaceJob && res.palaceJob.mesh ? h('div', { class: 'note' }, 'Palace mesh: ' + JSON.stringify(res.palaceJob.mesh)) : null)),
      notes(r));
  }

  // ---------------------------------------------------------------- Two qubits
  async function runCoupling(el) { try { res.coupling = await post('/api/sqc/coupling', cp); renderCoupling(el); } catch (e) { errBox(el, e); } }
  function renderCoupling(el) {
    const r = res.coupling;
    clear(el).append(h('div', { class: 'form sqc-form' },
      selField('coupling', cp, 'mode', [['direct', 'direct capacitor Cc'], ['bus', 'resonator bus']]),
      numField('f1', cp, 'f1_GHz', { unit: 'GHz' }), numField('f2', cp, 'f2_GHz', { unit: 'GHz' }), numField('α1/2π', cp, 'a1_MHz', { unit: 'MHz' }), numField('α2/2π', cp, 'a2_MHz', { unit: 'MHz' }),
      numField('Cc', cp, 'Cc_fF', { unit: 'fF' }), numField('C1 (CΣ)', cp, 'C1_fF', { unit: 'fF' }), numField('C2 (CΣ)', cp, 'C2_fF', { unit: 'fF' }),
      numField('g1/2π (bus)', cp, 'g1_MHz', { unit: 'MHz' }), numField('g2/2π (bus)', cp, 'g2_MHz', { unit: 'MHz' }), numField('f_bus', cp, 'fr_GHz', { unit: 'GHz' }),
      numField('CR drive Ω/2π', cp, 'Omega_MHz', { unit: 'MHz' }),
      h('button', { class: 'primary', onclick: () => runCoupling(el) }, 'J, ZZ, gate times')));
    if (!r) { runCoupling(el); return; }
    el.append(h('div', { class: 'cards' },
      stat('J/2π', f(r.J_MHz, 4) + ' MHz', r.mode === 'direct' ? `matrix-element form ${f(r.J_matrix_element_MHz, 4)} MHz` : 'g1g2/2 (1/Δ1 + 1/Δ2)'),
      stat('static ZZ/2π', f(r.zz_kHz, 4) + ' kHz', `exact ${f(r.zz_exact_kHz, 4)} kHz`),
      stat('t_CZ', f(r.t_cz_ns, 4) + ' ns', 'π/(√2 J)'), stat('t_iSWAP', f(r.t_iswap_ns, 4) + ' ns', 'π/(2J)'), stat('t_CR', f(r.t_cr_ns, 4) + ' ns', 'π/(2Ω_ZX)')),
      warns(r), notes(r));
  }

  // ---------------------------------------------------------------- QASM
  async function runQasm(el) {
    try { res.qasm = await post('/api/sqc/qasm', qa.qasm.trim() ? qa : { ...qa, qasm: '' }); renderQasm(el); } catch (e) { errBox(el, e); }
  }
  function renderQasm(el) {
    const r = res.qasm;
    const ta = h('textarea', { rows: 9, spellcheck: 'false', class: 'sqc-qasm', placeholder: 'OpenQASM 2.0 (empty = use the example)' });
    ta.value = qa.qasm; ta.addEventListener('change', () => { qa.qasm = ta.value; });
    clear(el).append(h('div', { class: 'row', style: { alignItems: 'flex-start' } },
      h('div', { class: 'col', style: { flex: 1, minWidth: '280px' } }, ta,
        h('div', { class: 'row' }, selField('example', qa, 'example', examples.length ? examples.map((x) => x.name) : [qa.example], { onchange: () => { const x = examples.find((e) => e.name === qa.example); if (x) { qa.qasm = x.qasm; ta.value = x.qasm; } } }),
          h('button', { onclick: () => go('qc') }, 'Open the Quantum computer page'))),
      h('div', { class: 'form sqc-form', style: { flex: 1 } },
        selField('native 2q gate', qa, 'native', [['cz', 'CZ (flux, |11⟩–|02⟩)'], ['iswap', 'iSWAP'], ['cr', 'cross resonance']]),
        numField('J/2π', qa, 'J_MHz', { unit: 'MHz' }), numField('T1', qa, 'T1_us', { unit: 'µs' }), numField('T2', qa, 'T2_us', { unit: 'µs' }),
        numField('1q pulse', qa, 't1q_ns', { unit: 'ns' }), numField('CR Ω/2π', qa, 'Omega_MHz', { unit: 'MHz' }), numField('CR Δ/2π', qa, 'Delta_MHz', { unit: 'MHz' }),
        numField('α/2π', qa, 'alpha_MHz', { unit: 'MHz' }), numField('readout', qa, 't_ro_ns', { unit: 'ns' }), numField('readout error', qa, 'readout_error'),
        h('button', { class: 'primary', onclick: () => runQasm(el) }, 'Estimate on transmons'))));
    if (!r) { runQasm(el); return; }
    el.append(h('div', { class: 'cards' },
      stat('circuit fidelity', f(r.fidelity, 4), `gates ${f(r.fidelity_gates, 4)} · idle ${f(r.fidelity_idle, 4)} · readout ${f(r.fidelity_readout, 4)}`),
      stat('duration', f(r.duration_ns, 4) + ' ns', `with readout ${f(r.duration_with_readout_ns, 4)} ns`),
      stat(`native ${r.native} gates`, String(r.counts.native_2q), `t = ${f(r.t2q_ns, 4)} ns each`),
      stat('1q pulses', String(r.counts.pulses_1q), `${r.counts.virtual_z} virtual Z`),
      stat('error per 2q gate', fmt.num(r.per_gate_error.native_2q, 3), `1q: ${fmt.num(r.per_gate_error['1q'], 3)}`),
      stat('qubits', String(r.n_qubits), `Tφ = ${f(r.Tphi_us, 4)} µs`)),
      warns(r), notes(r));
  }

  return {
    // #/sqc?tab=<id> opens a tab (Design by default); &palace=<job id> loads that Palace job into Pads & Palace
    async show(params = {}) {
      renderLeft();
      if (!examples.length) { try { examples = (await api('/api/qc/examples')).examples || []; } catch (e) { examples = []; } }
      if (params.palace && /^[0-9A-Za-z-]+$/.test(params.palace)) pd.jobid = params.palace;
      const tab = ['design', 'junction', 'transmon', 'tunable', 'readout', 'pads', 'coupling', 'qasm'].includes(params.tab) ? params.tab : null;
      if (tab && tab !== 'design') {
        if (!res.design) { try { res.design = await post('/api/sqc/design', sp); pushToTabs(true); } catch (e) { /* the tab still renders with defaults */ } }
        T.show(tab);
        if (tab === 'pads' && pd.jobid) loadPalace(T.body);
      } else if (!res.design) { T.show('design'); runDesign(); } else T.refresh();
    },
  };
}
