// Solver invariants: (a) cell-averaged vacuum invariants in Ω above the current structure's unit cell (VacuumCell),
// (b) permittivity-fit audit (passivity, Kramers–Kronig) with deliberately broken demo fits, (c) invariants blocks of job results.
import { api, post, h, clear, toast, tabs, numField, selField, store, fmt } from '../app.js';
import { lineplot, table } from '../plot.js';

const badge = (ok, t) => h('span', { class: 'badge ' + (ok ? 'ok' : 'bad') }, t || (ok ? 'pass' : 'FAIL'));
const info = (t) => h('span', { class: 'badge info' }, t);

export function create(root) {
  const st = { orders: 2, zs: '0.05, 0.1, 0.2', quad: 'fast', ln: 'zelmon', ref_orders: 2 };
  const res = { cell: null, ref: null, mat: null, jobs: null, job: null };
  const left = h('div', { class: 'left', style: { width: '300px' } });
  const T = tabs([
    { id: 'cell', label: '(a) Vacuum invariants in Ω', render: renderCell },
    { id: 'mat', label: '(b) Permittivity audit', render: renderMat },
    { id: 'jobs', label: '(c) Job results', render: renderJobs },
    { id: 'about', label: 'Rules', render: renderAbout },
  ]);
  root.append(h('div', { class: 'split' }, left, h('div', { class: 'right' }, T.bar, T.body)));

  function renderLeft() {
    clear(left).append(
      h('h2', null, 'Unit cell above'),
      h('div', { class: 'note' }, `structure: ${store.structure ? store.structure.name : 'default'}. Ω = vacuum above the top surface; RCWA Green function with a partition-of-unity Bloch sum, cell-averaged.`),
      h('div', { class: 'form' }, numField('Fourier orders ±n', st, 'orders', { step: 1 }),
        h('label', null, 'heights z (µm)', (() => { const i = h('input', { value: st.zs }); i.addEventListener('change', () => { st.zs = i.value; }); return i; })()),
        selField('quadrature', st, 'quad', [['fast', 'fast (nθ 16, nφ 16)'], ['accurate', 'accurate (nθ 20, nφ 24)']]),
        selField('LiNbO3 model', st, 'ln', [['zelmon', 'Zelmon (optics)'], ['phonon', 'UV + Barker–Loudon (passive IR)']])),
      h('button', { class: 'primary', onclick: runCell }, 'Compute z scan'),
      h('div', { class: 'note' }, '±2 orders, 3 heights: ~45 s on 16 threads (patterned 2D cells: ±2 cap).'),
      h('h2', null, 'Reference case'),
      selField('orders', st, 'ref_orders', [[2, '±2'], [4, '±4'], [8, '±8 (slow)']]),
      h('button', { onclick: runRef }, 'Si grating | gap | Au'),
      h('h2', null, 'Permittivity audit'),
      h('button', { onclick: runMat }, 'Audit materials'),
      h('h2', null, 'Jobs'),
      h('button', { onclick: runJobs }, 'Scan job results'));
  }
  async function run(key, path, b, tab, get) {
    T.show(tab); T.body.prepend(h('div', { class: 'note' }, 'computing…'));
    try { res[key] = get ? await api(path) : await post(path, b); } catch (e) { toast(e.message); }
    T.show(tab);
  }
  const zs = () => st.zs.split(/[ ,;]+/).map(Number).filter((x) => isFinite(x) && x > 0);
  const runCell = () => run('cell', '/api/invariants/cell', { structure: store.structure, orders: st.orders, zs: zs(), quad: st.quad, ln_model: st.ln }, 'cell');
  const runRef = () => run('ref', '/api/invariants/reference', { orders: Number(st.ref_orders) }, 'cell');
  const runMat = () => run('mat', '/api/invariants/materials', { structure: store.structure }, 'mat');
  const runJobs = () => run('jobs', '/api/invariants/jobs', null, 'jobs', true);

  const checkCols = [{ k: 'z', t: 'z (µm)', num: true }, { k: 'rho', t: 'ρ̄ (J/m³)', num: true }, { k: 'P', t: 'P̄ (Pa)', num: true },
    { k: 'three_rho_minus_P', t: '3ρ̄ − P̄', num: true }, { k: 't3', t: '3ρ̄ ≥ P̄' }, { k: 'tangential_min', t: 'T(k,k) tangential min', num: true }, { k: 'tt', t: 'NEC ∥' },
    { k: 'qei_ratio_min', t: 'QEI margin (≥ −1)', num: true }, { k: 'tq', t: 'QEI' }, { k: 'tr', t: 'traceless' }, { k: 'normal_min', t: 'T(k,k) normal', num: true }, { k: 'tn', t: 'normal k' }];
  const decorate = (rows) => rows.map((r) => ({ ...r, t3: badge(r.three_rho_ok), tt: badge(r.tangential_ok), tq: badge(r.qei_ok), tr: badge(r.traceless_ok), tn: info('information') }));

  function renderCell(el) {
    const r = res.cell, f = res.ref;
    if (!r && !f) { el.append(h('div', { class: 'empty' }, 'Compute the z scan above the current structure, or run the Si-grating reference (HADAMARD study: ρ̄ = 90.43 J/m³, P̄ = −3.352 Pa at ±8 orders).')); return; }
    if (r) {
      el.append(h('div', { class: 'row', style: { margin: '6px 0' } }, h('b', null, `${r.lattice}, ±${r.orders} orders `), r.all_pass ? badge(true, 'all invariants hold') : badge(false, 'violation'),
        ' decay ', r.decay.decays ? badge(true, `slope ${fmt.num(r.decay.slope)}`) : badge(false, 'no decay: vacuum subtraction?'), h('span', { class: 'dim' }, `  ${fmt.secs(r.seconds)} · LN ${r.ln_model}`)));
      el.append(table(checkCols, decorate(r.rows)));
      const z = r.rows.map((x) => x.z);
      el.append(h('div', { class: 'row', style: { alignItems: 'flex-start' } },
        lineplot({ width: 480, height: 250, logx: true, logy: true, title: 'cell-averaged ρ̄ and 3ρ̄ − P̄ (J/m³)', xlabel: 'z (µm)', series: [{ name: 'ρ̄', x: z, y: r.rows.map((x) => x.rho), points: true }, { name: '3ρ̄ − P̄', x: z, y: r.rows.map((x) => x.three_rho_minus_P), points: true }, { name: 'T(k,k) ∥ min', x: z, y: r.rows.map((x) => x.tangential_min), points: true }] }),
        lineplot({ width: 420, height: 250, logx: true, title: 'QEI margin (sampled / |bound|)', xlabel: 'z (µm)', series: [{ name: 'min over η', x: z, y: r.rows.map((x) => x.qei_ratio_min), points: true }], hlines: [{ y: -1, color: '#ff6b6b' }] })));
      if (r.planar && r.planar.length && !r.planar[0].error) {
        el.append(h('h3', null, 'planar volume-average analogue (VacuumQED, flags exactly as vacuum_invariants returns them)'),
          table([{ k: 'z', t: 'z', num: true }, { k: 'rho', t: 'ρ (J/m³)', num: true }, { k: 'P', t: 'P (Pa)', num: true }, { k: 'fl', t: 'flags' }],
            r.planar.map((p) => ({ ...p, fl: h('span', null, Object.entries(p.flags).map(([k, v]) => h('span', { class: 'badge ' + (v ? 'ok' : 'bad'), style: { marginRight: '3px' } }, k))) }))));
      }
      r.notes.forEach((n) => el.append(h('div', { class: 'note' }, n)));
    }
    if (f) {
      el.append(h('h3', null, `reference: ${f.description}`));
      el.append(h('div', { class: 'card' }, `±${f.orders}: ρ̄(0.3a) = ${fmt.num(f.rho_03a, 6)} J/m³, P̄ = ${fmt.num(f.P, 5)} Pa (P̄ at 0.6a: ${fmt.num(f.P_06a, 5)}) `,
        f.ref ? h('span', null, ' vs study ', badge(f.ref.rho_relerr < 1e-4 && f.ref.P_relerr < 1e-3, `ρ̄ rel ${fmt.num(f.ref.rho_relerr, 2)}, P̄ rel ${fmt.num(f.ref.P_relerr, 2)}`)) : null, h('span', { class: 'dim' }, ` ${fmt.secs(f.seconds)}`)));
      el.append(table([{ k: 'orders', t: 'orders ±n', num: true }, { k: 'rho', t: 'ρ̄ (J/m³)', num: true }, { k: 'P', t: 'P̄ (Pa)', num: true }], f.ref_table));
      el.append(table(checkCols, decorate(f.rows)));
    }
  }

  function renderMat(el) {
    const r = res.mat;
    if (!r) { el.append(h('div', { class: 'empty' }, 'Audit every material of the structure plus deliberately broken fits (LN_PH_LEGACY, a gain pole, negative damping, a constant-loss proxy). Each broken fit must be flagged.')); return; }
    r.explain.forEach((x) => el.append(h('div', { class: 'note' }, x)));
    el.append(table([{ k: 'lab', t: 'model' }, { k: 'role', t: 'role' }, { k: 'okb', t: 'verdict' }, { k: 'passive_real', t: 'min Im ε eig', num: true }, { k: 'kk_relerr', t: 'KK rel. err', num: true }, { k: 'iss', t: 'issues' }],
      r.rows.map((x) => ({ ...x, lab: x.label, okb: x.role.startsWith('demo') ? (x.ok ? badge(false, 'NOT flagged') : badge(true, 'flagged (expected)')) : badge(x.ok, x.ok ? 'passive, causal' : 'flagged'),
        iss: h('div', { class: 'inv-issues' }, (x.issues || []).map((s) => h('div', null, s))) }))));
    const curves = r.rows.filter((x) => x.curves);
    const grid = h('div', { class: 'inv-curves' });
    curves.forEach((x) => {
      const c = x.curves;
      grid.append(h('div', null,
        lineplot({ width: 400, height: 200, logx: true, title: x.label.slice(0, 60), xlabel: 'ω (µm⁻¹)', ylabel: 'Im ε', series: c.components.map((k, i) => ({ name: `Im ε #${i + 1}`, x: c.omega, y: k.im })), hlines: [{ y: 0 }] }),
        lineplot({ width: 400, height: 170, logx: true, title: 'ε(iξ): model vs Kramers–Kronig', xlabel: 'ξ (µm⁻¹)', series: c.components.flatMap((k, i) => [{ name: `ε(iξ) #${i + 1}`, x: c.xi, y: k.imag_axis }, k.kk ? { name: `KK #${i + 1}`, x: c.xi_kk, y: k.kk, points: true } : null]).filter(Boolean) })));
    });
    el.append(h('h3', null, 'Im ε(ω) and the imaginary axis'), grid);
  }

  function renderJobs(el) {
    const r = res.jobs;
    if (!r) { el.append(h('div', { class: 'empty' }, 'Scan /api/jobs results for an "invariants" block.')); return; }
    el.append(h('div', { class: 'note' }, r.providers.length ? `solvers that emit an invariants block: ${r.providers.map((p) => p.label).join(', ')}` :
      'No registered solver declares an "invariants" output yet. Solvers that compute fields in a vacuum region (VacuumCell / VacuumQED studies) can add one in the format below; the page then checks it.'));
    const withInv = r.jobs.filter((j) => j.has_invariants);
    el.append(table([{ k: 'id', t: 'job', mono: true }, { k: 'solver', t: 'solver' }, { k: 'label', t: 'label' }, { k: 'state', t: 'state' }, { k: 'inv', t: 'invariants' }],
      r.jobs.map((j) => ({ ...j, inv: j.has_invariants ? h('button', { onclick: async () => { try { res.job = await api('/api/invariants/job?id=' + encodeURIComponent(j.id)); T.show('jobs'); } catch (e) { toast(e.message); } } }, 'check') : h('span', { class: 'dim' }, 'none') }))));
    if (!withInv.length) el.append(h('div', { class: 'note' }, `${r.jobs.length} job result(s) scanned; none carries an invariants block.`));
    if (res.job) {
      el.append(h('h3', null, `job ${res.job.id} (${res.job.solver}) `), res.job.all_pass ? badge(true) : badge(false), table(checkCols, decorate(res.job.rows)));
    }
    el.append(h('details', null, h('summary', null, 'invariants block format'), h('pre', { class: 'code' }, JSON.stringify(r.format, null, 1))));
  }

  function renderAbout(el) {
    el.append(h('div', { class: 'col inv-about' },
      h('p', null, 'Rules checked for any solver output in a source-free vacuum region Ω next to passive, reciprocal, stationary bodies (Brown–Maclay, Lifshitz / macroscopic QED, Ford–Roman / Fewster quantum energy inequalities):'),
      h('ul', null,
        h('li', null, 'tangential null energy: T(k,k) ≥ 0 for null k parallel to the surface (test)'),
        h('li', null, '3ρ̄ ≥ P̄ (test)'),
        h('li', null, 'worldline QEI: sampled ⟨T(u,u)⟩ ≥ −(1/8π²)∫|g″|² for sampling times L ≤ 2·distance to the boundary (test)'),
        h('li', null, 'tracelessness of the EM stress tensor ρ = P_xx + P_yy + P_zz, and decay of ρ away from an isolated surface (catch a missing vacuum subtraction)'),
        h('li', null, 'normal-direction T(k,k) = ρ + P_zz ∓ 2T0z: information, not a test (= 4ρ = −17.3 J/m³ between ideal plates at 100 nm)'),
        h('li', null, 'ρ ≥ 0 holds outside an isolated half-space, not in gaps in general')),
      h('p', { class: 'note' }, 'Earlier text attributed these statements to a “Helfer–Lang theorem”. That is a misattribution. The results are the vacuum invariants of a boundary-modified Hadamard state, as listed above.')));
  }

  store.on(() => { res.cell = null; renderLeft(); if (T.current() === 'cell') T.refresh(); });
  renderLeft();
  T.show('cell');
  let auto = false;
  return { show(p = {}) { if (p.run && !auto) { auto = true; ({ cell: runCell, reference: runRef, materials: runMat, jobs: runJobs })[p.run in { reference: 1, materials: 1, jobs: 1 } ? p.run : 'cell'](); } } };
}
