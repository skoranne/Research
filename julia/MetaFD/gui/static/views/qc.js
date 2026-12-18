// Quantum computer design: OpenQASM 2.0 -> statevector, Clifford+T(+rz) basis with peephole optimisation, dual-rail
// photonic netlist (MZI meshes, Ralph/Hofmann–Takeuchi or Knill CZ), exact Fock simulation by permanents, noise Monte
// Carlo, support-preserving phase rounding on 2π/M grids, other modalities, fusion / CV estimates, MINSPM hand-off.
import { api, post, h, clear, toast, tabs, numField, selField, fmt } from '../app.js';
import { lineplot, table, PALETTE } from '../plot.js';

const SVGNS = 'http://www.w3.org/2000/svg';
const S = (tag, attrs, ...kids) => { const e = document.createElementNS(SVGNS, tag); for (const [k, v] of Object.entries(attrs || {})) if (v !== null && v !== undefined) e.setAttribute(k, v); kids.flat().forEach((c) => c !== null && c !== undefined && e.append(typeof c === 'string' ? document.createTextNode(c) : c)); return e; };
const badge = (ok, t) => h('span', { class: 'badge ' + (ok ? 'ok' : 'bad') }, t || (ok ? 'pass' : 'FAIL'));
const stat = (k, v, s) => h('div', { class: 'card stat' }, h('div', { class: 'k' }, k), h('div', { class: 'v' }, v), s ? h('div', { class: 's' }, s) : null);
const pfmt = (x) => { const k = x / (Math.PI / 4); return Math.abs(k - Math.round(k)) < 1e-9 ? (Math.round(k) === 0 ? '0' : `${Math.round(k)}π/4`) : x.toFixed(3); };

/** Circuit diagram: gates [{name, q, p}] on n wires, ASAP columns. */
function circuitSVG(n, gates, measures = []) {
  const col = [], lvl = new Array(n).fill(0);
  gates.forEach((g) => { const lo = Math.min(...g.q), hi = Math.max(...g.q); let c = 0; for (let q = lo; q <= hi; q++) c = Math.max(c, lvl[q]); for (let q = lo; q <= hi; q++) lvl[q] = c + 1; col.push(c); });
  const nc = Math.max(0, ...lvl) + (measures.length ? 1 : 0), dx = 46, dy = 38, x0 = 48, y0 = 22;
  const W = x0 + nc * dx + 30, H = y0 + n * dy;
  const svg = S('svg', { class: 'qc-circuit', width: W, height: H, viewBox: `0 0 ${W} ${H}` });
  for (let q = 0; q < n; q++) { svg.append(S('line', { x1: 34, x2: W - 10, y1: y0 + q * dy, y2: y0 + q * dy, class: 'wire' }), S('text', { x: 4, y: y0 + q * dy + 4, class: 'lbl' }, `q${q}`)); }
  const box = (x, y, t, cls = 'gate') => [S('rect', { x: x - 17, y: y - 13, width: 34, height: 26, rx: 4, class: cls }), S('text', { x, y: y + 4, 'text-anchor': 'middle', class: 'gt' }, t)];
  gates.forEach((g, i) => {
    const x = x0 + col[i] * dx + dx / 2, ys = g.q.map((q) => y0 + q * dy);
    const label = g.name + (g.p && g.p.length ? `(${g.p.map(pfmt).join(',')})` : '');
    const title = S('title', null, label + ' ' + g.q.map((q) => 'q' + q).join(','));
    const grp = S('g', null, title);
    if (g.q.length > 1) grp.append(S('line', { x1: x, x2: x, y1: Math.min(...ys), y2: Math.max(...ys), class: 'ctl' }));
    const ctrlTarget = { cx: 'x', CX: 'x', cz: 'z', cy: 'y', ch: 'h', crx: 'rx', cry: 'ry', crz: 'rz', cu1: 'u1', cp: 'p', cu3: 'u3', ccx: 'x', ccz: 'z', cswap: 'swap' };
    if (g.name === 'swap') { ys.forEach((y) => grp.append(S('text', { x, y: y + 5, 'text-anchor': 'middle', class: 'swp' }, '×'))); }
    else if (ctrlTarget[g.name]) {
      const nctl = g.name.startsWith('cc') || g.name === 'cswap' ? 2 : 1, tg = ctrlTarget[g.name];
      ys.slice(0, nctl).forEach((y) => grp.append(S('circle', { cx: x, cy: y, r: 4, class: 'dot' })));
      ys.slice(nctl).forEach((y) => {
        if (tg === 'x') grp.append(S('circle', { cx: x, cy: y, r: 9, class: 'oplus' }), S('line', { x1: x - 9, x2: x + 9, y1: y, y2: y, class: 'ctl' }), S('line', { x1: x, x2: x, y1: y - 9, y2: y + 9, class: 'ctl' }));
        else if (tg === 'z') grp.append(S('circle', { cx: x, cy: y, r: 4, class: 'dot' }));
        else if (tg === 'swap') grp.append(S('text', { x, y: y + 5, 'text-anchor': 'middle', class: 'swp' }, '×'));
        else grp.append(...box(x, y, tg + (g.p && g.p.length ? '' : '')));
      });
    } else if (g.q.length === 1) { grp.append(...box(x, ys[0], g.name.length > 4 ? g.name.slice(0, 4) : g.name, ['t', 'tdg'].includes(g.name) ? 'gate tg' : 'gate')); }
    else { grp.append(S('rect', { x: x - 17, y: Math.min(...ys) - 13, width: 34, height: Math.max(...ys) - Math.min(...ys) + 26, rx: 4, class: 'gate' }), S('text', { x, y: (Math.min(...ys) + Math.max(...ys)) / 2 + 4, 'text-anchor': 'middle', class: 'gt' }, g.name)); }
    svg.append(grp);
  });
  if (measures.length) { const x = x0 + (nc - 1) * dx + dx / 2; measures.forEach((m) => svg.append(...box(x, y0 + m.q * dy, 'M', 'gate meas'))); }
  return svg;
}

/** Chip layout: modes as waveguides, components in greedy columns. */
function chipSVG(net) {
  const N = net.modes, comps = net.components, lvl = new Array(N).fill(0), col = [];
  comps.forEach((c) => {
    if (c.type === 'source') { col.push(-1); return; }
    if (c.type === 'detector') { col.push(-2); return; }
    const lo = Math.min(...c.modes), hi = Math.max(...c.modes); let k = 0; for (let m = lo; m <= hi; m++) k = Math.max(k, lvl[m]); for (let m = lo; m <= hi; m++) lvl[m] = k + 1; col.push(k);
  });
  const nc = Math.max(1, ...lvl), dx = 54, dy = 26, x0 = 70, y0 = 18;
  const W = x0 + nc * dx + 60, H = y0 + N * dy;
  const svg = S('svg', { class: 'qc-chip', width: W, height: H, viewBox: `0 0 ${W} ${H}` });
  const qubitOf = {}; net.logical.forEach((l) => l.rails.forEach((r, k) => { qubitOf[r] = `q${l.qubit}${k ? '₁' : '₀'}`; }));
  for (let m = 0; m < N; m++) svg.append(S('line', { x1: 40, x2: W - 26, y1: y0 + m * dy, y2: y0 + m * dy, class: 'wg' }), S('text', { x: 2, y: y0 + m * dy + 4, class: 'lbl' }, qubitOf[m] || `a${m}`));
  const gcol = (c) => PALETTE[(c.gadget_of ?? 0) % PALETTE.length];
  comps.forEach((c, i) => {
    const ys = c.modes.map((m) => y0 + m * dy), t = S('title', null, JSON.stringify(c));
    if (col[i] === -1) { svg.append(S('polygon', { points: `40,${ys[0] - 7} 52,${ys[0]} 40,${ys[0] + 7}`, class: 'src' }, t)); return; }
    if (col[i] === -2) { const cls = c.role === 'herald' ? 'det herald' : c.role === 'dump' ? 'det dump' : 'det'; svg.append(S('path', { d: `M${W - 26},${ys[0] - 8} a8,8 0 0,1 0,16 z`, class: cls }, t)); return; }
    const x = x0 + col[i] * dx + dx / 2, ya = Math.min(...ys), yb = Math.max(...ys);
    if (c.type === 'mzi') svg.append(S('g', null, t, S('rect', { x: x - 20, y: ya - 7, width: 40, height: yb - ya + 14, rx: 6, class: 'mzi', stroke: gcol(c) }), S('text', { x, y: (ya + yb) / 2 + 4, 'text-anchor': 'middle', class: 'ct' }, c.theta_k !== undefined ? `${c.theta_k},${c.phi_k}` : 'MZI')));
    else if (c.type === 'bs') svg.append(S('g', null, t, S('path', { d: `M${x - 12},${ya} L${x + 12},${yb} M${x - 12},${yb} L${x + 12},${ya}`, class: 'bs', stroke: gcol(c) }), S('text', { x, y: ya - 4, 'text-anchor': 'middle', class: 'ct' }, c.eta ? `${fmt.num(c.eta, 2)}` : 'bs')));
    else if (c.type === 'ps') svg.append(S('g', null, t, S('circle', { cx: x, cy: ys[0], r: 7, class: 'ps', stroke: gcol(c) }), S('text', { x, y: ys[0] - 10, 'text-anchor': 'middle', class: 'ct' }, c.phi_k !== undefined ? `${c.phi_k}` : 'φ')));
  });
  return svg;
}

export function create(root) {
  const st = { qasm: '', name: 'bell', cz: 'auto', M: 0, rg: 'false', mu: 0.01, V: 0.97, eta_herald: 0.8, eta_det: 0.9, dark: 1e-6, sigma_phase: 0.01, loss_db_mzi: 0.1, n_traj: 200,
    rate: 3.6e3, pump: 10, frep: 1e8, mux: 1 };
  let examples = [], res = null, sim = null, mres = null, sendr = null, mparams = null;
  const ta = h('textarea', { class: 'qc-src', spellcheck: 'false', rows: 18 });
  ta.addEventListener('input', () => { st.qasm = ta.value; });
  const left = h('div', { class: 'left', style: { width: '340px' } });
  const T = tabs([
    { id: 'circ', label: 'Circuit', render: renderCirc },
    { id: 'comp', label: 'Compiled QASM', render: renderComp },
    { id: 'phot', label: 'Photonic chip', render: renderPhot },
    { id: 'sim', label: 'Fock simulation & noise', render: renderSim },
    { id: 'mod', label: 'Modalities & resources', render: renderMod },
    { id: 'minspm', label: 'MINSPM', render: renderMinspm },
  ]);
  root.append(h('div', { class: 'split' }, left, h('div', { class: 'right' }, T.bar, T.body)));

  const budget = () => ({ mu: st.mu, V: st.V, eta_herald: st.eta_herald, eta_det: st.eta_det, dark: st.dark, sigma_phase: st.sigma_phase, loss_db_mzi: st.loss_db_mzi, n_traj: st.n_traj });
  const body = () => ({ qasm: st.qasm, name: st.name, cz_kind: st.cz, M: Number(st.M), round_gadgets: st.rg === 'true', budget: budget(),
    rates: { pairs_per_s_mW: st.rate, pump_mW: st.pump, f_rep_Hz: st.frep, mux: st.mux, eta_herald: st.eta_herald, eta_det: st.eta_det },
    modality_params: mparams || undefined });

  function renderLeft() {
    const file = h('input', { type: 'file', accept: '.qasm,.txt' });
    file.addEventListener('change', async () => { const f = file.files[0]; if (!f) return; st.qasm = await f.text(); st.name = f.name.replace(/\.[^.]*$/, ''); ta.value = st.qasm; renderLeft(); });
    ta.value = st.qasm;
    clear(left).append(
      h('h2', null, 'OpenQASM 2.0'),
      h('div', { class: 'row' }, selField('example', st, 'ex', [['', '—'], ...examples.map((e) => [e.name, e.name])], { onchange: (v) => { const e = examples.find((x) => x.name === v); if (e) { st.qasm = e.qasm; st.name = e.name; renderLeft(); compile(); } } }),
        h('label', null, 'upload', file)),
      ta,
      h('div', { class: 'form' }, h('label', null, 'name', (() => { const i = h('input', { value: st.name }); i.addEventListener('change', () => { st.name = i.value; }); return i; })()),
        selField('CZ gadget', st, 'cz', [['auto', 'auto: heralded Knill where post-selection would compose incorrectly'], ['ralph', 'Ralph / Hofmann–Takeuchi only (p = 1/9, post-selected)'], ['knill', 'Knill only (p = 2/27, heralded)']]),
        selField('phase grid', st, 'M', [[0, 'exact phases'], [8, '2π/8 (ℤ[ζ8])'], [16, '2π/16'], [32, '2π/32'], [64, '2π/64'], [128, '2π/128']]),
        selField('grid applies to', st, 'rg', [['false', 'logical (DAC) phases only; gadget-internal Knill mesh exact'], ['true', 'all phases incl. Knill mesh (breaks the heralded CZ)']])),
      h('div', { class: 'row' }, h('button', { class: 'primary', onclick: compile }, 'Compile'), h('button', { onclick: simulate }, 'Fock simulate'), h('button', { onclick: send }, 'Send to MINSPM')),
      h('details', null, h('summary', null, 'source & noise budget'),
        h('div', { class: 'form' }, numField('μ (pairs/pulse, multi-photon)', st, 'mu'), numField('HOM visibility V', st, 'V'), numField('η herald', st, 'eta_herald'), numField('η detector', st, 'eta_det'),
          numField('dark counts / gate', st, 'dark'), numField('σ phase', st, 'sigma_phase', { unit: 'rad' }), numField('MZI loss', st, 'loss_db_mzi', { unit: 'dB' }), numField('MC trajectories', st, 'n_traj', { step: 1 }))),
      h('details', null, h('summary', null, 'rates (linked to the SPDC page)'),
        h('div', { class: 'form' }, numField('pair rate', st, 'rate', { unit: 'pairs/s/mW', title: 'SPDC-best metasurface ≈ 3.6e3 pairs/s/mW (results/ln_design)' }), numField('pump / source', st, 'pump', { unit: 'mW' }),
          numField('rep. rate', st, 'frep', { unit: 'Hz' }), numField('multiplexing', st, 'mux', { step: 1 }))));
  }
  async function compile() {
    if (!st.qasm.trim()) { toast('paste or load a QASM program'); return; }
    try { res = await post('/api/qc/compile', body()); sim = null; T.refresh(); } catch (e) { toast(e.message); }
  }
  async function simulate() {
    T.show('sim'); T.body.prepend(h('div', { class: 'note' }, 'simulating (permanents + Monte Carlo)…'));
    try { sim = await post('/api/qc/simulate', body()); } catch (e) { toast(e.message); }
    T.show('sim');
  }
  async function send() {
    try { sendr = await post('/api/qc/minspm/send', body()); toast(`wrote ${sendr.written.length} files to ${sendr.dir}`, 'ok'); await refreshM(); T.show('minspm'); } catch (e) { toast(e.message); }
  }
  async function refreshM() { try { mres = await api('/api/qc/minspm/results'); } catch (e) { toast(e.message); } }

  const netWarn = (el, list) => (list || []).forEach((w) => el.append(h('div', { class: 'card qc-warn' }, h('span', { class: 'badge warn' }, 'warning'), ' ', w)));
  const need = (el) => { if (!res) { el.append(h('div', { class: 'empty' }, 'Load an example or paste OpenQASM 2.0, then Compile.')); return true; } return false; };

  function renderCirc(el) {
    if (need(el)) return;
    (res.warnings || []).forEach((w) => el.append(h('div', { class: 'note' }, '⚠ ' + w)));
    netWarn(el, res.netlist_warnings);
    el.append(h('div', { class: 'cards' }, stat('qubits', res.n), stat('input gates', res.stats_input.gates, `depth ${res.stats_input.depth}`),
      stat('basis gates', `${res.stats_before.gates} → ${res.stats_after.gates}`, 'before → after peephole'), stat('T count', `${res.stats_before.T_count} → ${res.stats_after.T_count}`),
      stat('CZ/CX', res.stats_after.cz_count), stat('equivalence', res.equivalence.equivalent ? 'exact' : 'MISMATCH', `max dev ${fmt.num(Math.max(res.equivalence.sv_dev_after, res.equivalence.unitary_dev || 0), 2)}`)));
    el.append(h('h3', null, 'input circuit'), h('div', { class: 'qc-scroll' }, circuitSVG(res.n, res.input_gates, res.measures)));
    el.append(h('h3', null, 'compiled (after peephole)'), h('div', { class: 'qc-scroll' }, circuitSVG(res.n, res.after, res.measures)));
    const pr = res.probs;
    el.append(h('h3', null, 'output distribution (exact statevector)'),
      h('div', { class: 'qc-bars' }, pr.map((p) => h('div', { class: 'qc-bar', title: `${p.bits}: p = ${p.p.toFixed(6)}, amp = ${p.re.toFixed(4)} ${p.im >= 0 ? '+' : '−'} ${Math.abs(p.im).toFixed(4)}i` },
        h('div', { class: 'fill', style: { height: (100 * p.p).toFixed(1) + '%' } }), h('div', { class: 'k' }, p.bits)))),
      h('div', { class: 'note' }, 'bit strings q(n−1)…q0 (hover a bar for p and the amplitude).'));
  }

  function renderComp(el) {
    if (need(el)) return;
    const e = res.equivalence;
    el.append(h('div', { class: 'row' }, 'compiled ≡ input ', badge(e.equivalent), h('span', { class: 'dim' }, ` statevector dev before ${fmt.num(e.sv_dev_before, 2)}, after ${fmt.num(e.sv_dev_after, 2)}, unitary dev ${e.unitary_dev === null ? 'n/a (n > 7)' : fmt.num(e.unitary_dev, 2)}; ${e.note}`)));
    const dl = (txt, fn) => h('a', { href: URL.createObjectURL(new Blob([txt], { type: 'text/plain' })), download: fn }, 'download');
    el.append(h('div', { class: 'row qc-two', style: { alignItems: 'flex-start' } },
      h('div', null, h('h3', null, 'before peephole ', dl(res.qasm_before, `${res.name}.before.qasm`)), h('pre', { class: 'code' }, res.qasm_before)),
      h('div', null, h('h3', null, 'after peephole ', dl(res.qasm_after, `${res.name}.after.qasm`)), h('pre', { class: 'code' }, res.qasm_after))));
    el.append(h('h3', null, 'peephole log'), res.peephole_log.length ? h('pre', { class: 'code' }, res.peephole_log.join('\n')) : h('div', { class: 'note' }, 'nothing to simplify'));
    el.append(h('div', { class: 'note' }, 'Basis {h, x, z, s, sdg, t, tdg, cz, cx, rz(θ)}; rz at multiples of π/4 is emitted as z/s/sdg/t/tdg; input qubit order kept (no metafd-perm header needed). Rules: inverse pairs cancel, diagonal phases merge (looking back past commuting gates), merges kept only if they do not grow the gate count; commutation-aware ASAP reorder.'));
    el.append(table([{ k: 'g', t: 'gate' }, { k: 'i', t: 'input', num: true }, { k: 'b', t: 'before', num: true }, { k: 'a', t: 'after', num: true }],
      [...new Set([...Object.keys(res.stats_input.counts), ...Object.keys(res.stats_before.counts), ...Object.keys(res.stats_after.counts)])].sort().map((g) => ({ g, i: res.stats_input.counts[g] || 0, b: res.stats_before.counts[g] || 0, a: res.stats_after.counts[g] || 0 }))));
  }

  function renderPhot(el) {
    if (need(el)) return;
    const n = res.netlist;
    netWarn(el, res.netlist_warnings);
    el.append(h('div', { class: 'cards' }, stat('modes', n.modes), stat('photons', n.photons), ...Object.entries(res.component_counts).map(([k, v]) => stat(k, v)),
      stat('p success (ideal)', fmt.num(n.p_success_ideal), Object.entries(res.gadget_kinds || {}).map(([k, v]) => `${v} ${k}`).join(', ') || 'no CZ'),
      stat('post-selection composes', n.postselection_composes ? 'yes' : 'NO', n.postselection_composes ? 'no return paths' : 'see warning')));
    el.append(h('h3', null, 'chip layout (colour = logical gate; labels: θ_k,φ_k grid steps when rounded, η for beam splitters)'), h('div', { class: 'qc-scroll' }, chipSVG(n)));
    el.append(h('h3', null, 'support-preserving phase rounding on 2π/M grids'),
      table([{ k: 'M', t: 'M', num: true }, { k: 'step_deg', t: 'step (°)', num: true }, { k: 'phases', t: 'phases', num: true }, { k: 'clamped', t: 'clamped to ±1 step', num: true },
        { k: 'max_phase_err', t: 'max |Δφ| (rad)', num: true }, { k: 'fidelity', t: 'fidelity', num: true }, { k: 'z8', t: 'ℤ[ζ8]' }],
        res.grid.map((g) => ({ ...g, z8: g.M === 8 ? (g.exact_Z8 ? badge(true, 'exact') : h('span', { class: 'badge warn' }, 'rounded')) : '' }))),
      h('div', { class: 'note' }, 'Rule: a nonzero phase is never rounded to 0. A phase that would round to 0 is clamped to ±2π/M with its sign kept (±2π/8 only on the M = 8 grid). Grids start at the coarsest, 2π/8, and refine; π/4 circuits stay exact in ℤ[ζ8].'));
    el.append(h('h3', null, 'gadgets'), table([{ k: 'gate_index', t: '#', num: true }, { k: 'gate', t: 'gate' }, { k: 'qs', t: 'qubits' }, { k: 'kind', t: 'kind' }, { k: 'rp', t: 'return path' }, { k: 'p_success', t: 'p', num: true }, { k: 'c', t: 'components' }],
      n.gadgets.map((g) => ({ ...g, qs: g.qubits.join(','), c: g.components.join(' '), rp: g.qubits.length === 2 ? (g.return_path ? h('span', { class: 'badge ' + (g.kind === 'ralph' ? 'bad' : 'info') }, g.kind === 'ralph' ? 'yes: does not compose' : 'yes: heralded') : 'no') : '' }))));
    const js = JSON.stringify(n, null, 1);
    el.append(h('details', null, h('summary', null, `netlist ${n.schema} `, h('a', { href: URL.createObjectURL(new Blob([js], { type: 'application/json' })), download: `${res.name}.photonic.json` }, 'download')), h('pre', { class: 'code qc-json' }, js)));
    const ns = JSON.stringify(res.noise_sidecar, null, 1);
    el.append(h('details', null, h('summary', null, `noise sidecar ${res.noise_sidecar.schema} `, h('a', { href: URL.createObjectURL(new Blob([ns], { type: 'application/json' })), download: `${res.name}.noise.json` }, 'download')), h('pre', { class: 'code qc-json' }, ns)));
  }

  function renderSim(el) {
    if (need(el)) return;
    if (!res.fock_available) el.append(h('div', { class: 'note' }, `Exact Fock simulation is limited to ≤ 4 qubits and ≤ 14 photons (this circuit: ${res.n} qubits, ${res.netlist.photons} photons). The logical-level grid fidelity is in the Photonic tab.`));
    if (!sim) { el.append(h('div', { class: 'empty' }, 'Press “Fock simulate”: transfer matrix of the netlist, output amplitudes by permanents, post-selection / heralding, then Monte Carlo over the noise budget.')); return; }
    el.append(h('div', { class: 'cards' }, stat('p success', fmt.num(sim.p_success, 6), `ideal ${fmt.num(sim.p_ideal, 6)}`), stat('p / p_gate^nCZ', fmt.num(sim.p_ratio, 12)),
      stat('fidelity (ideal optics)', fmt.num(sim.fidelity, 12)), stat('photons / modes', `${sim.photons} / ${sim.modes}`),
      stat('noisy fidelity (MC)', fmt.num(sim.noise.fidelity_mean, 4), `95% CI ${fmt.num(sim.noise.fidelity_ci[0], 4)}–${fmt.num(sim.noise.fidelity_ci[1], 4)}, ${sim.noise.n_traj} traj`),
      stat('noisy p success', fmt.num(sim.noise.p_success, 4), fmt.secs(sim.mc_seconds))));
    netWarn(el, sim.netlist_warnings);
    el.append(h('div', { class: 'card' }, sim.verdict));
    el.append(table([{ k: 'bits', t: 'output', mono: true }, { k: 'p', t: 'photonic (post-selected)', num: true }, { k: 'p_ideal', t: 'statevector', num: true }], sim.probs_photonic.filter((x) => x.p > 1e-12 || x.p_ideal > 1e-12)));
    if (sim.noise.factors) el.append(h('h3', null, 'noise factors'), table([{ k: 'k', t: 'factor' }, { k: 'v', t: 'value', num: true }], Object.entries(sim.noise.factors).map(([k, v]) => ({ k, v: typeof v === 'number' ? v : JSON.stringify(v) }))));
  }

  function renderMod(el) {
    if (need(el)) return;
    el.append(h('h3', null, 'modalities (generic, literature-typical numbers; editable)'),
      table([{ k: 'name', t: 'modality' }, { k: 'native', t: 'native gates' }, { k: 'oneq', t: '1q ops', num: true }, { k: 'twoq', t: '2q ops', num: true }, { k: 'swaps', t: 'swaps', num: true },
        { k: 'depth', t: 'depth', num: true }, { k: 'time_us', t: 'time (µs)', num: true }, { k: 'fq', t: 'est. fidelity / p_success' }],
        res.modalities.map((m) => ({ ...m, fq: m.id === 'photonic' ? `p = ${fmt.num(m.p_success)} (${m.photons} photons)` : fmt.num(m.fidelity, 4) }))));
    mparams = mparams || res.modality_params.map((m) => ({ ...m }));
    const keys = [['e1', '1q error'], ['e2', '2q error'], ['ero', 'readout error'], ['t1q_ns', '1q time ns'], ['t2q_ns', '2q time ns'], ['T2_us', 'T2 µs']];
    el.append(h('details', null, h('summary', null, 'edit modality parameters'),
      h('table', null, h('tr', null, h('th', null, 'id'), keys.map(([, t]) => h('th', null, t))),
        mparams.map((m) => h('tr', null, h('td', null, m.id), keys.map(([k]) => h('td', null, numField('', m, k)))))),
      h('button', { onclick: compile }, 'Recompute')));
    const f = res.fusion;
    el.append(h('h3', null, 'fusion-based estimate'), table([{ k: 'scheme', t: 'scheme' }, { k: 'p_fusion', t: 'p fusion', num: true }, { k: 'cluster_nodes', t: 'cluster nodes', num: true },
      { k: 'fusions_expected', t: 'fusions (expected)', num: true }, { k: 'ghz3_states', t: 'GHZ-3 states', num: true }, { k: 'photons_for_ghz3_generation', t: 'photons for GHZ-3 generation', num: true }], f.rows));
    f.notes.forEach((n) => el.append(h('div', { class: 'note' }, n)));
    const cv = res.cv;
    el.append(h('h3', null, 'CV: squeezed-light cluster + GKP'), h('div', { class: 'cards' }, stat('cluster nodes', cv.cluster_nodes, `~${cv.modes_time_domain} squeezed modes`),
      stat('squeezing at inputs', fmt.num(cv.dB_at_inputs) + ' dB', `η_I ${fmt.num(cv.squeeze_inputs.eta_I)} cm²/W, ${cv.squeeze_inputs.P_W} W`),
      stat('reachable (ideal, thermal-limited)', fmt.num(cv.dB_reachable_ideal) + ' dB'), stat('observed ceiling', fmt.num(cv.dB_observed_ceiling) + ' dB', `η_det ${cv.squeeze_inputs.eta_det}`)),
      table([{ k: 'label', t: 'threshold' }, { k: 'dB', t: 'dB', num: true }, { k: 'ri', t: 'ideal' }, { k: 'ro', t: 'observed' }],
        cv.thresholds.map((t) => ({ ...t, ri: badge(t.reachable_ideal, t.reachable_ideal ? 'reachable' : 'no'), ro: badge(t.reachable_observed, t.reachable_observed ? 'reachable' : 'no') }))));
    cv.notes.forEach((n) => el.append(h('div', { class: 'note' }, n)));
    const r = res.rates;
    el.append(h('h3', null, 'event rate from heralded SPDC sources'), h('div', { class: 'cards' }, stat('pairs/s per source', fmt.num(r.pairs_per_s_per_source)), stat('μ per pulse', fmt.num(r.mu_per_pulse)),
      stat('p(heralded single) per pulse', fmt.num(r.p_single_mux)), stat('sources', r.sources), stat('successful events', fmt.num(r.event_rate_Hz) + ' /s', `${fmt.num(r.seconds_per_event)} s per event`)),
      h('div', { class: 'note' }, `rate = f_rep · p_single^N · p_success · η_det^N with ${r.inputs.pairs_per_s_mW} pairs/s/mW × ${r.inputs.pump_mW} mW, f_rep ${fmt.num(r.inputs.f_rep_Hz)} Hz, mux ${r.inputs.mux}.`));
  }

  function renderMinspm(el) {
    el.append(h('div', { class: 'note' }, 'Hand-off to MINSPM: four files per circuit in gui/jobs/minspm/in/ (<name>.before.qasm, <name>.after.qasm, <name>.photonic.json [metafd-photonic/1], <name>.noise.json [metafd-photonic-noise/1]). Results are read back from gui/jobs/minspm/out/.'));
    el.append(h('div', { class: 'row' }, h('button', { class: 'primary', onclick: send }, 'Send to MINSPM'), h('button', { onclick: async () => { await refreshM(); T.show('minspm'); } }, 'Refresh results')));
    if (sendr) el.append(h('div', { class: 'card' }, `wrote ${sendr.written.join(', ')} → ${sendr.dir}`));
    if (!mres) { el.append(h('div', { class: 'empty' }, 'loading results…')); refreshM().then(() => { if (T.current() === 'minspm') T.show('minspm'); }); return; }
    el.append(h('h3', null, `inbox (${mres.inbox ? mres.inbox.length : 0} files)`), h('div', { class: 'mono qc-files' }, (mres.inbox || []).join('  ')));
    el.append(h('h3', null, `results in ${mres.dir}`));
    if (!mres.results.length) { el.append(h('div', { class: 'note' }, 'no result files yet')); return; }
    const groups = {};
    mres.results.forEach((r) => { const m = r.file.match(/^(.*)\.(equiv|gadgets|noise_result|resources|error)\.json$/); const [nm, kind] = m ? [m[1], m[2]] : [r.file, 'other']; (groups[nm] = groups[nm] || {})[kind] = r; });
    Object.keys(groups).sort().forEach((nm) => el.append(minspmCard(nm, groups[nm])));
  }
  function minspmCard(nm, g) {
    const card = h('div', { class: 'card qc-mres' }, h('h3', null, nm));
    const raw = (r) => h('details', null, h('summary', null, `${r.file} (${r.mtime})`), h('pre', { class: 'code qc-json' }, JSON.stringify(r.data, null, 1)));
    if (g.error) card.append(h('div', { class: 'err' }, 'MINSPM job failed: ' + JSON.stringify(g.error.data.error || g.error.data)), raw(g.error));
    const W = g.gadgets && g.gadgets.data && g.gadgets.data.whole_netlist;
    const NR = g.noise_result && g.noise_result.data;
    const composes = !(W && W.postselection_composes === false) && !(NR && NR.per_gadget_model_valid === false);
    if (!composes && W) {
      const ex = W.exact || {};
      card.append(h('div', { class: 'card qc-warn' }, h('span', { class: 'badge bad' }, 'post-selection does not compose'),
        h('div', { class: 'cards', style: { marginTop: '6px' } },
          stat('true acceptance p (whole netlist)', ex.p || fmt.num(W.p_success_postselected, 6), `= ${fmt.num(W.p_success_postselected, 6)}; per-gadget product ${fmt.num(W.p_success_expected, 6)} is NOT the acceptance rate`),
          stat('fidelity of accepted runs', ex.fidelity || fmt.num(W.state_fidelity, 6), `= ${fmt.num(W.state_fidelity, 6)} (each gadget alone is exact: product-of-maps F = ${fmt.num(W.gadget_composed_fidelity, 4)})`),
          NR && NR.whole_netlist_metafd_convention ? stat('noisy F (whole netlist)', fmt.num(NR.whole_netlist_metafd_convention.fidelity_mean, 4), `p ${fmt.num(NR.whole_netlist_metafd_convention.p_success)} with all noise factors`) : null,
          stat('MINSPM agrees with our flag', W.agrees_with_netlist_flag === true ? 'yes' : W.agrees_with_netlist_flag === false ? 'NO' : '–')),
        h('div', { class: 'note' }, 'Why: a post-selected (Ralph / Hofmann–Takeuchi) CZ fails by putting both photons into one qubit\'s rails. If a later two-qubit gadget path connects the same qubits again, it can move a photon back, so the run passes the final one-photon-per-qubit coincidence filter with the wrong state. Acceptance therefore rises above Π p_gadget, and accepted runs have F < 1, although every gadget checked alone is exact. Heralded (Knill) gadgets, which cz_kind = auto puts exactly at these return paths, restore F = 1 and p = Π p_gadget.'),
        W.flag ? h('div', { class: 'dim' }, 'MINSPM: ' + W.flag) : null,
        NR && NR.warning ? h('div', { class: 'dim' }, 'MINSPM noise: ' + NR.warning) : null));
    }
    const e = g.equiv && g.equiv.data;
    if (e) card.append(h('div', { class: 'row' }, 'equivalence before ≡ after ', badge(e.equivalent, e.equivalent ? `yes (${e.arith}${e.exact ? ', exact ℤ[ζ8]' : ''})` : 'NOT equivalent'),
      h('span', { class: 'dim' }, ` global phase ${fmt.num(e.global_phase_over_pi)}π · gates ${e.gates_before} → ${e.gates_after} · T ${e.T_count.before} → ${e.T_count.after} · CZ ${e.cz_count.after} · depth ${e.depth.before} → ${e.depth.after}`),
      ' netlist = after.qasm ', badge(e.netlist_logical_same_as_after)));
    const gd = g.gadgets && g.gadgets.data;
    if (gd) {
      card.append(h('div', { class: 'row' }, 'gadgets ', badge(gd.all_ok, gd.all_ok ? 'all ok (float)' : 'FAIL'), ' exact ', gd.all_exact_ok === null ? h('span', { class: 'badge info' }, 'n/a (outside ℚ(ζ8)(√3))') : badge(gd.all_exact_ok, gd.all_exact_ok ? 'all exact' : 'not exact')),
        table([{ k: 'gadget', t: '#', num: true }, { k: 'gate', t: 'gate' }, { k: 'q', t: 'qubits' }, { k: 'kind', t: 'kind' }, { k: 'p_found', t: 'p found', num: true, d: 12 }, { k: 'p_expected_exact', t: 'p expected' },
          { k: 'max_dev', t: 'max dev', num: true }, { k: 'okb', t: 'ok' }, { k: 'exb', t: 'exact' }],
          gd.gadgets.map((x) => ({ ...x, q: (x.qubits || []).join(','), okb: badge(x.ok), exb: x.exact_ok === null ? '–' : badge(x.exact_ok) }))));
      const w = gd.whole_netlist;
      if (w) card.append(h('div', { class: 'row' }, 'whole netlist: post-selected F ', badge(w.state_fidelity > 1 - 1e-9, fmt.num(w.state_fidelity, 6)),
        h('span', { class: 'dim' }, ` p = ${w.exact && w.exact.p ? w.exact.p + ' = ' : ''}${fmt.num(w.p_success_postselected, 6)} (Π p_gadget ${fmt.num(w.p_success_expected, 6)})${w.exact && w.exact.fidelity ? ', F = ' + w.exact.fidelity + ' exact' : ''}, product of gadget maps F = ${fmt.num(w.gadget_composed_fidelity, 6)}, TV ${fmt.num(w.tv_distance, 2)}`),
        w.postselection_composes === undefined ? null : h('span', null, ' composes ', badge(w.postselection_composes !== false, w.postselection_composes === false ? 'no' : 'yes'))));
    }
    const nr = g.noise_result && g.noise_result.data;
    if (nr) {
      const wm = nr.whole_netlist_metafd_convention;
      card.append(h('div', { class: 'cards' }, wm ? stat('noisy F, whole netlist (MetaFD model)', fmt.num(wm.fidelity_mean, 4), `CI ${fmt.num(wm.fidelity_ci[0], 4)}–${fmt.num(wm.fidelity_ci[1], 4)} · p ${fmt.num(wm.p_success)}`) : null,
        stat(nr.per_gadget_model_valid === false ? 'per-gadget F (NOT valid here)' : 'noisy F (MINSPM per-gadget model)', fmt.num(nr.fidelity_mean, 5), `95% CI ${fmt.num(nr.fidelity_ci[0], 5)}–${fmt.num(nr.fidelity_ci[1], 5)} · ${nr.n_traj} traj`),
        stat(nr.per_gadget_model_valid === false ? 'per-gadget p (NOT valid here)' : 'p success (all factors)', fmt.num(nr.p_success), `circuit only ${fmt.num(nr.p_success_circuit_only)}`), stat('global factor', fmt.num(nr.p_success_global_factor), 'η_det^N η_herald^N coupler'),
        stat('F without multi-pair', fmt.num(nr.fidelity_mean_no_multipair, 5))));
      const bud = nr.budget_one_factor_at_a_time || {};
      card.append(table([{ k: 'k', t: 'one factor at a time' }, { k: 'f', t: 'fidelity', num: true }, { k: 'p', t: 'p success', num: true }],
        Object.entries(bud).map(([k, v]) => ({ k, f: v.fidelity_mean, p: v.p_success }))));
      card.append(h('details', null, h('summary', null, 'MINSPM noise model'), h('ul', null, (nr.model_notes || []).map((x) => h('li', null, x)))));
    }
    const rs = g.resources && g.resources.data;
    if (rs) card.append(h('div', { class: 'note' }, `resources: ${rs.qubits} qubits, ${rs.modes} modes, ${rs.photons} photons / ${rs.sources} sources, MZI ${rs.mzi}, PS ${rs.phase_shifters}, BS ${rs.beam_splitters}, detectors ${rs.detectors} (${Object.entries(rs.detectors_by_role || {}).map(([k, v]) => `${v} ${k}`).join(', ')}), CZ ${Object.entries(rs.cz_gadgets_by_scheme || {}).map(([k, v]) => `${v} ${k}`).join(', ') || '0'}, insertion loss ${fmt.num(rs.insertion_loss_db_total)} dB (+ coupler ${rs.coupler_db} dB/facet), ${composes ? `p ideal ${fmt.num(rs.p_success_ideal)}, with noise ${fmt.num(rs.p_success_with_noise_model)}` : `Π p_gadget ${fmt.num(rs.p_success_ideal)} (not the acceptance rate here, see above)`}`));
    card.append(h('details', null, h('summary', null, 'raw files'), Object.values(g).map(raw)));
    return card;
  }

  api('/api/qc/examples').then((r) => {
    examples = r.examples; const b = examples.find((e) => e.name === 'bell') || examples[0];
    if (b && !st.qasm) { st.qasm = b.qasm; st.name = b.name; st.ex = b.name; }
    renderLeft(); compile();
  }).catch((e) => { toast(e.message); renderLeft(); });
  renderLeft();
  T.show('circ');
  return { show(p = {}) { if (p.tab === 'minspm') { refreshM().then(() => T.show('minspm')); } else if (p.tab) T.show(p.tab); } };
}
