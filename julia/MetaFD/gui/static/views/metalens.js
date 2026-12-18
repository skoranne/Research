// Metalens designer: meta-atom phase library at the FF and the SH (in-process RCWA, local periodic approximation),
// hyperbolic layout at the chosen harmonic, angular-spectrum focal prediction, full-wave verification job.
import { post, h, clear, toast, store, fmt, numField, selField, go } from '../app.js';
import { lineplot, heatmap, colorbar } from '../plot.js';

export function create(root) {
  const o = { P_um: 0.4, H_um: 0.6, material: 'LiNbO3', geometry: 'ridges', D_um: 20, f_um: 10, harmonic: 'SH', nw: 41 };
  const left = h('div', { class: 'left', style: { width: '300px' } });
  const out = h('div', { class: 'tabbody col' });
  root.append(h('div', { class: 'split' }, left, h('div', { class: 'right' }, out)));
  let res = null, busy = false;

  function fromStructure() {
    const s = store.structure; const L = s?.pattern?.lens || {};
    if (L.P_um) o.P_um = L.P_um; if (L.H_um) o.H_um = L.H_um; if (L.D_um) o.D_um = L.D_um; if (L.f_um) o.f_um = L.f_um;
    if (L.harmonic) o.harmonic = L.harmonic; if (L.geometry) o.geometry = L.geometry; if (L.material) o.material = L.material;
  }

  function controls() {
    const s = store.structure;
    clear(left).append(h('h2', null, 'Metalens designer'),
      h('div', { class: 'note' }, `FF λ = ${s?.source?.lambda_um} µm (from the structure), substrate ${JSON.stringify(s?.substrate)}, superstrate ${JSON.stringify(s?.superstrate)}. Lit from the substrate, focus in the superstrate.`),
      h('h3', null, 'Meta-atom'),
      h('div', { class: 'form' },
        numField('pitch P', o, 'P_um', { unit: 'µm' }), numField('height H', o, 'H_um', { unit: 'µm' }),
        selField('material', o, 'material', ['LiNbO3', 'TiO2', 'SiN', 'Si']),
        selField('geometry', o, 'geometry', [['ridges', 'ridges (1D, = 2D FDTD)'], ['pillars', 'square pillars (2D)']]),
        numField('widths sampled', o, 'nw', { step: 1 })),
      h('h3', null, 'Lens'),
      h('div', { class: 'form' }, numField('aperture D', o, 'D_um', { unit: 'µm' }), numField('focal f', o, 'f_um', { unit: 'µm' }),
        selField('phase imposed on', o, 'harmonic', [['SH', 'SH (nonlinear lens)'], ['FF', 'FF (linear lens)']])),
      h('div', { class: 'row' }, h('button', { class: 'primary', onclick: design }, 'Design lens'),
        h('button', { onclick: apply, title: 'store P, H, D, f, widths in structure.pattern.lens' }, 'Apply to structure'),
        h('button', { onclick: verify, title: 'POST /api/jobs solver metafd_lens2d' }, 'Verify full-wave (job)')),
      h('div', { class: 'note' }, 'SH lens: each meta-atom radiates SH ∝ C(w) E0² under uniform FF illumination; the hyperbolic phase is imposed on arg C(w) at λ_SH = λ/2. C(w) is the reciprocity SH amplitude (validated route) of the periodic meta-atom.'),
      h('div', { class: 'wv-warn' }, 'Prediction = local periodic approximation + 1D angular spectrum (no inter-atom coupling, cylindrical lens). Confirm with the full-wave job.'));
  }

  async function design() {
    if (busy) return; busy = true;
    clear(out).append(h('div', { class: 'note' }, h('span', { class: 'badge info' }, 'computing'), ` phase library (${o.nw} widths, RCWA at FF${o.material === 'LiNbO3' ? ' + SH reciprocity' : ''}) and focal field…`));
    const t = performance.now();
    try {
      res = await post('/api/metalens/design', { structure: store.structure, ...o });
      render((performance.now() - t) / 1000);
    } catch (e) { clear(out).append(h('div', { class: 'err' }, e.message)); toast(e.message); }
    busy = false;
  }

  const stat = (k, v, sub) => h('div', { class: 'card stat' }, h('div', { class: 'k' }, k), h('div', { class: 'v' }, v), sub ? h('div', { class: 's' }, sub) : null);
  function render(rt) {
    const r = res, L = r.library, m = r.metrics;
    const sh = r.harmonic === 'SH';
    clear(out).append(
      h('div', { class: 'note' }, h('span', { class: 'badge ok' }, 'done'), ` ${fmt.num(rt)} s (library ${L.cached ? 'cached' : 'computed'}; ${r.n_atoms} atoms at λ_design = ${fmt.num(r.lambda_design_um, 4)} µm)`),
      h('div', { class: 'cards' },
        stat('focal distance', fmt.num(m.focal_um, 4) + ' µm', `design ${r.f_um} µm (${fmt.num(m.focal_shift_pct, 2)}%)`),
        stat('FWHM', fmt.num(m.fwhm_um, 3) + ' µm', `diffraction limit ${fmt.num(m.fwhm_dl_um, 3)} µm (ratio ${fmt.num(m.fwhm_ratio, 3)})`),
        stat('NA', fmt.num(m.NA, 3), `D = ${fmt.num(r.D_um, 4)} µm`),
        stat('focusing eff.', fmt.num(100 * m.eff_focus, 3) + ' %', 'power in ±1.5 FWHM / exit power'),
        stat('phase error', fmt.num(r.phase_err_rms_rad, 3) + ' rad', 'rms, achieved − target'),
        stat(sh ? 'SH phase coverage' : 'FF phase coverage', fmt.num((sh ? L.sh : L.ff).coverage_rad / Math.PI, 3) + ' π', sh ? 'arg C(w) over the width range' : 'arg t(w)')),
      h('h3', null, 'Phase library (RCWA of the periodic meta-atom)'),
      h('div', { class: 'ml-grid' },
        lineplot({ series: [{ name: 'arg t (FF)', x: L.w, y: L.ff.phase.map((v) => v / Math.PI) }, L.nonlinear ? { name: 'arg C (SH)', x: L.w, y: L.sh.phase.map((v) => v / Math.PI), color: '#ff6b6b' } : null].filter(Boolean),
          xlabel: 'width w (µm)', ylabel: 'phase (π rad, unwrapped)', width: 520, height: 260, legend: true }),
        lineplot({ series: [{ name: '|t| (FF)', x: L.w, y: L.ff.amp }, { name: 'T0 (FF power, order 0)', x: L.w, y: L.ff.T0, dash: '4 3' }, L.nonlinear ? { name: '|C|/max (SH)', x: L.w, y: L.sh.amp, color: '#ff6b6b' } : null].filter(Boolean),
          xlabel: 'width w (µm)', ylabel: 'amplitude', width: 520, height: 260, legend: true })),
      h('h3', null, `Layout and phase at ${sh ? 'the SH' : 'the FF'}`),
      h('div', { class: 'ml-grid' },
        lineplot({ series: [{ name: 'target', x: r.x_um, y: r.target_phase.map((v) => wrap(v) / Math.PI), points: true, color: '#8b95a5' }, { name: 'achieved', x: r.x_um, y: r.achieved_phase.map((v, i) => wrap(v - r.achieved_phase[(r.n_atoms / 2) | 0] + r.target_phase[(r.n_atoms / 2) | 0]) / Math.PI), points: true, color: '#f0b429' }],
          xlabel: 'x (µm)', ylabel: 'phase mod 2π (π rad)', width: 520, height: 240, legend: true, yrange: [-1.05, 1.05] }),
        lineplot({ series: [{ name: 'width', x: r.x_um, y: r.widths_um, points: true, color: '#b48cff' }], xlabel: 'x (µm)', ylabel: 'pillar width (µm)', width: 520, height: 240, yrange: [0, o.P_um] })));
    // focal map
    const mp = r.map;
    const W = 700, Hh = Math.round(Math.min(520, W * (mp.z[1] - mp.z[0]) / (mp.x[1] - mp.x[0])));
    const cv = h('canvas', { class: 'ml-map', width: W, height: Hh, style: { maxWidth: W + 'px' } });
    out.append(h('h3', null, '|E|² above the lens ', h('span', { class: 'ml-nocase' }, `(angular spectrum at λ = ${fmt.num(r.lambda_design_um, 4)} µm; lens at the bottom, z up)`)),
      h('div', { class: 'row', style: { alignItems: 'flex-start' } }, h('div', { class: 'col' }, cv, colorbar('inferno', 0, 1, { width: 200, label: `|E|²/max · x ${fmt.num(mp.x[0], 3)} … ${fmt.num(mp.x[1], 3)} µm, z ${fmt.num(mp.z[0], 3)} … ${fmt.num(mp.z[1], 3)} µm` })),
        h('div', { class: 'col' },
          lineplot({ series: [{ name: 'axial', x: r.axial.z, y: r.axial.I }], xlabel: 'z (µm)', ylabel: '|E(0,z)|² (norm.)', width: 440, height: 220, vlines: [{ x: r.f_um, color: '#8b95a5' }, { x: m.focal_um, color: '#ff6b6b' }] }),
          lineplot({ series: [{ name: 'focal line', x: r.focal_line.x, y: r.focal_line.I }], xlabel: 'x (µm)', ylabel: '|E(x,z_f)|² (norm.)', width: 440, height: 220, xrange: [-4 * m.fwhm_um, 4 * m.fwhm_um], hlines: [{ y: 0.5 }] }))),
      (r.notes || []).map((n) => h('div', { class: 'note' }, n)));
    heatmap(cv, { nx: mp.nx, ny: mp.nz, data: mp.I, cmap: 'inferno', lo: 0, hi: 1 });
  }
  const wrap = (v) => Math.atan2(Math.sin(v), Math.cos(v));

  function lensDoc() {
    const s = JSON.parse(JSON.stringify(store.structure));
    s.pattern.lens = Object.assign(s.pattern.lens || {}, { D_um: o.D_um, f_um: o.f_um, harmonic: o.harmonic, P_um: o.P_um, H_um: o.H_um, geometry: o.geometry, material: o.material, widths_um: res ? res.widths_um : [] });
    return s;
  }
  function apply() {
    if (!res) { toast('design the lens first', 'warning'); return; }
    const s = lensDoc();
    s.pattern.type = 'metalens'; s.pattern.period_um = [o.P_um, o.P_um]; s.pattern.etch_um = o.H_um;
    const L = s.layers.find((x) => x.patterned) || s.layers[0];
    if (L) { L.thickness_um = o.H_um; L.material = o.material; L.patterned = true; L.nonlinear = o.material === 'LiNbO3'; }
    store.set(s, 'metalens'); toast(`lens (${res.widths_um.length} widths) stored in the structure`, 'success');
  }
  async function verify() {
    if (!res) { toast('design the lens first', 'warning'); return; }
    try {
      const j = await post('/api/jobs', { solver: 'metafd_lens2d', node: 'local', structure: lensDoc(),
        params: { lambda_um: res.lambda_design_um, lambda_ff_um: store.structure.source.lambda_um, harmonic: o.harmonic, P_um: o.P_um, H_um: o.H_um, D_um: res.D_um, f_um: o.f_um,
          widths_um: res.widths_um, x_um: res.x_um, material: o.material, geometry: o.geometry, predicted: res.metrics } });
      toast(`job ${j.jobs[0].id} started`, 'success'); go('jobs', { id: j.jobs[0].id });
    } catch (e) { toast('full-wave job: ' + e.message); }
  }

  return { show() { fromStructure(); controls(); if (!res) design(); } };
}
