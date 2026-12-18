// Wave & SHG: fundamental and second-harmonic fields of the current structure (in-process RCWA on the server,
// POST /api/wave/compute), animated as Re[E e^{-iωt}] and Re[E_SH e^{-2iωt}], with metrics and a resonance-resolving λ sweep.
import { post, h, clear, toast, store, fmt, numField, selField } from '../app.js';
import { lineplot, cmap, colorbar, table } from '../plot.js';

export function create(root) {
  const opt = { comp: 'Ey', mode: 'both', log: false, speed: 1, playing: true, nper: 2, M: '' };
  const sw = { lo: '', hi: '', n: 61 };
  const left = h('div', { class: 'left', style: { width: '290px' } });
  const right = h('div', { class: 'tabbody col' });
  root.append(h('div', { class: 'split' }, left, h('div', { class: 'right' }, right)));
  const cards = h('div', { class: 'cards wv-cards' });
  const ffBox = h('div', { class: 'wv-map' }), shBox = h('div', { class: 'wv-map' });
  const maps = h('div', { class: 'wv-maps' }, ffBox, shBox);
  const notes = h('div', { class: 'col', style: { gap: '2px' } });
  const chan = h('div');
  const spec = h('div', { class: 'col' });
  const status = h('div', { class: 'note' });
  right.append(status, cards, maps, notes, h('h3', null, 'SH channels (propagating orders, by reciprocity)'), chan, h('h3', null, 'λ sweep'), spec);
  const ffC = h('canvas'), shC = h('canvas');
  let data = null, t0 = performance.now(), raf = null, busy = false, lastKey = '';

  function controls() {
    clear(left).append(
      h('h2', null, 'Wave & SHG'),
      h('div', { class: 'note' }, 'In-process RCWA of the current structure (edit it on the Structure page). FF field exact; η_SHG by the validated reciprocity route.'),
      h('div', { class: 'row' }, h('button', { class: 'primary', onclick: () => compute(true) }, 'Compute'), h('button', { onclick: () => { opt.playing = !opt.playing; controls(); } }, opt.playing ? 'Pause' : 'Play')),
      h('div', { class: 'form' },
        selField('component', opt, 'comp', [['Ex', 'Re Ex'], ['Ey', 'Re Ey'], ['Ez', 'Re Ez'], ['I', '|E|² (time avg.)']], { onchange: draw }),
        selField('show', opt, 'mode', [['both', 'FF and SH'], ['ff', 'FF only'], ['sh', 'SH only']], { onchange: layout }),
        numField('speed', opt, 'speed', { step: 0.25 }),
        numField('periods', opt, 'nper', { step: 1, min: 1, max: 6, onchange: () => compute(true) }),
        h('label', { title: 'Fourier orders −M..M; empty = default (15 for 1D, 3 for 2D)' }, 'RCWA M', (() => { const i = h('input', { type: 'number', step: 1, value: opt.M, placeholder: 'default' }); i.addEventListener('change', () => { opt.M = i.value; compute(true); }); return i; })()),
        h('label', { class: 'row' }, (() => { const c = h('input', { type: 'checkbox', checked: opt.log }); c.addEventListener('change', () => { opt.log = c.checked; draw(); }); return c; })(), 'log scale')),
      h('h3', null, 'λ sweep (R, T, η)'),
      h('div', { class: 'form' }, numField('from', sw, 'lo', { unit: 'µm' }), numField('to', sw, 'hi', { unit: 'µm' }), numField('coarse pts', sw, 'n', { step: 1 })),
      h('div', { class: 'row' }, h('button', { onclick: sweep }, 'Run λ sweep')),
      h('div', { class: 'note' }, 'The sweep zooms on the η peak until its FWHM holds ≥ 8 points (resolves quasi-BICs with Q ~ 10⁴).'));
  }

  function layout() {
    ffBox.style.display = opt.mode === 'sh' ? 'none' : ''; shBox.style.display = opt.mode === 'ff' ? 'none' : '';
    maps.style.gridTemplateColumns = opt.mode === 'both' ? '' : '1fr';
    draw();
  }

  async function compute(force) {
    const s = store.structure; if (!s) return;
    const key = JSON.stringify([s, opt.nper, opt.M]);
    if (!force && key === lastKey && data) return;
    if (busy) return; busy = true;
    clear(status).append(h('span', { class: 'badge info' }, 'computing…'), ' RCWA FF field, SHG channels and the film reference');
    const t = performance.now();
    try {
      const body = { structure: s, nper: Number(opt.nper) || 2 };
      if (opt.M !== '' && opt.M !== undefined) body.M = Number(opt.M);
      data = await post('/api/wave/compute', body);
      lastKey = key;
      clear(status).append(h('span', { class: 'badge ok' }, data.cached ? 'cached' : 'computed'), ` server ${fmt.num(data.timing_s)} s, round trip ${fmt.num((performance.now() - t) / 1000)} s · ${s.name || ''}`);
      render();
    } catch (e) { clear(status).append(h('span', { class: 'badge bad' }, 'failed'), ' ' + e.message); toast(e.message); }
    busy = false;
  }

  const stat = (k, v, sub) => h('div', { class: 'card stat' }, h('div', { class: 'k' }, k), h('div', { class: 'v' }, v), sub ? h('div', { class: 's' }, sub) : null);
  function render() {
    const m = data.metrics;
    clear(cards).append(
      stat('R', fmt.num(m.R, 4), 'FF reflectance'), stat('T', fmt.num(m.T, 4), 'FF transmittance'), stat('A', fmt.num(m.A, 3), m.A > 1e-3 ? 'absorbed (loss Q)' : 'absorbed'),
      stat('η_SHG / I', fmt.num(m.eta_shg_cm2_W, 4) + ' cm²/W', `top ${fmt.num(m.eta_shg_top_cm2_W, 3)} · bottom ${fmt.num(m.eta_shg_bottom_cm2_W, 3)}`),
      stat('P_SH / P_FF', fmt.num(m.conversion, 3), `at I = ${fmt.num(m.I_W_cm2)} W/cm² (undepleted)`),
      stat('enhancement', m.enhancement ? fmt.num(m.enhancement, 3) + '×' : '–', `vs unpatterned film ${fmt.num(m.eta_film_cm2_W, 3)} cm²/W`),
      stat('|E0|', fmt.num(m.E0_V_m, 3) + ' V/m', `λ = ${m.lambda_um} µm, M = ${m.M} (${m.orders} orders, ${m.dim}D)`));
    clear(notes).append((data.notes || []).map((n) => h('div', { class: /approximate|omitted|ignored|approximation/.test(n) ? 'wv-warn' : 'note' }, n)));
    clear(chan).append(table([{ k: 'side', t: 'side' }, { k: 'G', t: 'order' }, { k: 'pol', t: 'pol' }, { k: 'angle_deg', t: 'angle (°)', num: true, d: 3 },
      { k: 'eta_cm2_W', t: 'η/I (cm²/W)', num: true }, { k: 'share', t: 'share', num: true, d: 3 }, { k: 'conv', t: 'P_SH/P_FF at I', num: true }, { k: 'amp_m_V', t: '|C| (m/V)', num: true }],
    data.channels.map((c) => ({ ...c, G: `(${c.G[0]}, ${c.G[1]})`, share: c.eta_cm2_W / m.eta_shg_cm2_W }))));
    setupCanvases(); layout();
    if (!raf) loop();
  }

  function setupCanvases() {
    const g = data.grid;
    const ar = (g.z[1] - g.z[0]) / (g.x[1] - g.x[0]);
    [[ffBox, ffC, 'FF  Re[E(x,z) e^{−iωt}]  (exact RCWA)'], [shBox, shC, 'SH  Re[E(x,z) e^{−2iωt}]']].forEach(([box, cv, title]) => {
      clear(box).append(h('div', { class: 'wv-title' }, h('span', null, title), h('span', { class: 'dim', 'data-cb': '1' })), cv);
      cv.width = 640; cv.height = Math.max(160, Math.min(900, Math.round(640 * ar)));
    });
    shBox.append(h('div', { class: 'wv-warn' }, 'Approximate SH picture: outside = radiated propagating SH plane waves (exact reciprocity amplitudes; evanescent near field omitted); inside the χ2 regions = nonlinear source P_NL(2ω)/ε0 (own colour scale), not the SH field.'));
  }

  function loop() {
    raf = requestAnimationFrame(loop);
    if (!root.offsetParent || !data) return;
    if (opt.playing || opt.comp === 'I') draw();
  }

  const off = document.createElement('canvas');
  function paint(cv, which, phaseMul) {
    const g = data.grid, nx = g.nx, nz = g.nz, F = data[which];
    const t = (performance.now() - t0) / 1000 * (Number(opt.speed) || 0);
    const wt = opt.playing ? 2 * Math.PI * 0.5 * t * phaseMul : 0;
    const c = Math.cos(wt), s = Math.sin(wt);
    const comps = opt.comp === 'I' ? ['Ex', 'Ey', 'Ez'] : [opt.comp];
    const n = nx * nz, val = new Float32Array(n);
    for (const k of comps) { const re = F[k].re, im = F[k].im; for (let p = 0; p < n; p++) val[p] += opt.comp === 'I' ? re[p] * re[p] + im[p] * im[p] : re[p] * c + im[p] * s; }
    // scale per region (SH: radiated field and source region separately)
    const reg = which === 'sh' ? data.region : null;
    const amax = [0, 0];
    for (let p = 0; p < n; p++) {
      const r = reg ? (reg[p] === 1 ? 1 : 0) : 0; if (reg && reg[p] === 2) continue;
      const re = comps.reduce((a, k) => a + (opt.comp === 'I' ? F[k].re[p] ** 2 + F[k].im[p] ** 2 : Math.hypot(F[k].re[p], F[k].im[p])), 0);
      if (re > amax[r]) amax[r] = re;
    }
    off.width = nx; off.height = nz;
    const ctx = off.getContext('2d'), img = ctx.createImageData(nx, nz);
    const sym = opt.comp !== 'I';
    for (let p = 0; p < n; p++) {
      let rgb;
      if (reg && reg[p] === 2) rgb = [22, 26, 32];
      else {
        const A = amax[reg && reg[p] === 1 ? 1 : 0] || 1;
        let v = val[p] / A;
        if (opt.log) v = sym ? Math.sign(v) * Math.max(0, 1 + Math.log10(Math.abs(v) + 1e-12) / 3) : Math.max(0, 1 + Math.log10(v + 1e-12) / 4);
        rgb = sym ? cmap('rdbu', 0.5 + 0.5 * v) : cmap(reg && reg[p] === 1 ? 'viridis' : 'inferno', v);
      }
      img.data[4 * p] = rgb[0]; img.data[4 * p + 1] = rgb[1]; img.data[4 * p + 2] = rgb[2]; img.data[4 * p + 3] = 255;
    }
    ctx.putImageData(img, 0, 0);
    const cx = cv.getContext('2d'); cx.imageSmoothingEnabled = true;
    cx.clearRect(0, 0, cv.width, cv.height); cx.drawImage(off, 0, 0, cv.width, cv.height);
    outline(cx, cv);
    return amax;
  }

  function outline(cx, cv) {
    const g = data.grid;
    const X = (x) => (x - g.x[0]) / (g.x[1] - g.x[0]) * cv.width, Z = (z) => (z - g.z[0]) / (g.z[1] - g.z[0]) * cv.height;
    cx.lineWidth = 1;
    data.outline.forEach((o) => {
      cx.strokeStyle = o.kind === 'block' ? (o.nl ? 'rgba(220,200,255,.95)' : 'rgba(255,255,255,.8)') : 'rgba(255,255,255,.55)';
      if (o.kind === 'layer') { cx.beginPath(); cx.moveTo(0, Z(o.z1)); cx.lineTo(cv.width, Z(o.z1)); cx.moveTo(0, Z(o.z2)); cx.lineTo(cv.width, Z(o.z2)); cx.stroke(); }
      else cx.strokeRect(X(o.x1), Z(o.z1), X(o.x2) - X(o.x1), Z(o.z2) - Z(o.z1));
    });
    cx.fillStyle = 'rgba(230,235,245,.85)'; cx.font = '11px ui-monospace, Menlo, monospace';
    cx.fillText(`x: 0 – ${fmt.num(g.x[1], 3)} µm (${g.nper} periods)`, 6, cv.height - 6);
    cx.fillText(`z: ${fmt.num(g.z[0], 3)} … ${fmt.num(g.z[1], 3)} µm (depth ↓)`, 6, 13);
  }

  let cbTick = 0;
  function draw() {
    if (!data) return;
    let a1, a2;
    if (opt.mode !== 'sh') a1 = paint(ffC, 'ff', 1);
    if (opt.mode !== 'ff') a2 = paint(shC, 'sh', 2);
    if ((cbTick++ % 30) === 0) {
      const unit = opt.comp === 'I' ? '(V/m)²' : 'V/m';
      const sym = opt.comp !== 'I';
      const cb1 = ffBox.querySelector('[data-cb]'), cb2 = shBox.querySelector('[data-cb]');
      if (cb1 && a1) clear(cb1).append(colorbar(sym ? 'rdbu' : 'inferno', sym ? -a1[0] : 0, a1[0], { width: 110, label: unit + (opt.log ? ' (log)' : '') }));
      if (cb2 && a2) clear(cb2).append(h('span', { class: 'row', style: { gap: '8px' } },
        colorbar(sym ? 'rdbu' : 'inferno', sym ? -a2[0] : 0, a2[0], { width: 80, label: 'SH ' + unit }),
        colorbar(sym ? 'rdbu' : 'viridis', sym ? -a2[1] : 0, a2[1], { width: 80, label: 'P_NL/ε0 ' + unit })));
    }
  }

  async function sweep() {
    const s = store.structure; if (!s) return;
    const lam = Number(s.source.lambda_um);
    const lo = sw.lo === '' ? lam - 0.03 : Number(sw.lo), hi = sw.hi === '' ? lam + 0.03 : Number(sw.hi);
    clear(spec).append(h('div', { class: 'note' }, h('span', { class: 'badge info' }, 'running'), ` λ sweep ${lo}–${hi} µm with peak refinement…`));
    const t = performance.now();
    try {
      const body = { structure: s, lo, hi, n: Number(sw.n) || 61 };
      if (opt.M !== '') body.M = Number(opt.M);
      const r = await post('/api/wave/spectrum', body);
      const m = r.metrics;
      clear(spec).append(
        h('div', { class: 'row' }, h('span', { class: 'badge ok' }, `${m.points} points, ${fmt.num(r.timing_s)} s server, ${fmt.num((performance.now() - t) / 1000)} s total`),
          h('span', null, `λ_res = ${fmt.num(m.lambda_res_um, 6)} µm · η_peak = ${fmt.num(m.eta_peak_cm2_W, 4)} cm²/W · FWHM(η) = ${fmt.num(m.fwhm_eta_nm, 3)} nm · Q = ${m.Q ? fmt.num(m.Q, 4) : '–'}`),
          m.peak_at_edge ? h('span', { class: 'badge warn' }, 'peak at the window edge: widen the range') : null,
          h('button', { class: 'small', onclick: () => { const s2 = JSON.parse(JSON.stringify(store.structure)); s2.source.lambda_um = Number(m.lambda_res_um.toFixed(6)); store.set(s2, 'wave'); compute(true); } }, 'Set source λ to resonance')),
        h('div', { class: 'row', style: { alignItems: 'flex-start' } },
          lineplot({ series: [{ name: 'R', x: r.x, y: r.series.R }, { name: 'T', x: r.x, y: r.series.T }], xlabel: 'λ (µm)', ylabel: 'R, T', width: 520, height: 260, yrange: [0, 1], vlines: [{ x: lam, label: 'source' }] }),
          lineplot({ series: [{ name: 'η all channels', x: r.x, y: r.series.eta_shg_cm2_W }, { name: 'η top, order 0', x: r.x, y: r.series.eta_shg_top0_cm2_W, dash: '4 3' }], xlabel: 'λ (µm)', ylabel: 'η_SHG / I (cm²/W)', logy: true, width: 520, height: 260, vlines: [{ x: m.lambda_res_um, color: '#ff6b6b' }] })),
        (r.notes || []).map((n) => h('div', { class: 'note' }, n)));
    } catch (e) { clear(spec).append(h('div', { class: 'err' }, e.message)); }
  }

  store.on((s, from) => { if (root.offsetParent && from !== 'wave') compute(false); });
  return {
    show() { controls(); compute(false); },
    context() { const m = data && data.metrics; return m ? h('span', null, `${store.structure?.name || ''} · `, h('b', null, `η/I = ${fmt.num(m.eta_shg_cm2_W, 3)} cm²/W`), ` · R ${fmt.num(m.R, 3)} T ${fmt.num(m.T, 3)}`) : null; },
  };
}
