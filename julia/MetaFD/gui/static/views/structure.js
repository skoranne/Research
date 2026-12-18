// Structure builder: editable structure document (gui/SCHEMA.md), three.js view of a few unit cells with the incident FF
// wave and the outgoing SH, and the x–z cross-section of the RCWA model the server converts it to (POST /api/design/rcwa).
import { api, post, h, clear, toast, store, numField, selField, fmt } from '../app.js';
import * as THREE from '../vendor/three/three.module.min.js';
import { OrbitControls } from '../vendor/three/OrbitControls.js';

const MATS = ['air', 'SiO2', 'LiNbO3', 'Si', 'SiN', 'TiO2', 'Au', 'ITO'];
export const MAT_COLOR = { air: '#9aa4b2', SiO2: '#5aa9ff', LiNbO3: '#b48cff', Si: '#8b95a5', SiN: '#3ecf8e', TiO2: '#f0b429', Au: '#ffcc33', ITO: '#4dd0e1' };
export const matName = (m) => (m && typeof m === 'object') ? (m.n !== undefined ? `n=${m.n}` : 'ε const') : String(m);
export const matColor = (m) => MAT_COLOR[matName(m)] || '#f06292';
const PTYPES = ['none', 'grating', 'dimer_grating', 'pillar_array', 'nanodisk_array', 'metalens', 'sheet'];
const clone = (o) => JSON.parse(JSON.stringify(o));

function base(name) {
  return {
    schema: 'metafd-structure/1', name,
    source: { lambda_um: 1.55, pol: 'y', theta_deg: 0, phi_deg: 0, side: 'top', intensity_W_cm2: 1e6, kind: 'cw' },
    superstrate: 'air', substrate: 'SiO2',
    layers: [{ name: 'LN film', material: 'LiNbO3', thickness_um: 0.3, patterned: true, nonlinear: true }],
    pattern: { type: 'dimer_grating', period_um: [0.91659, 0.91659], etch_um: 0.3, fill: 0.7, alpha: 0.15, shape: 'circle', w_um: 0.4, d_um: 0.4, rot_deg: 0,
      lens: { D_um: 20, f_um: 10, widths_um: [], harmonic: 'SH', P_um: 0.4, H_um: 0.6, geometry: 'ridges', material: 'LiNbO3' } },
    sheets: [], crystal: { c_axis: 'y', d33_pm_V: 25.2, d31_pm_V: 4.4, d22_pm_V: 2.1 }, loss_Q: 2000,
  };
}
export const PRESETS = {
  'Recommended dimer quasi-BIC (α=0.15, Λ=0.91659)': () => base('LN dimer quasi-BIC (recommended SHG / SPDC design)'),
  'SPDC-best dimer (α=0.10, Λ=0.91246)': () => { const s = base('LN dimer α=0.10 (SPDC best)'); s.pattern.alpha = 0.10; s.pattern.period_um = [0.91246, 0.91246]; return s; },
  'Square LN pillars (t=0.6, Λ=0.92, w=0.828)': () => { const s = base('LN square pillars'); s.layers[0].thickness_um = 0.6; Object.assign(s.pattern, { type: 'pillar_array', period_um: [0.92, 0.92], etch_um: 0.6, shape: 'square', w_um: 0.828, d_um: 0.828 }); return s; },
  'LN nanodisk array (t=0.6, Λ=0.85, d=0.55)': () => { const s = base('LN nanodisk array'); s.layers[0].thickness_um = 0.6; Object.assign(s.pattern, { type: 'nanodisk_array', period_um: [0.85, 0.85], etch_um: 0.6, shape: 'circle', w_um: 0.55, d_um: 0.55 }); return s; },
  'Unpatterned LN film (t=0.3 on SiO2)': () => { const s = base('LN film 0.3 um on SiO2'); s.layers[0].patterned = false; s.pattern.type = 'none'; return s; },
  'SH metalens (LN pillars, D=20, f=10)': () => { const s = base('LN SH metalens'); s.layers[0].thickness_um = 0.6; Object.assign(s.pattern, { type: 'metalens', period_um: [0.4, 0.4], etch_um: 0.6, shape: 'square', w_um: 0.25, d_um: 0.25 }); s.loss_Q = null; return s; },
};

export function create(root) {
  const form = h('div', { class: 'left st-form', style: { width: '370px' } });
  const vp = h('div', { class: 'viewport3d st-vp' });
  const legend = h('div', { class: 'st-legend' });
  const sec = h('canvas', { class: 'st-sec', width: 900, height: 240 });
  const info = h('div', { class: 'note st-info' });
  const ctrl = h('div', { class: 'row st-ctrl' });
  root.append(h('div', { class: 'split' }, form, h('div', { class: 'right', style: { padding: '10px', gap: '8px' } },
    h('div', { style: { position: 'relative', flex: '1', minHeight: '300px', display: 'flex' } }, vp, legend, ctrl),
    h('div', { class: 'st-secwrap' }, h('div', { class: 'row', style: { justifyContent: 'space-between' } }, h('h3', { style: { margin: '2px 0' } }, 'x–z cross-section of the RCWA model (y through the feature centre)'), info), sec))));

  let s = null, three = null, rcwa = null, tmr = null;
  const changed = (rebuild) => { store.set(s, 'structure'); if (rebuild) renderForm(); scheduleScene(); };
  const scheduleScene = () => { clearTimeout(tmr); tmr = setTimeout(() => { buildScene(); refreshRCWA(); }, 120); };

  // ------------------------------------------------------------------ form
  function matSel(obj, key, onchange) {
    const v = obj[key];
    const custom = v && typeof v === 'object';
    const sel = h('select', null, MATS.map((m) => h('option', { value: m, selected: !custom && v === m }, m)), h('option', { value: '__n', selected: custom }, 'constant n…'));
    const nin = h('input', { type: 'number', step: 'any', value: custom ? (v.n ?? 1.5) : 1.5, style: { width: '64px', display: custom ? '' : 'none' } });
    sel.addEventListener('change', () => { if (sel.value === '__n') { obj[key] = { n: Number(nin.value) || 1.5 }; nin.style.display = ''; } else { obj[key] = sel.value; nin.style.display = 'none'; } onchange(); });
    nin.addEventListener('change', () => { obj[key] = { n: Number(nin.value) }; onchange(); });
    return h('span', { class: 'row', style: { gap: '4px', flexWrap: 'nowrap' } }, sel, nin);
  }
  const sect = (t, ...kids) => h('div', { class: 'st-sect' }, h('h3', null, t), ...kids);

  async function renderForm() {
    clear(form);
    const p = s.pattern, src = s.source;
    // presets / save / load
    const pre = h('select', null, h('option', { value: '' }, 'Load preset…'), Object.keys(PRESETS).map((k) => h('option', { value: k }, k)));
    pre.addEventListener('change', () => { if (!pre.value) return; s = PRESETS[pre.value](); changed(true); });
    const saved = h('select', null, h('option', { value: '' }, 'Open saved…'));
    api('/api/structure/list').then((r) => r.names.forEach((n) => saved.append(h('option', { value: n }, n)))).catch(() => {});
    saved.addEventListener('change', async () => { if (!saved.value) return; try { s = normalise((await api('/api/structure/load?name=' + encodeURIComponent(saved.value))).structure); changed(true); toast('loaded ' + saved.value, 'success'); } catch (e) { toast(e.message); } });
    const name = h('input', { value: s.name || '', style: { flex: '1' } });
    name.addEventListener('change', () => { s.name = name.value; changed(false); });
    form.append(h('div', { class: 'col' }, h('div', { class: 'row' }, pre, saved),
      h('div', { class: 'row' }, name, h('button', { onclick: async () => { try { const r = await post('/api/structure/save', { structure: s }); toast('saved as ' + r.saved, 'success'); renderForm(); } catch (e) { toast(e.message); } } }, 'Save'))));

    form.append(sect('Source (FF)', h('div', { class: 'form' },
      numField('λ', src, 'lambda_um', { unit: 'µm', onchange: () => changed() }),
      selField('pol', src, 'pol', [['y', 'y (c-axis, d33)'], ['x', 'x'], ['s', 's'], ['p', 'p']], { onchange: () => changed() }),
      numField('θ', src, 'theta_deg', { unit: '°', onchange: () => changed() }),
      numField('φ', src, 'phi_deg', { unit: '°', onchange: () => changed() }),
      selField('incident from', src, 'side', [['top', 'top (superstrate)'], ['bottom', 'bottom (substrate)']], { onchange: () => changed() }),
      numField('intensity', src, 'intensity_W_cm2', { unit: 'W/cm²', onchange: () => changed() }),
      selField('kind', src, 'kind', ['cw', 'pulse'], { onchange: () => changed(true) }),
      src.kind === 'pulse' ? numField('FWHM', src, 'fwhm_ps', { unit: 'ps', onchange: () => changed() }) : null)));

    form.append(sect('Half-spaces', h('div', { class: 'grid2' },
      h('label', null, 'superstrate', matSel(s, 'superstrate', () => changed())),
      h('label', null, 'substrate', matSel(s, 'substrate', () => changed())))));

    const lays = h('div', { class: 'col', style: { gap: '6px' } });
    s.layers.forEach((L, i) => {
      const nm = h('input', { value: L.name || '', style: { width: '90px' } }); nm.addEventListener('change', () => { L.name = nm.value; changed(); });
      const pat = h('input', { type: 'checkbox', checked: !!L.patterned }); pat.addEventListener('change', () => { L.patterned = pat.checked; changed(); });
      const nl = h('input', { type: 'checkbox', checked: !!L.nonlinear }); nl.addEventListener('change', () => { L.nonlinear = nl.checked; changed(); });
      const mv = (d) => { const j = i + d; if (j < 0 || j >= s.layers.length) return; [s.layers[i], s.layers[j]] = [s.layers[j], s.layers[i]]; changed(true); };
      lays.append(h('div', { class: 'st-layer', style: { borderLeftColor: matColor(L.material) } },
        h('div', { class: 'row' }, nm, matSel(L, 'material', () => changed(true)),
          h('button', { class: 'small', title: 'move up (towards the superstrate)', onclick: () => mv(-1) }, '↑'), h('button', { class: 'small', title: 'move down', onclick: () => mv(1) }, '↓'),
          h('button', { class: 'small', title: 'remove', onclick: () => { s.layers.splice(i, 1); changed(true); } }, '✕')),
        h('div', { class: 'row' }, numField('t', L, 'thickness_um', { unit: 'µm', onchange: () => changed() }),
          h('label', { class: 'row' }, pat, 'patterned'), h('label', { class: 'row' }, nl, 'χ2'))));
    });
    form.append(sect('Layers (top → bottom)', lays, h('button', { class: 'small', onclick: () => { s.layers.push({ name: 'layer ' + (s.layers.length + 1), material: 'SiO2', thickness_um: 0.1, patterned: false, nonlinear: false }); changed(true); } }, '+ layer')));

    // pattern
    const per = (k) => { const inp = h('input', { type: 'number', step: 'any', value: p.period_um[k] }); inp.addEventListener('change', () => { p.period_um[k] = Number(inp.value); if (k === 0 && dim() === 1) p.period_um[1] = p.period_um[0]; changed(); }); return h('label', null, k ? 'Λy (µm)' : 'Λx (µm)', inp); };
    const dim = () => (['grating', 'dimer_grating'].includes(p.type) ? 1 : ['pillar_array', 'nanodisk_array', 'metalens'].includes(p.type) ? 2 : 0);
    const pf = h('div', { class: 'form' }, selField('type', p, 'type', PTYPES, { onchange: () => changed(true) }));
    if (dim()) pf.append(per(0), dim() === 2 ? per(1) : null, numField('etch', p, 'etch_um', { unit: 'µm', onchange: () => changed() }));
    if (['grating', 'dimer_grating'].includes(p.type)) pf.append(numField('fill f', p, 'fill', { onchange: () => changed() }));
    if (p.type === 'dimer_grating') pf.append(numField('asymmetry α', p, 'alpha', { onchange: () => changed() }));
    if (['pillar_array', 'metalens'].includes(p.type)) pf.append(selField('shape', p, 'shape', ['square', 'circle', 'ellipse'], { onchange: () => changed() }));
    if (['pillar_array', 'nanodisk_array', 'metalens'].includes(p.type)) pf.append(numField(p.type === 'nanodisk_array' ? 'diameter' : 'w (x)', p, 'w_um', { unit: 'µm', onchange: () => changed() }));
    if (['pillar_array', 'metalens'].includes(p.type)) pf.append(numField('d (y)', p, 'd_um', { unit: 'µm', onchange: () => changed() }), numField('rot', p, 'rot_deg', { unit: '°', title: 'shown in 3D; the RCWA conversion uses axis-aligned cells', onchange: () => changed() }));
    form.append(sect('Pattern (in the first patterned layer)', pf,
      p.type === 'dimer_grating' ? h('div', { class: 'note' }, 'Bars fΛ/2 and f(1−α)Λ/2 centred at Λ/4, 3Λ/4; lines along y. α → 0 closes the quasi-BIC (Q ∝ 1/α²).') : null,
      p.type === 'sheet' ? h('div', { class: 'note' }, 'Unpatterned stack; add 2D sheets below.') : null));
    if (p.type === 'metalens') {
      p.lens = p.lens || { D_um: 20, f_um: 10, widths_um: [], harmonic: 'SH' };
      form.append(sect('Metalens', h('div', { class: 'form' }, numField('D', p.lens, 'D_um', { unit: 'µm', onchange: () => changed() }), numField('f', p.lens, 'f_um', { unit: 'µm', onchange: () => changed() }),
        selField('harmonic', p.lens, 'harmonic', ['SH', 'FF'], { onchange: () => changed() })),
        h('div', { class: 'note' }, `${(p.lens.widths_um || []).length} pillar widths set (Metalens page designs them). Wave & SHG uses one pillar of width w as the unit cell.`)));
    }
    // sheets
    const sh = h('div', { class: 'col', style: { gap: '4px' } });
    (s.sheets || []).forEach((q, i) => sh.append(h('div', { class: 'row' }, numField('interface', q, 'z_index', { title: '0 = top surface, k = below layer k', onchange: () => changed() }),
      selField('kind', q, 'kind', ['graphene', 'ITO', 'custom'], { onchange: () => changed() }), numField('σ', q, 'sigma_S', { unit: 'S', onchange: () => changed() }),
      h('button', { class: 'small', onclick: () => { s.sheets.splice(i, 1); changed(true); } }, '✕'))));
    form.append(sect('2D sheets', sh, h('button', { class: 'small', onclick: () => { (s.sheets = s.sheets || []).push({ z_index: 0, kind: 'graphene', sigma_S: 6.08e-5 }); changed(true); } }, '+ sheet'),
      h('div', { class: 'note' }, 'Sheets enter the RCWA as 1 nm layers with ε = 1 + iσ/(ε0 ω d) (approximation).')));
    // crystal
    s.crystal = s.crystal || { c_axis: 'y', d33_pm_V: 25.2, d31_pm_V: 4.4, d22_pm_V: 2.1 };
    const lq = { v: s.loss_Q ?? '' };
    const lqi = h('input', { type: 'number', step: 'any', value: lq.v, placeholder: 'none (lossless)' });
    lqi.addEventListener('change', () => { s.loss_Q = lqi.value === '' ? null : Number(lqi.value); changed(); });
    s.rcwa = s.rcwa || {};
    const mi = h('input', { type: 'number', step: 1, value: s.rcwa.M ?? '', placeholder: dim() === 2 ? '3' : '15' });
    mi.addEventListener('change', () => { if (mi.value === '') delete s.rcwa.M; else s.rcwa.M = Number(mi.value); changed(); });
    form.append(sect('LiNbO3 crystal and loss', h('div', { class: 'form' },
      selField('c-axis (lab)', s.crystal, 'c_axis', [['y', 'y (X-cut)'], ['x', 'x'], ['z', 'z (Z-cut)']], { onchange: () => changed() }),
      numField('d33', s.crystal, 'd33_pm_V', { unit: 'pm/V', onchange: () => changed() }), numField('d31', s.crystal, 'd31_pm_V', { unit: 'pm/V', onchange: () => changed() }),
      numField('d22', s.crystal, 'd22_pm_V', { unit: 'pm/V', onchange: () => changed() }),
      h('label', { title: 'Im ε = Re ε / Q added to LiNbO3 (loss cap proxy: absorption, roughness, finite array)' }, 'loss Q (LN)', lqi),
      h('label', { title: 'Fourier orders −M..M per periodic axis' }, 'RCWA M', mi))));
  }

  // ------------------------------------------------------------------ three.js
  function init3d() {
    const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: false, preserveDrawingBuffer: true });
    renderer.setPixelRatio(Math.min(2, window.devicePixelRatio || 1));
    renderer.setClearColor(0x06080a);
    vp.append(renderer.domElement);
    const scene = new THREE.Scene();
    const camera = new THREE.PerspectiveCamera(40, 1, 0.01, 500);
    camera.position.set(3.2, 2.6, 4.2);
    const controls = new OrbitControls(camera, renderer.domElement);
    controls.enableDamping = true;
    scene.add(new THREE.AmbientLight(0xffffff, 0.55));
    const dl = new THREE.DirectionalLight(0xffffff, 1.0); dl.position.set(3, 6, 4); scene.add(dl);
    const dl2 = new THREE.DirectionalLight(0x8899ff, 0.35); dl2.position.set(-4, -2, -3); scene.add(dl2);
    const group = new THREE.Group(); scene.add(group);
    const anim = []; let playing = true;
    const resize = () => { const w = vp.clientWidth || 600, hh = vp.clientHeight || 360; renderer.setSize(w, hh, false); camera.aspect = w / hh; camera.updateProjectionMatrix(); };
    new ResizeObserver(resize).observe(vp); resize();
    const t0 = performance.now();
    const loop = () => {
      requestAnimationFrame(loop);
      if (!root.isConnected || !root.offsetParent) return;
      const t = playing ? (performance.now() - t0) / 1000 : 0;
      anim.forEach((f) => f(t));
      controls.update(); renderer.render(scene, camera);
    };
    loop();
    return { renderer, scene, camera, controls, group, anim, setPlaying: (p) => { playing = p; } };
  }

  // lab (x, y, z_depth) -> three (X, Y, Z) = (x, -z, y)
  const V = (x, y, z) => new THREE.Vector3(x, -z, y);
  function box(x1, x2, y1, y2, z1, z2, color, opacity = 1) {
    const g = new THREE.BoxGeometry(x2 - x1, z2 - z1, y2 - y1);
    const m = new THREE.MeshStandardMaterial({ color, transparent: opacity < 1, opacity, roughness: 0.55, metalness: 0.05, depthWrite: opacity >= 1 });
    const mesh = new THREE.Mesh(g, m); mesh.position.copy(V((x1 + x2) / 2, (y1 + y2) / 2, (z1 + z2) / 2));
    const e = new THREE.LineSegments(new THREE.EdgesGeometry(g), new THREE.LineBasicMaterial({ color: 0x000000, transparent: true, opacity: 0.25 }));
    mesh.add(e);
    return mesh;
  }
  function cyl(cx, cy, rx, ry, z1, z2, color, rot = 0) {
    const g = new THREE.CylinderGeometry(1, 1, z2 - z1, 48);
    const m = new THREE.MeshStandardMaterial({ color, roughness: 0.5, metalness: 0.05 });
    const mesh = new THREE.Mesh(g, m); mesh.scale.set(rx, 1, ry); mesh.rotation.y = -rot; mesh.position.copy(V(cx, cy, (z1 + z2) / 2));
    return mesh;
  }
  function arrow(from, dir, len, color, head = 0.18) {
    return new THREE.ArrowHelper(dir.clone().normalize(), from, len, color, head, head * 0.55);
  }

  function buildScene() {
    if (three === false) return;
    if (!three) {
      try { three = init3d(); } catch (e) {
        three = false;
        vp.append(h('div', { class: 'empty' }, 'WebGL is not available in this browser, so the 3D view is off. The x–z cross-section below is unaffected. (' + (e.message || e) + ')'));
        return;
      }
    }
    const { group, anim } = three;
    while (group.children.length) { const c = group.children.pop(); c.traverse((o) => { if (o.geometry) o.geometry.dispose(); if (o.material) o.material.dispose?.(); }); }
    anim.length = 0;
    const p = s.pattern, Lx = Number(p.period_um[0]) || 1, Ly = Number(p.period_um[1] ?? p.period_um[0]) || 1;
    const dim = ['grating', 'dimer_grating'].includes(p.type) ? 1 : ['pillar_array', 'nanodisk_array', 'metalens'].includes(p.type) ? 2 : 0;
    const lensRow = p.type === 'metalens' && (p.lens?.widths_um || []).length > 0;
    const nper = dim ? 3 : 1;
    let X = dim ? nper * Lx : 2.5, Y = dim === 2 ? nper * Ly : X;
    if (lensRow) { X = Math.min(p.lens.widths_um.length, 40) * Lx; Y = 3 * Ly; }
    const zs = []; let z = 0; s.layers.forEach((L) => { zs.push([z, z + Number(L.thickness_um)]); z += Number(L.thickness_um); });
    const zL = z, sub = Math.max(0.35, 0.4 * zL);
    group.add(box(0, X, 0, Y, zL, zL + sub, matColor(s.substrate), 0.55));
    const ip = s.layers.findIndex((L) => L.patterned);
    s.layers.forEach((L, i) => {
      const [a, b] = zs[i]; const col = matColor(L.material);
      if (i !== ip || !dim) { group.add(box(0, X, 0, Y, a, b, col, matName(L.material) === 'air' ? 0.15 : 0.92)); return; }
      const e = Math.min(Number(p.etch_um ?? (b - a)), b - a);
      if (b - a - e > 1e-6) group.add(box(0, X, 0, Y, a + e, b, col, 0.92));
      const top = a, bot = a + e;
      if (lensRow) {
        const ws = p.lens.widths_um.slice(0, 40);
        ws.forEach((w, m) => { for (let k = 0; k < 3; k++) group.add(box(m * Lx + (Lx - w) / 2, m * Lx + (Lx + w) / 2, k * Ly + (Ly - w) / 2, k * Ly + (Ly + w) / 2, top, bot, col)); });
        return;
      }
      for (let ix = 0; ix < nper; ix++) for (let iy = 0; iy < (dim === 2 ? nper : 1); iy++) {
        const ox = ix * Lx, oy = iy * Ly;
        if (p.type === 'grating') { const w = p.fill * Lx; group.add(box(ox + Lx / 2 - w / 2, ox + Lx / 2 + w / 2, 0, Y, top, bot, col)); }
        else if (p.type === 'dimer_grating') {
          const w1 = p.fill * Lx / 2, w2 = p.fill * (1 - p.alpha) * Lx / 2;
          group.add(box(ox + Lx / 4 - w1 / 2, ox + Lx / 4 + w1 / 2, 0, Y, top, bot, col));
          group.add(box(ox + 3 * Lx / 4 - w2 / 2, ox + 3 * Lx / 4 + w2 / 2, 0, Y, top, bot, col));
        } else {
          const w = Number(p.w_um), d = p.type === 'nanodisk_array' ? w : Number(p.d_um ?? w);
          const shape = p.type === 'nanodisk_array' ? 'circle' : p.shape;
          const rot = (Number(p.rot_deg) || 0) * Math.PI / 180;
          if (shape === 'square') { const m = box(ox + Lx / 2 - w / 2, ox + Lx / 2 + w / 2, oy + Ly / 2 - d / 2, oy + Ly / 2 + d / 2, top, bot, col); m.rotation.y = -rot; group.add(m); }
          else group.add(cyl(ox + Lx / 2, oy + Ly / 2, w / 2, d / 2, top, bot, col, rot));
        }
      }
    });
    // 2D sheets
    (s.sheets || []).forEach((q) => {
      const zi = Number(q.z_index) || 0; const zz = zi <= 0 ? 0 : (zs[Math.min(zi, zs.length) - 1] || [0, 0])[1];
      const g = new THREE.PlaneGeometry(X * 1.04, Y * 1.04); g.rotateX(-Math.PI / 2);
      const m = new THREE.Mesh(g, new THREE.MeshBasicMaterial({ color: 0x3ecf8e, transparent: true, opacity: 0.35, side: THREE.DoubleSide, depthWrite: false }));
      m.position.copy(V(X / 2, Y / 2, zz - 0.004)); group.add(m);
    });
    // c-axis arrow (LN)
    if (s.layers.some((L) => matName(L.material) === 'LiNbO3')) {
      const c = s.crystal?.c_axis || 'y';
      const dir = c === 'x' ? V(1, 0, 0) : c === 'z' ? V(0, 0, -1) : V(0, 1, 0);
      group.add(arrow(V(-0.25, -0.25, 0), dir, Math.min(1.0, 0.45 * Math.max(X, Y)), 0xb48cff, 0.12));
    }
    // incoming FF wave and outgoing SH
    const src = s.source, lam = Number(src.lambda_um) || 1.55;
    const th = (Number(src.theta_deg) || 0) * Math.PI / 180, ph = (Number(src.phi_deg) || 0) * Math.PI / 180;
    const fromTop = src.side !== 'bottom';
    const kdir = V(Math.sin(th) * Math.cos(ph), Math.sin(th) * Math.sin(ph), fromTop ? Math.cos(th) : -Math.cos(th)).normalize();
    const C = V(X / 2, Y / 2, fromTop ? 0 : zL);
    const span = Math.max(X, Y), L0 = Math.max(1.6, 0.9 * span);
    const start = C.clone().addScaledVector(kdir, -L0);
    group.add(arrow(start, kdir, L0 * 0.92, 0x5aa9ff, 0.2));
    // E polarisation (lab vector)
    const pol = src.pol || 'y';
    let e = pol === 'x' ? V(1, 0, 0) : V(0, 1, 0);
    if (pol === 's' || pol === 'p') { const sv = Math.abs(th) < 1e-9 ? V(1, 0, 0) : V(-Math.sin(ph), Math.cos(ph), 0); e = pol === 's' ? sv : new THREE.Vector3().crossVectors(kdir, sv).normalize(); }
    e.sub(kdir.clone().multiplyScalar(e.dot(kdir))).normalize();
    // wavefront sheets moving along k, spacing = λ scaled for display
    const sp = Math.min(0.45 * L0, lam * 0.35);
    const mkFront = (color, op) => { const g = new THREE.PlaneGeometry(0.55 * span + 0.3, 0.55 * span + 0.3); const m = new THREE.Mesh(g, new THREE.MeshBasicMaterial({ color, transparent: true, opacity: op, side: THREE.DoubleSide, depthWrite: false })); m.lookAt(kdir); return m; };
    for (let k = 0; k < 3; k++) {
      const f = mkFront(0x5aa9ff, 0.16); const q = new THREE.Quaternion().setFromUnitVectors(new THREE.Vector3(0, 0, 1), kdir); f.quaternion.copy(q); group.add(f);
      const ea = arrow(new THREE.Vector3(), e, 0.3, 0x9fd0ff, 0.08); group.add(ea);
      anim.push((t) => { const u = ((t * 0.35 + k / 3) % 1); const pos = start.clone().addScaledVector(kdir, 0.15 * L0 + u * 0.75 * L0); f.position.copy(pos); const a = Math.cos(2 * Math.PI * u * (0.75 * L0) / sp); ea.position.copy(pos); ea.setDirection(a >= 0 ? e : e.clone().negate()); ea.setLength(Math.max(0.02, 0.32 * Math.abs(a)), 0.07, 0.04); f.material.opacity = 0.08 + 0.12 * (1 - u); });
    }
    // SH out: reflected (towards the incidence side) and transmitted, 2k_parallel; red, twice the frequency
    const hasNL = s.layers.some((L) => L.nonlinear && matName(L.material) === 'LiNbO3');
    if (hasNL) {
      const dirs = [V(kdir.x, kdir.z, 0), null];
      const kpar = new THREE.Vector3(kdir.x, 0, kdir.z);
      const up = new THREE.Vector3(0, 1, 0);
      const r = kpar.clone().add(up.clone().multiplyScalar(Math.sqrt(Math.max(0, 1 - kpar.lengthSq())))).normalize();
      const tdir = kpar.clone().add(up.clone().multiplyScalar(-Math.sqrt(Math.max(0, 1 - kpar.lengthSq())))).normalize();
      dirs[0] = fromTop ? r : tdir; dirs[1] = fromTop ? tdir : r;
      dirs.forEach((d, j) => {
        const o = V(X / 2, Y / 2, j === 0 ? (fromTop ? 0 : zL) : (fromTop ? zL + sub : -0.0));
        const o2 = j === 0 ? V(X / 2, Y / 2, fromTop ? 0 : zL + sub) : V(X / 2, Y / 2, fromTop ? zL + sub : 0);
        group.add(arrow(o2, d, L0 * 0.7, 0xff6b6b, 0.18));
        for (let k = 0; k < 2; k++) {
          const f = mkFront(0xff6b6b, 0.14); f.quaternion.copy(new THREE.Quaternion().setFromUnitVectors(new THREE.Vector3(0, 0, 1), d)); group.add(f);
          f.scale.setScalar(0.75);
          anim.push((t) => { const u = ((t * 0.7 + k / 2) % 1); f.position.copy(o2.clone().addScaledVector(d, 0.1 * L0 + u * 0.55 * L0)); f.material.opacity = 0.05 + 0.13 * (1 - u); });
        }
      });
    }
    // fit camera once per structure type
    const key = `${p.type}|${X.toFixed(2)}|${zL.toFixed(2)}`;
    if (three.fitKey !== key) {
      three.fitKey = key;
      const c = V(X / 2, Y / 2, zL / 2); const R = Math.max(X, Y, zL + sub) * 1.0 + 1.2;
      three.controls.target.copy(c); three.camera.position.set(c.x + 0.9 * R, c.y + 0.85 * R, c.z + 1.25 * R);
    }
    clear(legend).append(
      h('div', null, h('i', { style: { background: '#5aa9ff' } }), `FF in: λ = ${lam} µm, ${pol}-pol, θ = ${src.theta_deg || 0}°`),
      hasNL ? h('div', null, h('i', { style: { background: '#ff6b6b' } }), `SH out: λ/2 = ${(lam / 2).toFixed(4)} µm (reflected + transmitted)`) : null,
      s.layers.some((L) => matName(L.material) === 'LiNbO3') ? h('div', null, h('i', { style: { background: '#b48cff' } }), `LiNbO3 c-axis ∥ lab ${s.crystal?.c_axis || 'y'}`) : null,
      h('div', { class: 'dim' }, 'lab frame: x right, y into the screen, z = depth (down). Drag to orbit, wheel to zoom.'),
      h('div', { class: 'row', style: { gap: '6px', marginTop: '3px' } }, [...new Set([s.superstrate, ...s.layers.map((L) => L.material), s.substrate].map(matName))].map((m) => h('span', { class: 'row', style: { gap: '3px' } }, h('span', { class: 'st-sw', style: { background: MAT_COLOR[m] || '#f06292' } }), m))));
  }

  // ------------------------------------------------------------------ RCWA model + cross-section
  async function refreshRCWA() {
    try { rcwa = await post('/api/design/rcwa', { structure: s }); } catch (e) { rcwa = null; clear(info).append(h('span', { style: { color: 'var(--bad)' } }, e.message)); drawSection(); return; }
    clear(info).append(`${rcwa.dim}D cell ${fmt.num(rcwa.Lx, 4)}${rcwa.dim === 2 ? ' × ' + fmt.num(rcwa.Ly, 4) : ''} µm · M = ${rcwa.M} (${rcwa.orders} orders) · ${rcwa.layers.length} RCWA layers · χ2 thickness ${fmt.num(rcwa.nl_thickness_um)} µm`,
      ...(rcwa.notes || []).map((n) => h('div', { style: { color: 'var(--warn)' } }, n)));
    drawSection();
  }
  function drawSection() {
    const W = sec.clientWidth || 900, H = 240; sec.width = W; sec.height = H;
    const c = sec.getContext('2d'); c.fillStyle = '#06080a'; c.fillRect(0, 0, W, H);
    if (!rcwa) return;
    const nper = rcwa.dim === 2 || rcwa.layers.some((L) => L.blocks.length) ? 3 : 1;
    const Xw = nper * rcwa.Lx; const zL = rcwa.layers.reduce((a, L) => a + L.d_um, 0);
    const mar = Math.max(0.15, 0.35 * zL);
    const z0 = -mar, z1 = zL + mar;
    const L = 46, R = 10, T = 8, B = 26;
    const sc = Math.min((W - L - R) / Xw, (H - T - B) / (z1 - z0));
    const px = (x) => L + x * sc, pz = (z) => T + (z - z0) * sc;
    const nOf = (e) => Math.sqrt(Math.hypot(e[1].re ?? e[1], e[1].im ?? 0));
    const col = (e) => { const n = Math.sqrt(Math.max(1, (e[1].re ?? e[1]))); const t = Math.min(1, (n - 1) / 2.6); return `rgb(${Math.round(30 + 150 * t)},${Math.round(50 + 60 * t)},${Math.round(80 + 170 * t)})`; };
    c.fillStyle = col(rcwa.eps_sup); c.fillRect(px(0), pz(z0), Xw * sc, (0 - z0) * sc);
    c.fillStyle = col(rcwa.eps_sub); c.fillRect(px(0), pz(zL), Xw * sc, (z1 - zL) * sc);
    let z = 0;
    const y0 = rcwa.dim === 2 ? rcwa.Ly / 2 : 0;
    rcwa.layers.forEach((Ly) => {
      c.fillStyle = col(Ly.eps_bg); c.fillRect(px(0), pz(z), Xw * sc, Ly.d_um * sc);
      Ly.blocks.forEach((b) => {
        if (rcwa.dim === 2 && !(b.y[0] <= y0 && y0 < b.y[1])) return;
        for (let k = 0; k < nper; k++) {
          c.fillStyle = col(b.eps); c.fillRect(px(b.x[0] + k * rcwa.Lx), pz(z), (b.x[1] - b.x[0]) * sc, Ly.d_um * sc);
          if (b.nonlinear) { c.strokeStyle = '#b48cff'; c.lineWidth = 1.5; c.strokeRect(px(b.x[0] + k * rcwa.Lx) + 0.5, pz(z) + 0.5, (b.x[1] - b.x[0]) * sc - 1, Ly.d_um * sc - 1); }
        }
      });
      if (Ly.nonlinear) { c.strokeStyle = '#b48cff'; c.lineWidth = 1.5; c.strokeRect(px(0) + 0.5, pz(z) + 0.5, Xw * sc - 1, Ly.d_um * sc - 1); }
      c.strokeStyle = 'rgba(255,255,255,.35)'; c.lineWidth = 1; c.beginPath(); c.moveTo(px(0), pz(z)); c.lineTo(px(Xw), pz(z)); c.stroke();
      c.fillStyle = '#aeb7c4'; c.font = '10.5px ui-monospace, Menlo, monospace';
      c.fillText(`${fmt.num(Ly.d_um, 3)} µm  n≈${(Math.sqrt(Ly.eps_bg[1].re ?? Ly.eps_bg[1])).toFixed(3)}${Ly.blocks.length ? ' | ' + Ly.blocks.length + ' blocks' : ''}`, px(Xw) - 210, pz(z) + Math.min(13, Ly.d_um * sc - 2));
      z += Ly.d_um;
    });
    c.strokeStyle = 'rgba(255,255,255,.35)'; c.beginPath(); c.moveTo(px(0), pz(zL)); c.lineTo(px(Xw), pz(zL)); c.stroke();
    for (let k = 0; k <= nper; k++) { c.strokeStyle = 'rgba(240,180,41,.35)'; c.setLineDash([3, 4]); c.beginPath(); c.moveTo(px(k * rcwa.Lx), pz(z0)); c.lineTo(px(k * rcwa.Lx), pz(z1)); c.stroke(); c.setLineDash([]); }
    c.fillStyle = '#aeb7c4'; c.font = '10.5px ui-monospace, Menlo, monospace';
    c.fillText('x (µm) →', px(Xw) - 60, H - 8); c.fillText('0', px(0) - 3, H - 8); c.fillText(fmt.num(Xw, 3), px(Xw) - 30, H - 16);
    c.fillText('z ↓', 6, pz(0) + 4); c.fillText('0', 30, pz(0) + 4); c.fillText(fmt.num(zL, 3), 8, pz(zL) + 4);
    c.fillText('superstrate', px(0) + 4, pz(z0) + 12); c.fillText('substrate', px(0) + 4, pz(z1) - 5);
    void nOf;
  }

  function normalise(x) {
    const d = base(x.name || 'unnamed');
    const s2 = Object.assign(d, clone(x));
    s2.source = Object.assign(base('').source, x.source || {});
    s2.pattern = Object.assign(base('').pattern, x.pattern || {});
    if (!Array.isArray(s2.pattern.period_um)) s2.pattern.period_um = [Number(s2.pattern.period_um) || 1, Number(s2.pattern.period_um) || 1];
    s2.sheets = s2.sheets || []; s2.layers = s2.layers || [];
    return s2;
  }

  store.on((x, from) => { if (from !== 'structure' && root.offsetParent) { s = normalise(clone(x)); renderForm(); scheduleScene(); } });
  return {
    show() {
      s = normalise(clone(store.structure || PRESETS[Object.keys(PRESETS)[0]]()));
      renderForm(); requestAnimationFrame(() => { buildScene(); refreshRCWA(); });
      clear(ctrl).append(h('button', { class: 'small', onclick: (ev) => { const p = ev.target.textContent === 'Pause'; three && three.setPlaying(!p); ev.target.textContent = p ? 'Play' : 'Pause'; } }, 'Pause'),
        h('button', { class: 'small', onclick: () => { if (three) { three.fitKey = null; buildScene(); } } }, 'Fit'));
      window.addEventListener('resize', () => drawSection());
    },
  };
}
