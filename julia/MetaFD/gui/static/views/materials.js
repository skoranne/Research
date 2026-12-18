// Materials: n(λ), k(λ) of the models the RCWA uses (server SR.material_eps), LiNbO3 χ2 tensor in the lab frame,
// and the VacuumCell passivity / causality audit of the same models.
import { post, h, clear, toast, store, fmt, numField } from '../app.js';
import { lineplot, PALETTE } from '../plot.js';

const AX = ['x', 'y', 'z'];

export function create(root) {
  const rng = { lo: 0.4, hi: 2.0, extra: '' };
  const body = h('div', { class: 'pad col' });
  root.append(body);

  async function render() {
    const s = store.structure; if (!s) return;
    const extra = rng.extra.split(',').map((x) => x.trim()).filter(Boolean);
    const used = [s.superstrate, ...s.layers.map((L) => L.material), s.substrate];
    const mats = [...new Map([...used, ...extra].map((m) => [JSON.stringify(m), m])).values()];
    clear(body).append(
      h('div', { class: 'row' }, numField('λ from', rng, 'lo', { unit: 'µm', onchange: render }), numField('to', rng, 'hi', { unit: 'µm', onchange: render }),
        h('label', null, 'also show (comma separated)', (() => { const i = h('input', { value: rng.extra, placeholder: 'Si, SiN, TiO2, Au, ITO' }); i.addEventListener('change', () => { rng.extra = i.value; render(); }); return i; })()),
        h('span', { class: 'note' }, `structure: ${s.name || ''} · FF λ = ${s.source.lambda_um} µm · loss Q = ${s.loss_Q ?? 'none'}`)),
      h('div', { class: 'note' }, 'Loading dispersion, χ2 tensor and passivity checks…'));
    let disp, chi, chk;
    try {
      [disp, chi, chk] = await Promise.all([
        post('/api/materials/dispersion', { structure: s, materials: mats, lo: rng.lo, hi: rng.hi, n: 241 }),
        post('/api/materials/chi2', { structure: s }),
        post('/api/materials/check', { structure: s, materials: mats })]);
    } catch (e) { toast(e.message); body.append(h('div', { class: 'err' }, e.message)); return; }
    body.lastChild.remove();
    // ---- dispersion
    const nser = [], kser = []; let c = 0;
    const lamFF = Number(s.source.lambda_um);
    disp.materials.forEach((m) => {
      if (m.error) { body.append(h('div', { class: 'err' }, `${m.name}: ${m.error}`)); return; }
      const aniso = AX.some((a) => m['n_' + a].some((v, i) => Math.abs(v - m.n_x[i]) > 1e-9));
      const col = PALETTE[c++ % PALETTE.length];
      (aniso ? AX : ['x']).forEach((a, j) => {
        const lab = aniso ? `${m.name} (${a})` : m.name;
        nser.push({ name: lab, x: m.lambda, y: m['n_' + a], color: col, dash: j ? (j === 1 ? '6 3' : '2 3') : null });
        if (m['k_' + a].some((v) => v > 1e-9)) kser.push({ name: lab, x: m.lambda, y: m['k_' + a], color: col, dash: j ? '6 3' : null });
      });
    });
    const vl = [{ x: lamFF, label: 'FF', color: '#5aa9ff' }, { x: lamFF / 2, label: 'SH', color: '#ff6b6b' }];
    body.append(h('h3', null, 'Refractive index n(λ)  (dashed: other lab axes of anisotropic media; blue line FF, red line SH)'),
      h('div', { class: 'row', style: { alignItems: 'flex-start' } },
        lineplot({ series: nser, xlabel: 'λ (µm)', ylabel: 'n', width: 620, height: 300, vlines: vl, legend: true }),
        kser.length ? lineplot({ series: kser, xlabel: 'λ (µm)', ylabel: 'k', width: 520, height: 300, vlines: vl, legend: true, logy: kser.every((q) => q.y.every((v) => v > 0)) })
          : h('div', { class: 'card note', style: { maxWidth: '360px' } }, 'k(λ) = 0 for every material shown (lossless models). Set loss Q on the Structure page to add the LiNbO3 loss proxy, or add Au / ITO above.')));
    const cplx = (z) => `${fmt.num(z.re ?? z, 5)}${(z.im ?? 0) > 1e-9 ? ' + ' + fmt.num(z.im, 3) + 'i' : ''}`;
    body.append(h('table', { style: { maxWidth: '1100px' } }, h('thead', null, h('tr', null, h('th', null, 'material'), h('th', null, 'model'), ...AX.map((a) => h('th', null, `n${a} at FF ${lamFF}`)), ...AX.map((a) => h('th', null, `n${a} at SH ${(lamFF / 2).toFixed(4)}`)))),
      h('tbody', null, disp.materials.filter((m) => !m.error).map((m) => h('tr', null, h('td', null, h('b', null, m.name)), h('td', { class: 'note' }, m.info),
        ...m.at_ff.map((z) => h('td', { class: 'mono' }, cplx(z))), ...m.at_sh.map((z) => h('td', { class: 'mono' }, cplx(z))))))));
    // ---- χ2
    const blocks = h('div', { class: 'mt-blocks' });
    chi.chi.forEach((M, i) => blocks.append(h('div', { class: 'card' }, h('div', { class: 'note' }, `χ_${AX[i]}jk (pm/V): P_${AX[i]} = ε0 Σ χ_${AX[i]}jk E_j E_k / 2`),
      h('table', { class: 'mt-chi' }, h('thead', null, h('tr', null, h('th', null, 'j \\ k'), AX.map((a) => h('th', null, a)))),
        h('tbody', null, M.map((row, j) => h('tr', null, h('th', null, AX[j]), row.map((v) => h('td', { class: Math.abs(v) > 1e-12 ? 'nz' : 'dim' }, v === 0 ? '0' : v.toFixed(2))))))))));
    const voigt = ['xx', 'yy', 'zz', 'yz', 'xz', 'xy'];
    body.append(h('h3', null, `LiNbO3 χ2 in the lab frame (c-axis ∥ ${chi.c_axis}) — 3×3×3 tensor χ_ijk`), blocks,
      h('div', { class: 'row', style: { alignItems: 'flex-start', marginTop: '8px' } },
        h('div', { class: 'card' }, h('div', { class: 'note' }, 'contracted d_il (pm/V), lab frame'),
          h('table', { class: 'mt-chi' }, h('thead', null, h('tr', null, h('th', null, 'i \\ l'), voigt.map((v) => h('th', null, v)))),
            h('tbody', null, chi.d.map((row, i) => h('tr', null, h('th', null, AX[i]), row.map((v) => h('td', { class: Math.abs(v) > 1e-12 ? 'nz' : 'dim' }, v === 0 ? '0' : v.toFixed(2)))))))),
        h('div', { class: 'col note', style: { maxWidth: '520px' } }, h('span', null, 'Kleinman symmetry: ', h('span', { class: 'badge ' + (chi.kleinman ? 'ok' : 'bad') }, chi.kleinman ? 'holds' : 'violated')),
          chi.notes.map((n) => h('div', null, n)), h('div', null, `largest element: χ_${chi.c_axis}${chi.c_axis}${chi.c_axis} = 2 d33 = ${2 * (s.crystal?.d33_pm_V ?? 25.2)} pm/V (FF polarised along the c-axis).`))));
    // ---- checks
    body.append(h('h3', null, 'Passivity / causality audit (VacuumCell.check_material on the same models)'),
      h('table', null, h('thead', null, h('tr', null, ['material', 'verdict', 'min eig Im ε (real ω)', 'ε(iξ) ok', 'KK', 'RCWA ↔ audit model', 'issues'].map((t) => h('th', null, t)))),
        h('tbody', null, chk.checks.map((r) => h('tr', null, h('td', null, h('b', null, r.name)),
          h('td', null, h('span', { class: 'badge ' + (r.ok ? 'ok' : 'bad') }, r.ok ? 'PASS' : 'FLAG')),
          h('td', { class: 'num' }, r.passive_real === undefined ? '–' : fmt.num(r.passive_real, 3)),
          h('td', null, r.imag_axis_ok === undefined ? '–' : h('span', { class: 'badge ' + (r.imag_axis_ok ? 'ok' : 'bad') }, r.imag_axis_ok ? 'yes' : 'no')),
          h('td', { class: 'note' }, r.kk_note ? `${r.kk_note}${r.kk_relerr ? ' (rel. err ' + fmt.num(r.kk_relerr, 2) + ')' : ''}` : '–'),
          h('td', null, r.consistency_relerr === undefined ? '–' : h('span', { class: 'badge ' + (r.consistency_relerr < 1e-6 ? 'ok' : 'warn') }, r.consistency_relerr < 1e-6 ? 'identical' : 'rel ' + fmt.num(r.consistency_relerr, 2))),
          h('td', { class: 'note' }, r.error || (r.issues || []).join('; ') || '–'))))),
      chk.notes.map((n) => h('div', { class: 'note' }, n)));
  }
  store.on(() => { if (root.offsetParent) render(); });
  return { show: render };
}
