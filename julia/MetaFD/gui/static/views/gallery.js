// Gallery & comparison: the 39 Kronos gallery studies against MetaFD, the NESL/VCODE kernel, MEEP, Khronos.jl and
// PALACE (GET /api/gallery). Tabs follow the order of the comparison: completeness, functionality, accuracy,
// performance, ease of use, GUI. Accuracy and performance come from result files; the rest from
// gui/data/gallery/kronos_gallery.json, where every entry carries its evidence.
import { api, post, h, clear, toast, fmt, tabs, go } from '../app.js';
import { lineplot, table, PALETTE } from '../plot.js';

const SB = { ran: 'ok', can: 'info', partial: 'warn', no: '', pub: 'ok', yes: 'ok' };
const ST = { ran: 'run here', can: 'capable', partial: 'partly', no: 'no', pub: 'published', yes: 'yes' };

export function create(root) {
  let G = null, dom = 'all', job = null, poll = null, live = null;
  const o = { h_nm: 2, scheme: 'compact4', subcell: true };
  const body = h('div', { class: 'right' });
  const tb = tabs([
    { id: 'studies', label: '1 · Completeness', render: renderStudies },
    { id: 'features', label: '2 · Functionality', render: renderFeatures },
    { id: 'accuracy', label: '3 · Accuracy', render: renderAccuracy },
    { id: 'perf', label: '4 · Performance', render: renderPerf },
    { id: 'ease', label: '5 · Ease of use', render: (el) => renderRows(el, 'ease', 'Ease of use') },
    { id: 'gui', label: '6 · GUI', render: (el) => renderRows(el, 'gui', 'Graphical interface') },
  ]);
  body.append(tb.bar, tb.body);
  root.append(h('div', { class: 'split' }, body));
  const tools = () => G.tools;
  const cell = (s, note) => h('span', { class: 'gal-cell badge ' + (SB[s] || ''), title: note || '' }, ST[s] || s || '–');

  // ------------------------------------------------------------ 1 completeness
  function renderStudies(el) {
    if (!G) { el.append(h('div', { class: 'note' }, 'loading…')); return; }
    const doms = ['all', 'Electromagnetics', ...new Set(G.studies.flatMap((s) => s.domains).filter((d) => d !== 'Electromagnetics'))];
    const list = G.studies.filter((s) => dom === 'all' || s.domains.includes(dom));
    const C = G.counts;
    el.append(
      h('div', { class: 'note' }, `${G.source} ${C.n_all} studies, ${C.n_em} of them electromagnetic. A solver "ran" a study only if it was run here and compared; "capable" means it has every feature the study needs but was not run.`),
      h('div', { class: 'cards gal-cards', style: { margin: '10px 0' } }, tools().map((t) => {
        const a = C.all[t.id], e = C.em[t.id];
        return h('div', { class: 'card stat', title: t.note || '' }, h('div', { class: 'k' }, t.label),
          h('div', { class: 'v' }, t.id === 'kronos' ? `${a.ran} published` : `${a.ran} run · ${a.can} capable`), h('div', { class: 's' }, `${a.partial} partly · ${a.no} no · of the ${C.n_em} EM: ${e.ran + e.can + e.partial} reachable`));
      })),
      h('div', { class: 'row gal-filter' }, doms.map((d) => h('button', { class: 'small' + (d === dom ? ' on' : ''), onclick: () => { dom = d; tb.refresh(); } }, d === 'all' ? `all (${G.studies.length})` : `${d} (${G.studies.filter((s) => s.domains.includes(d)).length})`))),
      h('div', { class: 'gal-scroll' }, h('table', { class: 'gal-table' },
        h('thead', null, h('tr', null, h('th', null, 'study'), h('th', null, 'physics'), h('th', null, 'what it needs'), tools().map((t) => h('th', null, t.short || t.label)))),
        h('tbody', null, list.map((s) => h('tr', null,
          h('td', null, h('b', null, s.name), s.published ? h('div', { class: 'gal-note' }, 'published: ' + s.published) : null),
          h('td', null, h('div', { class: 'gal-note' }, s.domains.join(', '))),
          h('td', null, h('div', { class: 'gal-note' }, s.needs || '')),
          tools().map((t) => { const st0 = (s.status || {})[t.id] || 'no'; const st = t.id === 'kronos' && st0 === 'ran' ? 'pub' : st0; const note = (s.notes || {})[t.id]; return h('td', null, cell(st, note), note ? h('div', { class: 'gal-note' }, note) : null); })))))));
  }

  // ------------------------------------------------------------ 2 functionality
  function renderFeatures(el) {
    if (!G) return;
    el.append(h('div', { class: 'note' }, 'What each solver can do, by feature. Hover a cell for the evidence (source file, documentation or run).'),
      G.features.map((grp) => h('div', null, h('h3', null, grp.group),
        h('table', { class: 'gal-table' },
          h('thead', null, h('tr', null, h('th', null, 'feature'), tools().map((t) => h('th', null, t.short || t.label)))),
          h('tbody', null, grp.rows.map((r) => h('tr', null, h('td', null, r.feature),
            tools().map((t) => { const v = r[t.id]; const [s, note] = Array.isArray(v) ? v : [v, '']; return h('td', null, cell(s === 'yes' ? 'yes' : s, note), note ? h('div', { class: 'gal-note' }, note) : null); }))))))));
  }

  // ------------------------------------------------------------ 3 accuracy
  function renderAccuracy(el) {
    if (!G) return;
    const B = G.bragg, d = B.design;
    const runs = [...B.runs];
    if (live) runs.unshift(live);
    const pick = (tool) => { const c = B.runs.filter((r) => r.tool === tool); return c.length ? c.reduce((a, b) => (a.max_dR < b.max_dR ? a : b)) : null; };
    const shown = ['metafd', 'meep', 'khronos', 'palace'].map(pick).filter(Boolean);
    el.append(
      h('div', { class: 'note' }, `Accuracy is compared on the one gallery study with an exact answer that every solver here can run: the Bragg mirror (five ZnS/MgF2 pairs on glass, quarter-wave at 550 nm). Layers ${fmt.num(d.dH_nm, 4)} nm and ${fmt.num(d.dL_nm, 4)} nm, coating ${fmt.num(d.total_nm, 4)} nm, exact R(550 nm) = ${(100 * d.R0).toFixed(4)} %. Kronos publishes ${(100 * B.published.R550).toFixed(2)} % and a numerical-to-analytic ratio of ${B.published.ratio} on about ${B.published.cells} cells.`),
      h('h3', null, 'Reflectance spectrum: exact, and the best run of each solver'),
      lineplot({ series: [{ name: 'exact (characteristic matrix)', x: B.exact.lambda.map((x) => 1e3 * x), y: B.exact.R.map((x) => 100 * x), color: '#8b95a5', width: 2.4 },
        ...shown.map((r, i) => ({ name: `${r.label} · ${r.run}`, x: r.lambda.map((x) => 1e3 * x), y: r.R.map((x) => 100 * x), points: true, color: PALETTE[i] })),
        live ? { name: 'this run', x: live.lambda.map((x) => 1e3 * x), y: live.R.map((x) => 100 * x), points: true, color: '#ffffff' } : null].filter(Boolean),
        xlabel: 'wavelength (nm)', ylabel: 'reflectance (%)', width: 820, height: 320, legend: true }),
      h('h3', null, 'Error of those runs'),
      lineplot({ series: shown.map((r, i) => ({ name: `${r.label} · ${r.run}`, x: r.lambda.map((x) => 1e3 * x), y: r.lambda.map((x, k) => Math.abs(r.R[k] - interp(B.exact, x))), color: PALETTE[i] })),
        xlabel: 'wavelength (nm)', ylabel: '|R − R exact|', logy: true, width: 820, height: 260, legend: true }),
      table([{ k: 'label', t: 'solver' }, { k: 'run', t: 'run' }, { k: 'R550p', t: 'R(550 nm) %', num: true, d: 6 }, { k: 'ratio', t: 'R / R exact', num: true, d: 6 }, { k: 'max_dR', t: 'max |R − R exact|', num: true, d: 3 }, { k: 'max_RT1', t: 'max |R + T − 1|', num: true, d: 3 }, { k: 'points', t: 'wavelengths', num: true }, { k: 'file', t: 'spectrum file' }],
        runs.map((r) => ({ ...r, R550p: 100 * r.R550 }))),
      h('h3', null, 'Run the MetaFD FDTD now'),
      h('div', { class: 'row' },
        h('label', null, 'cell size (nm) ', h('input', { type: 'number', value: o.h_nm, step: 'any', style: { width: '80px' }, onchange: (e) => { o.h_nm = Number(e.target.value); } })),
        h('label', null, 'scheme ', h('select', { onchange: (e) => { o.scheme = e.target.value; } }, ['compact4', 'yee2'].map((s) => h('option', { value: s, selected: s === o.scheme }, s)))),
        h('label', { class: 'row', style: { gap: '5px' } }, h('input', { type: 'checkbox', checked: o.subcell, onchange: (e) => { o.subcell = e.target.checked; } }), 'cell-mean permittivity'),
        h('button', { class: 'primary', onclick: runBragg }, 'Run (local job)'),
        job ? h('span', { class: 'badge ' + ({ done: 'ok', failed: 'bad' }[job.state] || 'info') }, job.state) : null,
        job ? h('button', { class: 'small', onclick: () => go('jobs', { id: job.id }) }, 'open in Jobs') : null),
      h('div', { class: 'note' }, 'Staircased permittivity (cell-mean off) moves the layer interfaces by up to half a cell and is ten times less accurate at the band edges; that is the most common way to get this study wrong.'));
  }
  function interp(ex, x) {
    const L = ex.lambda; const t = (x - L[0]) / (L[1] - L[0]); const i = Math.max(0, Math.min(L.length - 2, Math.floor(t))); const f = t - i;
    return ex.R[i] * (1 - f) + ex.R[i + 1] * f;
  }
  async function runBragg() {
    try {
      const r = await post('/api/jobs', { solver: 'gallery_bragg', node: 'local', structure: {}, params: { ...o } });
      job = { id: r.jobs[0].id, state: 'running' }; live = null; tb.refresh();
      clearInterval(poll);
      poll = setInterval(async () => {
        try {
          const s = await api('/api/job?id=' + job.id); job.state = s.status.state;
          if (!['done', 'failed', 'cancelled', 'interrupted'].includes(job.state)) return;
          clearInterval(poll);
          if (job.state === 'done' && s.result && s.result.spectra) {
            const m = s.result.metrics, sp = s.result.spectra;
            live = { tool: 'metafd', label: 'MetaFD 1D FDTD', run: `this run: ${o.scheme}, h = ${o.h_nm} nm, ${o.subcell ? 'cell mean' : 'staircase'}`, R550: m.R550, ratio: m.ratio, max_dR: m.max_dR, max_RT1: m.max_RT1, points: sp.x.length, file: 'job ' + job.id, lambda: sp.x, R: sp.series.R, T: sp.series.T };
          } else if (s.result && s.result.error) toast(s.result.error);
          if (tb.current() === 'accuracy') tb.refresh();
        } catch (e) { /* keep polling */ }
      }, 1200);
    } catch (e) { toast(e.message); }
  }

  // ------------------------------------------------------------ 4 performance
  function renderPerf(el) {
    if (!G) return;
    const P = G.perf, K = P.kronos.cards, bw = P.gb10_tbs;
    const par = K.map((c) => c.metalens / c.tbs);
    const rows = P.rows.map((r) => ({ ...r, per32: r.fp32_largest != null ? r.fp32_largest / bw : undefined, frac: r.fp32_largest != null ? 100 * r.fp32_largest / 29.4 : undefined }));
    el.append(
      h('div', { class: 'note' }, `Time-stepping rate of a periodic box, in G cell-steps/s, all measured on the same machine (spark, NVIDIA GB10, ${bw} TB/s memory bandwidth). Kronos is not available to run; its published rates are for other cards and are set against memory bandwidth, which is what bounds an FDTD step.`),
      h('h3', null, `Largest grid of each code${P.common_cells ? `, and the grid most of them ran (${fmt.num(P.common_cells, 4)} cells)` : ''}`),
      table([{ k: 'label', t: 'code' }, { k: 'largest_cells', t: 'largest grid, cells', num: true, d: 4 }, { k: 'fp32_largest', t: 'fp32', num: true, d: 3 }, { k: 'fp64_largest', t: 'fp64', num: true, d: 3 }, { k: 'fp32_common', t: 'fp32, reference grid', num: true, d: 3 }, { k: 'fp64_common', t: 'fp64, reference grid', num: true, d: 3 }, { k: 'per32', t: 'fp32 per TB/s', num: true, d: 3 }, { k: 'frac', t: '% of Kronos H100 metalens', num: true, d: 2 }], rows),
      h('h3', null, 'Published Kronos rates (general kernel, one card, single precision)'),
      table([{ k: 'card', t: 'card' }, { k: 'tbs', t: 'TB/s', num: true }, { k: 'metalens', t: 'metalens 850M cells', num: true }, { k: 'cube', t: 'homogeneous cube', num: true }, { k: 'per', t: 'per TB/s', num: true, d: 3 }], K.map((c) => ({ ...c, per: c.metalens / c.tbs }))),
      h('div', { class: 'note' }, `${P.kronos.source}. At the same rate per TB/s a GB10 would do ${fmt.num(Math.min(...par) * bw, 3)} to ${fmt.num(Math.max(...par) * bw, 3)} G cell-steps/s. Our rows have no absorber, source or monitor, so the comparable Kronos scene is the homogeneous cube.`),
      h('div', { class: 'row' }, h('button', { onclick: () => go('neslfdtd') }, 'Open the NESL FDTD page to measure a row')));
  }

  // ------------------------------------------------------------ 5, 6 qualitative rows
  function renderRows(el, key, title) {
    if (!G) return;
    const sec = G[key];
    el.append(h('div', { class: 'note' }, sec.note),
      h('table', { class: 'gal-table' },
        h('thead', null, h('tr', null, h('th', null, title), tools().map((t) => h('th', null, t.short || t.label)))),
        h('tbody', null, sec.rows.map((r) => h('tr', null, h('td', null, h('b', null, r.item)), tools().map((t) => h('td', null, h('div', { class: 'gal-note', style: { color: 'var(--text)' } }, r[t.id] || '–'))))))));
  }

  let inited = false;
  return {
    show: async () => {
      if (inited) return; inited = true; tb.show('studies');
      try { G = await api('/api/gallery'); tb.refresh(); } catch (e) { toast(e.message); clear(tb.body).append(h('div', { class: 'err' }, e.message)); }
    },
    context: () => G ? h('span', { class: 'dim' }, `${G.counts.n_all} studies · ${G.counts.n_em} electromagnetic · ${G.bragg.runs.length} accuracy runs`) : null,
  };
}
