// NESL FDTD: the 3D Yee kernel of nesl/src/yee3d.nesl on a VCODE runtime (vx-cpp on spark).
// The page checks a run before it starts (POST /api/yee3d/preflight, re-run on every edit; an error blocks Start),
// starts it as a Studio job (POST /api/yee3d/start), and shows the result the runner validated against the Julia
// reference. Tabs: Preflight | Result | Measured rates | What is checked.
import { api, post, h, clear, toast, fmt, tabs, go, refreshContext } from '../app.js';
import { lineplot, table, PALETTE } from '../plot.js';

const LV = { error: 'bad', warn: 'warn', ok: 'ok', info: 'info' };
const LVT = { error: 'error', warn: 'warning', ok: 'ok', info: 'note' };
const ORDER = { error: 0, warn: 1, ok: 2, info: 3 };

export function create(root) {
  let D = null;                 // /api/yee3d/defaults
  let cfg = null, pf = null, node = null, job = null, local = null, bench = null, timer = null, poll = null;
  const left = h('div', { class: 'left', style: { width: '340px' } });
  const tb = tabs([
    { id: 'pre', label: 'Preflight', render: renderPre },
    { id: 'res', label: 'Result', render: renderRes },
    { id: 'bench', label: 'Measured rates', render: renderBench },
    { id: 'how', label: 'What is checked', render: renderHow },
  ]);
  root.append(h('div', { class: 'split' }, left, h('div', { class: 'right' }, tb.bar, tb.body)));

  const save = () => { try { localStorage.setItem('ms.yee3d', JSON.stringify(cfg)); } catch (e) { /* private mode */ } };
  function changed() { save(); controls(); refreshContext(); clearTimeout(timer); timer = setTimeout(preflight, 180); }
  async function preflight() {
    try { pf = await post('/api/yee3d/preflight', { cfg }); } catch (e) { pf = { failed: e.message }; }
    controls(); if (tb.current() === 'pre') tb.refresh();
  }

  // ------------------------------------------------------------ left: the run
  function num(label, key, { step = 'any', min, title, unit } = {}) {
    const inp = h('input', { type: 'number', step, min, value: cfg[key], title });
    inp.addEventListener('change', () => { const v = Number(inp.value); if (!isNaN(v)) { cfg[key] = v; changed(); } });
    return h('label', { title }, unit ? `${label} (${unit})` : label, inp);
  }
  function sel(label, key, options, title) {
    const s = h('select', { title }, options.map(([v, t]) => h('option', { value: v, selected: String(cfg[key]) === String(v) }, t)));
    s.addEventListener('change', () => { cfg[key] = (key === 'variant') ? Number(s.value) : s.value; changed(); });
    return h('label', { title }, label, s);
  }
  function controls() {
    if (!D) return;
    const m = cfg.mode;
    const build = D.builds.find((b) => b.id === cfg.build);
    const blocked = !pf || pf.failed || pf.n_error > 0;
    clear(left).append(
      h('h2', null, 'NESL / VCODE 3D FDTD'),
      h('div', { class: 'note' }, 'Yee leapfrog on a periodic box, written in NESL, compiled to VCODE and run by vx-cpp on spark. Every run is checked before it starts and its result is checked against a Julia reference after it ends.'),
      h('h3', null, '1 · What to run'),
      h('div', { class: 'yee-modes' }, D.modes.map((x) => h('button', { class: 'yee-mode' + (x.id === m ? ' on' : ''), title: x.what, onclick: () => { cfg.mode = x.id; changed(); } },
        h('b', null, x.label), h('span', null, x.what)))),
      h('h3', null, '2 · Toolchain and node'),
      h('div', { class: 'form' },
        sel('NESL build', 'build', D.builds.map((b) => [b.id, b.label]), 'validated and defective builds are listed in gui/data/nesl/yee3d.json'),
        sel('backend', 'backend', [['gpu', 'GPU (vx-cpp --backend=gpu)'], ['cpu', 'CPU threads']])),
      build ? h('div', { class: 'note' }, h('span', { class: 'badge ' + ({ validated: 'ok', bad: 'bad', unverified: 'warn' }[build.status] || 'info') }, build.status), ' ', build.nesl_home) : null,
      h('div', { class: 'row' }, h('button', { onclick: probe, title: 'ssh to the node: free memory, GPU lock, GPU processes, build binaries' }, 'Probe node'),
        node ? (node.ok ? h('span', { class: 'note' }, `${fmt.num(node.mem_avail_gb, 3)} GB free · guard ${node.guard_gb} GB · GPU lock ${node.gpu_lock} · ${node.gpu_processes} GPU processes · load ${fmt.num(node.load, 3)}`)
          : h('span', { class: 'wv-warn' }, node.detail)) : h('span', { class: 'note' }, 'free memory unknown')),
      node && node.ok && node.builds ? h('div', { class: 'note' }, Object.entries(node.builds).map(([k, v]) => `${k}: ${v}`).join(' · ')) : null,
      m === 'verify' ? h('div', { class: 'note' }, 'Fixed grids 12×10×8, 24×20×16 and 48×40×36, 20 steps, S = 0.5: nothing else to set.') : null,
      m !== 'verify' ? h('h3', null, '3 · Grid and time step') : null,
      m !== 'verify' ? h('div', { class: 'form' },
        num('nx', 'nx', { step: 1, min: 1 }), num('ny', 'ny', { step: 1, min: 1 }), num('nz', 'nz', { step: 1, min: 1 }),
        num('steps', 'steps', { step: 1, min: 1 }),
        num('Courant S', 'S', { title: 'S = c0 dt / h; the kernel input c' }),
        sel('precision', 'prec', [['fp64', 'fp64'], ['fp32', 'fp32']]),
        sel('kernel variant', 'variant', [[0, '0 · index vectors'], [1, '1 · indices in kernel']], 'how the periodic neighbours are found'),
        m === 'run' ? sel('medium', 'medium', [['vacuum', 'vacuum'], ['eps', 'random ε in 1…4']], 'the kernel’s own test media') : null,
        m === 'wave' ? num('periods in x', 'periods', { step: 1, min: 1, title: 'wavelengths across the box: points per wavelength = nx / periods' }) : null,
        m === 'wave' ? num('ε of the medium', 'eps', { min: 1 }) : null) : null,
      m === 'run' ? h('h3', null, '4 · Physical grid you are planning') : null,
      m === 'run' ? h('div', { class: 'form' }, num('λ in vacuum', 'lambda_um', { unit: 'µm' }), num('cell size h', 'h_nm', { unit: 'nm' }), num('highest index', 'n_max', { min: 1 })) : null,
      m === 'run' ? h('div', { class: 'note' }, 'The throughput run uses pseudo-random fields; these three numbers only feed the resolution and dispersion checks for the grid you intend to simulate.') : null,
      m === 'run' ? h('label', { class: 'row', style: { gap: '6px' } }, h('input', { type: 'checkbox', checked: cfg.validate, onchange: (e) => { cfg.validate = e.target.checked; changed(); } }), 'compare the result with the CPU reference') : null,
      h('h3', null, m === 'verify' ? '3 · Start' : '5 · Start'),
      h('div', { class: 'row' },
        h('button', { class: 'primary', disabled: blocked, onclick: start, title: blocked ? 'resolve the preflight errors first' : 'POST /api/yee3d/start' }, `Start on ${cfg.node}`),
        m === 'wave' ? h('button', { onclick: runLocal, title: 'the same test on the Julia reference kernel, in the Studio server' }, 'Try on the Julia reference') : null,
        h('button', { onclick: () => { cfg = { ...D.cfg, mem_avail_gb: cfg.mem_avail_gb, gpu_lock: cfg.gpu_lock }; changed(); } }, 'Reset')),
      pf && !pf.failed ? h('div', { class: 'yee-verdict ' + pf.verdict }, pf.verdict === 'blocked' ? `Blocked: ${pf.n_error} error${pf.n_error > 1 ? 's' : ''} in the preflight` :
        pf.verdict === 'warnings' ? `Can start, with ${pf.n_warn} warning${pf.n_warn > 1 ? 's' : ''}` : 'Ready to start') : null);
  }

  async function probe() {
    node = null; controls();
    try { node = await api('/api/yee3d/node?node=' + cfg.node); } catch (e) { node = { ok: false, detail: e.message }; }
    if (node.ok && node.mem_avail_gb) cfg.mem_avail_gb = node.mem_avail_gb;
    cfg.gpu_lock = node.ok ? (node.gpu_lock || '') : '';
    changed();
  }
  async function start() {
    try {
      const r = await post('/api/yee3d/start', { cfg });
      job = { id: r.job.id, state: r.job.state, data: null }; local = null;
      toast('job ' + job.id + ' started', 'success'); tb.show('res'); watch();
    } catch (e) { toast(e.message); preflight(); }
  }
  function watch() {
    clearInterval(poll);
    poll = setInterval(async () => {
      if (!job) return clearInterval(poll);
      try {
        const r = await api('/api/job?id=' + job.id);
        job.state = r.status.state; job.data = r;
        if (['done', 'failed', 'cancelled', 'interrupted'].includes(job.state)) clearInterval(poll);
        if (tb.current() === 'res') tb.refresh();
      } catch (e) { /* keep polling */ }
    }, 1500);
  }
  async function runLocal() {
    try { local = await post('/api/yee3d/wave_local', { cfg }); job = null; tb.show('res'); } catch (e) { toast(e.message); }
  }

  // ------------------------------------------------------------ preflight tab
  const stat = (k, v, s, cls) => h('div', { class: 'card stat ' + (cls || '') }, h('div', { class: 'k' }, k), h('div', { class: 'v' }, v), s ? h('div', { class: 's' }, s) : null);
  function applyFix(fix) { Object.assign(cfg, fix); changed(); }
  function renderPre(el) {
    if (!pf) { el.append(h('div', { class: 'note' }, 'checking…')); return; }
    if (pf.failed) { el.append(h('div', { class: 'err' }, pf.failed)); return; }
    const d = pf.derived, c = pf.cfg;
    const checks = [...pf.checks].sort((a, b) => ORDER[a.level] - ORDER[b.level]);
    el.append(
      h('div', { class: 'yee-verdict big ' + pf.verdict }, pf.verdict === 'blocked' ? `This run will not be started: ${pf.n_error} error${pf.n_error > 1 ? 's' : ''}` :
        pf.verdict === 'warnings' ? `This run can start. Read the ${pf.n_warn} warning${pf.n_warn > 1 ? 's' : ''} before you use its numbers.` : 'Nothing found: this run can start.'),
      h('div', { class: 'cards' },
        stat('cells', fmt.num(d.cells, 4), `${fmt.num(d.cell_steps, 3)} cell-steps`),
        stat('Courant number', fmt.num(d.S, 3), `limit ${fmt.num(d.cfl_limit, 3)}`, d.S > d.cfl_limit ? 'yee-bad' : ''),
        c.mode !== 'verify' ? stat('points per wavelength', fmt.num(d.ppw, 3), `0.1% needs ${Math.ceil(d['ppw_for_1e-3'])}`, d.ppw < 10 ? 'yee-warn' : '') : null,
        c.mode !== 'verify' ? stat('phase velocity error', fmt.num(100 * d.vp_error_axis, 2) + ' %', `diagonal ${fmt.num(100 * d.vp_error_diag, 2)} %`) : null,
        stat('memory', fmt.num(d.memory_gb, 3) + ' GB', c.mem_avail_gb ? `${fmt.num(c.mem_avail_gb, 3)} GB free on the node` : 'node not probed'),
        stat('estimated job time', fmt.secs(d.total_s), `${fmt.num(d.rate_gcs, 3)} G cell-steps/s assumed`)),
      h('h3', null, 'Checks'),
      h('div', { class: 'col' }, checks.map((x) => h('div', { class: 'card yee-check ' + x.level },
        h('div', { class: 'row' }, h('span', { class: 'badge ' + LV[x.level] }, LVT[x.level]), h('b', null, x.title),
          x.fix ? h('button', { class: 'small', style: { marginLeft: 'auto' }, onclick: () => applyFix(x.fix), title: 'apply to the configuration' },
            'Set ' + Object.entries(x.fix).map(([k, v]) => `${k} = ${v}`).join(', ')) : null),
        h('div', { class: 'yee-detail' }, x.detail)))));
    if (c.mode !== 'verify') {
      el.append(h('h3', null, 'Numerical dispersion of the Yee scheme at this Courant number'),
        h('div', { class: 'row', style: { alignItems: 'flex-start' } },
          lineplot({ series: [{ name: 'along an axis (worst)', x: pf.curve.N, y: pf.curve.axis }, { name: 'along the diagonal (best)', x: pf.curve.N, y: pf.curve.diag, color: PALETTE[2] }],
            xlabel: 'points per wavelength in the medium', ylabel: '|phase velocity error|', logy: true, width: 560, height: 280, legend: true,
            vlines: d.ppw >= 4 && d.ppw <= 60 ? [{ x: d.ppw, label: 'this grid', color: '#f0b429' }] : [], hlines: [{ y: 1e-3, label: '0.1 %' }] }),
          h('div', { class: 'note', style: { maxWidth: '300px' } }, 'sin(ω dt / 2) = (S / n) · √Σ sin²(kᵢ h / 2). The error falls as 1/N²: halving the cell size costs 16× the cell-steps in 3D and cuts the phase error by 4. The plane-wave test measures this curve on the NESL kernel itself.')));
    }
  }

  // ------------------------------------------------------------ result tab
  function renderRes(el) {
    if (local) return renderWave(el, local, 'Julia reference kernel, in this server (no NESL involved)');
    if (!job) { el.append(h('div', { class: 'note' }, 'No run yet. Start one on the left; the result appears here.')); return; }
    const r = job.data;
    el.append(h('div', { class: 'row' }, h('span', { class: 'badge ' + ({ done: 'ok', failed: 'bad', running: 'info', cancelled: 'warn' }[job.state] || 'info') }, job.state),
      h('b', null, r ? (r.status.label || job.id) : job.id), r ? h('span', { class: 'note' }, fmt.secs(r.status.elapsed)) : null,
      h('button', { class: 'small', onclick: () => go('jobs', { id: job.id }) }, 'open in Jobs'),
      job.state === 'running' ? h('button', { class: 'small', onclick: async () => { try { await post('/api/job/cancel', { id: job.id }); } catch (e) { toast(e.message); } } }, 'cancel') : null));
    if (!r) return;
    const res = r.result, Y = res && res.yee;
    const guard = (r.log || '').match(/GUARD: MemAvailable (\d+) GiB < (\d+) GiB/);
    if (guard) el.append(h('div', { class: 'yee-verdict big warnings' }, `Stopped by the node's memory guard: only ${guard[1]} GB was free and the guard keeps ${guard[2]} GB. Other jobs on the node took the memory; nothing is wrong with this run. Probe the node and start again when it has room.`));
    else if (job.state === 'failed' && /timeout|Terminated/.test((r.log || '').slice(-400)) && !res) el.append(h('div', { class: 'yee-verdict big warnings' }, 'The job hit its time limit before it wrote a result.'));
    if (res && res.error) el.append(h('div', { class: 'err' }, res.error));
    (res && res.warnings || []).forEach((w) => el.append(h('div', { class: 'wv-warn' }, '⚠ ' + w)));
    if (Y && Y.mode === 'verify' && Y.rows) {
      const bad = Y.rows.filter((x) => !x.ok).length;
      el.append(h('div', { class: 'yee-verdict big ' + (bad ? 'blocked' : 'ready') }, bad ? `${bad} of ${Y.rows.length} rows FAILED: do not use this build` : `All ${Y.rows.length} rows agree with the reference: this build may be used`),
        table([{ k: 'grid', t: 'grid' }, { k: 'prec', t: 'precision' }, { k: 'variant', t: 'variant' }, { k: 'medium', t: 'medium' }, { k: 'max_abs_err', t: 'max |error|', num: true, d: 3 }, { k: 'tol', t: 'tolerance', num: true, d: 2 }, { k: 'v', t: '' }],
          Y.rows.map((x) => ({ ...x, v: x.ok ? 'ok' : 'FAILED' }))));
    } else if (Y && Y.mode === 'run' && Y.verdict) {
      const m = res.metrics;
      el.append(h('div', { class: 'yee-verdict big ' + (Y.verdict === 'ok' ? 'ready' : Y.verdict === 'WRONG' ? 'blocked' : 'warnings') },
        Y.verdict === 'ok' ? 'Validated: the state agrees with the reference and the rate is resolved' : Y.verdict === 'WRONG' ? 'WRONG result: the rate below means nothing' :
          Y.verdict === 'UNRESOLVED' ? 'Correct state, but the rate is not resolved (start-up dominates)' : 'Not validated: do not quote this rate'),
        h('div', { class: 'cards' },
          stat('throughput', fmt.num(m.rate_gcs, 3) + ' G', 'cell-steps per second, wall-clock difference', Y.verdict === 'ok' ? 'yee-ok' : 'yee-warn'),
          stat('state error', fmt.num(Y.state_rel_err, 2), `tolerance ${fmt.num(Y.tol, 1)}`, Y.state_rel_err <= Y.tol ? 'yee-ok' : 'yee-bad'),
          stat('program timer', fmt.num(Y.timer_rate_gcs, 3) + ' G', 'NESL time(): for comparison only'),
          stat('memory used', fmt.num(Y.mem_drop_gb, 3) + ' GB', 'largest drop of free host memory'),
          stat('wall time', fmt.secs(Y.wall_s), `short run ${fmt.secs(Y.wall_short_s)}`)));
      if (bench) el.append(h('h3', null, 'Against the published Kronos rates'), kronosTable(m.rate_gcs));
    } else if (Y && Y.mode === 'wave' && Y.w_yee !== undefined) {
      renderWave(el, Y, `NESL/VCODE on ${res.host}, ${Y.backend} backend`);
    }
    if (r.log) el.append(h('h3', null, 'Log'), h('pre', { class: 'code', style: { maxHeight: '260px' } }, r.log.slice(-6000)));
  }
  function renderWave(el, Y, where) {
    const okField = Y.max_abs_err === undefined || Y.max_abs_err <= Y.tol;
    const agree = Math.abs(Y.vp_error_measured - Y.vp_error_yee) <= 1e-6 + 1e-3 * Math.abs(Y.vp_error_yee);
    el.append(h('div', { class: 'note' }, where),
      h('div', { class: 'yee-verdict big ' + (okField && agree ? 'ready' : 'blocked') }, okField && agree ? 'The kernel propagates the wave exactly as the Yee dispersion relation predicts' : 'The measured phase velocity does NOT match the scheme: the kernel or the build is wrong'),
      h('div', { class: 'cards' },
        stat('points per wavelength', fmt.num(Y.points_per_wavelength, 3)),
        stat('phase velocity error, measured', fmt.num(100 * Y.vp_error_measured, 4) + ' %', 'from the phase of the Fourier mode'),
        stat('phase velocity error, Yee theory', fmt.num(100 * Y.vp_error_yee, 4) + ' %', 'sin(ω dt/2) = (S/n) sin(k h/2)'),
        Y.max_abs_err !== undefined ? stat('field error vs reference', fmt.num(Y.max_abs_err, 2), `tolerance ${fmt.num(Y.tol, 1)}`, okField ? 'yee-ok' : 'yee-bad') : null,
        Y.phase_lag_rad !== undefined ? stat('phase lag after the run', fmt.num(Y.phase_lag_rad, 3) + ' rad', `${Y.steps} steps`) : null,
        Y.energy_drift !== undefined ? stat('energy drift', fmt.num(Y.energy_drift, 2)) : null));
    if (Y.ey) el.append(h('h3', null, 'Ey along x after the run'),
      lineplot({ series: [{ name: 'exact (continuum)', x: Y.x, y: Y.ey_exact, color: '#8b95a5', dash: '4 3' }, { name: 'Yee kernel', x: Y.x, y: Y.ey }], xlabel: 'cell', ylabel: 'Ey', width: 720, height: 260, legend: true }),
      h('div', { class: 'note' }, 'The numerical wave lags the exact one: that lag is the dispersion error the preflight reports, and it grows linearly with the number of steps.'));
  }

  // ------------------------------------------------------------ measured rates tab
  function kronosTable(rate) {
    const k = bench.kronos.cards, bw = bench.node.memory_bandwidth_tbs;
    return h('div', { class: 'col' },
      table([{ k: 'card', t: 'card' }, { k: 'tbs', t: 'memory TB/s', num: true }, { k: 'metalens', t: 'metalens, G cell-steps/s', num: true }, { k: 'cube', t: 'cube', num: true }, { k: 'per', t: 'per TB/s', num: true, d: 3 }, rate !== undefined ? { k: 'frac', t: 'this run / metalens', num: true, d: 2 } : null].filter(Boolean),
        k.map((c) => ({ ...c, per: c.metalens / c.tbs, frac: rate !== undefined ? rate / c.metalens : undefined }))),
      h('div', { class: 'note' }, `${bench.kronos.source}. FDTD is bound by memory bandwidth: at the same rate per TB/s a GB10 (${bw} TB/s) would do ${fmt.num(bench.parity_gcs[0], 3)} to ${fmt.num(bench.parity_gcs[1], 3)} G cell-steps/s` +
        (rate !== undefined ? `; this run is ${fmt.num(rate / bw, 3)} per TB/s.` : '.')));
  }
  let prec = 'fp32';
  function renderBench(el) {
    if (!bench) { el.append(h('div', { class: 'note' }, 'loading…')); return; }
    const rows = bench.rows.filter((r) => r.valid);
    const best = {};
    rows.filter((r) => r.prec === prec).forEach((r) => { const k = r.label + '|' + r.cells; if (!best[k] || r.rate_gcs > best[k].rate_gcs) best[k] = r; });
    const labels = [...new Set(Object.values(best).map((r) => r.label))].sort();
    const series = labels.map((l, i) => { const pts = Object.values(best).filter((r) => r.label === l).sort((a, b) => a.cells - b.cells); return { name: l, x: pts.map((r) => r.cells), y: pts.map((r) => r.rate_gcs), color: PALETTE[i % PALETTE.length] }; });
    const lo = Math.min(...series.flatMap((s) => s.y));
    const bad = bench.rows.length - rows.length;
    el.append(
      h('div', { class: 'row' }, h('b', null, 'Periodic box, G cell-steps/s on spark (GB10)'),
        ['fp32', 'fp64'].map((p) => h('button', { class: 'small' + (p === prec ? ' primary' : ''), onclick: () => { prec = p; tb.refresh(); } }, p))),
      lineplot({ series, xlabel: 'cells', ylabel: 'G cell-steps / s', logx: true, logy: true, width: 760, height: 380, legend: true, yrange: [lo / 1.5, 300],
        hlines: [{ y: bench.parity_gcs[0] }, { y: 29.4, color: '#ff6b6b' }] }),
      h('div', { class: 'note' }, `Dashed red: Kronos on an H100, 29.4 G cell-steps/s (metalens). Dashed grey: the same rate per TB/s of memory bandwidth on this GB10, ${fmt.num(bench.parity_gcs[0], 3)}. Best valid row per code and grid (fastest variant and medium). ${bad ? bad + ' rows failed validation and are not shown. ' : ''}${bench.note} Small grids sit in the GPU cache and overstate the rate.`),
      h('h3', null, 'Published Kronos rates'), kronosTable(),
      h('h3', null, 'All rows'),
      table([{ k: 'label', t: 'code' }, { k: 'runtime', t: 'run' }, { k: 'prec', t: 'prec' }, { k: 'variant', t: 'var' }, { k: 'medium', t: 'medium' }, { k: 'grid', t: 'grid' }, { k: 'steps', t: 'steps', num: true }, { k: 'rate_gcs', t: 'G cell-steps/s', num: true, d: 4 }, { k: 'state_rel_err', t: 'state error', num: true, d: 2 }, { k: 'v', t: '' }],
        bench.rows.map((r) => ({ ...r, grid: `${r.nx}×${r.ny}×${r.nz}`, v: r.valid ? 'ok' : 'INVALID' })).sort((a, b) => a.cells - b.cells || a.label.localeCompare(b.label))));
  }

  // ------------------------------------------------------------ explanation tab
  function renderHow(el) {
    el.append(h('div', { class: 'guide-doc', style: { maxWidth: '820px' } },
      h('h2', null, 'How this page keeps a NESL FDTD run honest'),
      h('p', null, 'The kernel is 60 lines of NESL: six apply-to-each expressions per time step over flat vectors, with the periodic neighbours fetched by unchecked gathers. nesljl compiles it to VCODE and vx-cpp fuses and runs it on the CPU or the GPU. Three things have gone wrong with this chain before, and each one produced numbers that looked fine:'),
      h('ul', null,
        h('li', null, h('b', null, 'A runtime build that computed wrong fields'), ' from 64³ up while small grids passed. Hence the build registry (a build is validated, unverified or defective, with its evidence), the Verify mode, and a reference comparison after every run.'),
        h('li', null, h('b', null, 'A program timer that stopped before the GPU had done the work'), ', reporting 27 G cell-steps/s for a kernel that does 1.3. Hence the rate is a wall-clock difference between two run lengths, and the timer value is shown only next to it.'),
        h('li', null, h('b', null, 'A run that drained the shared node’s memory'), ' in seconds. Hence the memory estimate against the node’s free memory and guard, and the GPU lock, guard and time limit around every job.')),
      h('h3', null, 'Before the run'),
      h('p', null, 'Stability (Courant number against n_min/√d), resolution and accumulated dispersion error for the grid you plan, the 4096-element threshold below which vx-cpp never reaches the GPU, the cache-resident sizes whose rates must not be quoted, single-precision rounding against the validation tolerance, run length against the timing rule, and the job’s time limit. An error disables Start, and the server refuses the request as well.'),
      h('h3', null, 'After the run'),
      h('p', null, 'Verify compares every field value. A throughput run compares the energy and six pseudo-random projections of the final state with a threaded Julia reference, so a wrong sign or a shifted index anywhere fails it. The plane-wave test compares the measured phase velocity with the Yee dispersion relation, which is the one physical number the scheme predicts exactly.'),
      h('h3', null, 'What the kernel cannot do'),
      h('p', null, 'It is a periodic box: no absorbing boundary, no source, no monitor, no dispersive or nonlinear material. The Kronos gallery photonics cases need those; see the Gallery & comparison page for which solver covers which study.')));
  }

  async function init() {
    D = await api('/api/yee3d/defaults');
    let saved = null; try { saved = JSON.parse(localStorage.getItem('ms.yee3d') || 'null'); } catch (e) { /* none */ }
    cfg = { ...D.cfg, ...(saved || {}) }; cfg.mem_avail_gb = null; cfg.gpu_lock = '';
    if (!D.builds.some((b) => b.id === cfg.build)) cfg.build = D.default_build;
    controls(); preflight();
    try { bench = await api('/api/yee3d/bench'); if (tb.current() === 'bench') tb.refresh(); } catch (e) { toast(e.message); }
    // pick up the most recent run of this page (it may have been started in an earlier visit)
    try {
      const last = (await api('/api/jobs')).jobs.find((j) => (j.solver || '').startsWith('nesl_yee3d'));
      if (last && !job) { job = { id: last.id, state: last.state, data: null }; watch(); }
    } catch (e) { /* no job list */ }
  }
  let inited = false;
  return {
    show: async () => { if (!inited) { inited = true; tb.show('pre'); await init(); } },
    context: () => cfg ? h('span', { class: 'dim' }, `${cfg.mode} · ${cfg.mode === 'verify' ? 'three grids' : `${cfg.nx}×${cfg.ny}×${cfg.nz}`} · ${cfg.build} · ${cfg.backend}`) : null,
  };
}
