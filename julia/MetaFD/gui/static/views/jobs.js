// Jobs: running and finished solver jobs, log, result metrics and spectra.
import { api, post, h, clear, fmt, toast, go } from '../app.js';
import { lineplot, table } from '../plot.js';

export function create(root) {
  const list = h('div', { class: 'left', style: { width: '420px' } });
  const detail = h('div', { class: 'tabbody' });
  root.append(h('div', { class: 'split' }, list, h('div', { class: 'right' }, detail)));
  let sel = null, timer = null;

  async function refresh() {
    let r; try { r = await api('/api/jobs'); } catch (e) { toast(e.message); return; }
    clear(list).append(h('div', { class: 'row' }, h('h2', { style: { margin: 0 } }, `${r.jobs.length} jobs`),
      h('button', { class: 'small', onclick: refresh }, 'Refresh'), h('button', { class: 'small', onclick: () => go('solvers') }, 'New run…')));
    const badge = (s) => h('span', { class: 'badge ' + ({ done: 'ok', failed: 'bad', running: 'info', cancelled: 'warn' }[s] || '') }, s);
    list.append(h('table', null, h('tbody', null, r.jobs.map((j) => h('tr', { class: 'click' + (sel === j.id ? ' sel' : ''), onclick: () => { sel = j.id; show(j.id); refresh(); } },
      h('td', { class: 'mono', style: { fontSize: '11px' } }, j.id), h('td', null, j.label || j.solver, j.group ? h('div', { class: 'dim', style: { fontSize: '10.5px' } }, 'group ' + j.group.slice(-6)) : null),
      h('td', null, j.node), h('td', null, badge(j.state)), h('td', { class: 'num' }, fmt.secs(j.elapsed)))))));
    if (r.jobs.some((j) => j.state === 'running')) { clearTimeout(timer); timer = setTimeout(() => { refresh(); if (sel) show(sel, true); }, 3000); }
  }

  async function show(id, quiet) {
    let r; try { r = await api('/api/job?id=' + encodeURIComponent(id)); } catch (e) { if (!quiet) toast(e.message); return; }
    clear(detail);
    const st = r.status, res = r.result;
    detail.append(h('div', { class: 'row' }, h('h2', { style: { margin: 0 } }, `${st.label || st.solver} · ${st.id}`), h('span', { class: 'badge' }, st.state),
      st.state === 'running' ? h('button', { class: 'small', onclick: async () => { await post('/api/job/cancel', { id }); refresh(); } }, 'Cancel') : null,
      st.group ? h('button', { class: 'small', onclick: () => go('solvers', { group: st.group }) }, 'Compare group') : null));
    if (res) {
      if (res.metrics) detail.append(h('h3', null, 'Metrics'), table([{ k: 'k', t: 'metric' }, { k: 'v', t: 'value', num: true }], Object.entries(res.metrics).map(([k, v]) => ({ k, v }))));
      if (res.spectra && res.spectra.series) {
        const s = res.spectra;
        Object.entries(s.series).forEach(([k, y]) => detail.append(lineplot({ series: [{ name: k, x: s.x, y }], xlabel: s.xlabel || 'λ (µm)', ylabel: k, logy: /eta|pairs/.test(k), width: 620, height: 220 })));
      }
      (res.warnings || []).forEach((w) => detail.append(h('div', { class: 'note', style: { color: 'var(--warn)' } }, '⚠ ' + w)));
      (res.notes || []).forEach((w) => detail.append(h('div', { class: 'note' }, w)));
    }
    detail.append(h('h3', null, 'Log'), h('pre', { class: 'code', style: { maxHeight: '360px' } }, r.log || '(empty)'));
    detail.append(h('h3', null, 'Job'), h('pre', { class: 'code', style: { maxHeight: '240px' } }, JSON.stringify(r.job, null, 1)));
  }
  return { show: (p) => { if (p.id) { sel = p.id; show(p.id); } refresh(); } };
}
