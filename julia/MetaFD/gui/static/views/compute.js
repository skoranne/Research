// Compute nodes: the local machine and ssh nodes (spark GB10). Edits are saved to gui/compute.json.
import { api, post, h, clear, toast } from '../app.js';

export function create(root) {
  const body = h('div', { class: 'pad col' });
  root.append(body);
  async function render() {
    let c; try { c = await api('/api/compute'); } catch (e) { toast(e.message); return; }
    const ta = h('textarea', { rows: 26, style: { width: '100%' } }, JSON.stringify(c, null, 2));
    const out = h('div', { class: 'col' });
    clear(body).append(
      h('div', { class: 'note' }, 'Solver jobs run on these nodes. ssh nodes need key-based login (BatchMode). GPU solvers on a node with "gpu": true run under flock on gpu_lock and scripts/guard.sh guard_gb; every job runs under timeout.'),
      h('div', { class: 'row' }, c.nodes.map((n) => h('button', { onclick: async () => {
        out.prepend(h('div', { class: 'note' }, `testing ${n.name} …`));
        try { const r = await api('/api/compute/test?node=' + n.name); out.prepend(h('div', { class: 'card' }, h('b', null, n.name + ' '), h('span', { class: 'badge ' + (r.ok ? 'ok' : 'bad') }, r.ok ? 'ok' : 'failed'), h('pre', { class: 'code' }, r.detail))); } catch (e) { toast(e.message); }
      } }, 'Test ' + n.name))),
      ta, h('div', { class: 'row' }, h('button', { class: 'primary', onclick: async () => {
        try { await post('/api/compute', JSON.parse(ta.value)); toast('saved', 'success'); render(); } catch (e) { toast(e.message); }
      } }, 'Save')), out);
  }
  return { show: render };
}
