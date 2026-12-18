// Overview: what each page does, server status, solver availability.
import { api, h, clear, go, VIEWS } from '../app.js';

export function create(root) {
  const body = h('div', { class: 'pad col' });
  root.append(body);
  async function render() {
    let sv = { solvers: [] }; try { sv = await api('/api/solvers'); } catch (e) { /* server down */ }
    clear(body).append(
      h('div', { class: 'note' }, 'MetaFD Studio: design of experiments and optimization for χ2 / χ3 LiNbO3 metasurfaces and metalenses, multi-solver comparison, vacuum QED (Hadamard point-split Green function), SPDC and squeezed light, and photonic quantum-computer design from OpenQASM.'),
      h('div', { class: 'cards' }, VIEWS.filter((v) => v.id && v.id !== 'home').map((v) => h('div', { class: 'card click', style: { cursor: 'pointer' }, onclick: () => go(v.id) }, h('b', null, v.title), h('div', { class: 'note' }, v.tip || '')))),
      h('h3', null, `Solvers (${sv.solvers.length})`),
      h('table', null, h('tbody', null, sv.solvers.map((s) => h('tr', null, h('td', null, h('b', null, s.label)), h('td', null, s.nodes.join(', ')),
        h('td', null, s.gpu ? h('span', { class: 'badge info' }, 'GPU') : null, ' ', s.available ? h('span', { class: 'badge ok' }, 'available') : h('span', { class: 'badge bad' }, 'not available')),
        h('td', { class: 'note' }, s.description))))));
  }
  return { show: render };
}
