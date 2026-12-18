// Small plotting helpers shared by all views (SVG line plots, canvas heatmaps, colormaps). No dependencies.
import { h } from './app.js';

export const PALETTE = ['#5aa9ff', '#f0b429', '#3ecf8e', '#ff6b6b', '#b48cff', '#4dd0e1', '#ff9f5a', '#c0ca33', '#f06292', '#90a4ae'];

const nice = (x) => { const e = Math.pow(10, Math.floor(Math.log10(x))); const f = x / e; return (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * e; };
function ticks(lo, hi, n = 5, log = false) {
  if (log) { const out = []; for (let p = Math.floor(Math.log10(lo)); p <= Math.ceil(Math.log10(hi)); p++) out.push(Math.pow(10, p)); return out.filter((t) => t >= lo * 0.999 && t <= hi * 1.001); }
  if (!(hi > lo)) return [lo];
  const s = nice((hi - lo) / n); const out = [];
  for (let t = Math.ceil(lo / s) * s; t <= hi + s * 1e-9; t += s) out.push(Math.abs(t) < s * 1e-9 ? 0 : t);
  return out;
}
export const tickfmt = (t) => { const a = Math.abs(t); return a === 0 ? '0' : a >= 1e4 || a < 1e-2 ? t.toExponential(0) : Number(t.toPrecision(3)).toString(); };

/**
 * lineplot({series: [{name, x, y, color?, dash?, width?, points?}], xlabel, ylabel, logy, logx, width, height,
 *           xrange, yrange, title, vlines: [{x, label, color}], hlines: [{y, label, color}]}) -> SVG element
 */
export function lineplot(o) {
  const W = o.width || 640, H = o.height || 300, L = 62, R = 14, T = o.title ? 24 : 10, B = 40;
  const ser = (o.series || []).filter((s) => s && s.x && s.y && s.x.length);
  const fin = (v) => v !== null && v !== undefined && isFinite(v) && (!o.logy || v > 0);
  let xs = [], ys = [];
  ser.forEach((s) => s.x.forEach((x, i) => { if (fin(s.y[i]) && isFinite(x)) { xs.push(x); ys.push(s.y[i]); } }));
  let [x0, x1] = o.xrange || [Math.min(...xs), Math.max(...xs)];
  let [y0, y1] = o.yrange || [Math.min(...ys), Math.max(...ys)];
  if (!isFinite(x0)) { x0 = 0; x1 = 1; } if (!isFinite(y0)) { y0 = 0; y1 = 1; }
  if (x1 === x0) { x1 = x0 + 1; }
  if (y1 === y0) { y1 = y0 + (Math.abs(y0) || 1) * 0.1; y0 = y0 - (Math.abs(y0) || 1) * 0.1; }
  if (!o.yrange && !o.logy) { const pad = (y1 - y0) * 0.06; y0 -= pad; y1 += pad; }
  const ly = (v) => o.logy ? Math.log10(v) : v, lx = (v) => o.logx ? Math.log10(v) : v;
  const X = (x) => L + (lx(x) - lx(x0)) / (lx(x1) - lx(x0)) * (W - L - R);
  const Y = (y) => H - B - (ly(y) - ly(y0)) / (ly(y1) - ly(y0)) * (H - T - B);
  const svg = h('svg', { class: 'plot', width: W, height: H, viewBox: `0 0 ${W} ${H}`, style: { maxWidth: '100%' } });
  const g = h('g', { class: 'grid' });
  ticks(x0, x1, 6, o.logx).forEach((t) => { g.append(h('line', { x1: X(t), x2: X(t), y1: T, y2: H - B })); svg.append(h('text', { x: X(t), y: H - B + 14, 'text-anchor': 'middle' }, tickfmt(t))); });
  ticks(y0, y1, 5, o.logy).forEach((t) => { g.append(h('line', { x1: L, x2: W - R, y1: Y(t), y2: Y(t) })); svg.append(h('text', { x: L - 5, y: Y(t) + 3, 'text-anchor': 'end' }, tickfmt(t))); });
  svg.prepend(g);
  svg.append(h('rect', { x: L, y: T, width: W - L - R, height: H - T - B, fill: 'none', stroke: '#46505f' }));
  if (o.title) svg.append(h('text', { x: L, y: 15, style: { fontWeight: 600 } }, o.title));
  if (o.xlabel) svg.append(h('text', { x: (L + W - R) / 2, y: H - 6, 'text-anchor': 'middle' }, o.xlabel));
  if (o.ylabel) svg.append(h('text', { x: 12, y: (T + H - B) / 2, 'text-anchor': 'middle', transform: `rotate(-90 12 ${(T + H - B) / 2})` }, o.ylabel));
  const clipId = 'c' + Math.random().toString(36).slice(2);
  svg.append(h('defs', null, h('clipPath', { id: clipId }, h('rect', { x: L, y: T, width: W - L - R, height: H - T - B }))));
  const body = h('g', { 'clip-path': `url(#${clipId})` });
  (o.hlines || []).forEach((l) => body.append(h('line', { x1: L, x2: W - R, y1: Y(l.y), y2: Y(l.y), stroke: l.color || '#8b95a5', 'stroke-dasharray': '4 3' })));
  (o.vlines || []).forEach((l) => body.append(h('line', { x1: X(l.x), x2: X(l.x), y1: T, y2: H - B, stroke: l.color || '#8b95a5', 'stroke-dasharray': '4 3' })));
  ser.forEach((s, k) => {
    const col = s.color || PALETTE[k % PALETTE.length];
    let d = '', pen = false;
    s.x.forEach((x, i) => { const y = s.y[i]; if (!fin(y) || !isFinite(x)) { pen = false; return; } d += (pen ? 'L' : 'M') + X(x).toFixed(1) + ' ' + Y(y).toFixed(1); pen = true; });
    if (!s.points) body.append(h('path', { d, fill: 'none', stroke: col, 'stroke-width': s.width || 1.6, 'stroke-dasharray': s.dash || null }));
    if (s.points || s.x.length < 3) s.x.forEach((x, i) => { if (fin(s.y[i])) body.append(h('circle', { cx: X(x), cy: Y(s.y[i]), r: 2.8, fill: col }, h('title', null, `${s.name}: (${tickfmt(x)}, ${tickfmt(s.y[i])})`))); });
  });
  svg.append(body);
  if (ser.length > 1 || o.legend) {
    let lx0 = L + 8, ly0 = T + 12;
    ser.forEach((s, k) => { const col = s.color || PALETTE[k % PALETTE.length]; svg.append(h('line', { x1: lx0, x2: lx0 + 16, y1: ly0 - 3, y2: ly0 - 3, stroke: col, 'stroke-width': 2, 'stroke-dasharray': s.dash || null })); svg.append(h('text', { x: lx0 + 20, y: ly0 }, s.name)); ly0 += 13; });
  }
  return svg;
}

// ---------------------------------------------------------------- colormaps
const CMAPS = {
  inferno: [[0, 0, 4], [40, 11, 84], [101, 21, 110], [159, 42, 99], [212, 72, 66], [245, 125, 21], [250, 193, 39], [252, 255, 164]],
  rdbu: [[5, 48, 97], [33, 102, 172], [67, 147, 195], [146, 197, 222], [247, 247, 247], [244, 165, 130], [214, 96, 77], [178, 24, 43], [103, 0, 31]],
  viridis: [[68, 1, 84], [70, 50, 127], [54, 92, 141], [39, 127, 142], [31, 161, 135], [74, 194, 109], [159, 218, 58], [253, 231, 37]],
};
export function cmap(name, t) {
  const c = CMAPS[name] || CMAPS.inferno; t = Math.min(1, Math.max(0, isFinite(t) ? t : 0));
  const f = t * (c.length - 1), i = Math.min(c.length - 2, Math.floor(f)), u = f - i;
  return [0, 1, 2].map((k) => Math.round(c[i][k] * (1 - u) + c[i + 1][k] * u));
}

/**
 * heatmap(canvas, {nx, ny, data (row-major, length nx*ny, row j = y index from bottom), cmap, lo, hi, symmetric})
 * Draws into an offscreen image and scales to the canvas (nearest-neighbour off, bilinear by the browser).
 */
export function heatmap(canvas, m) {
  const { nx, ny, data } = m;
  let lo = m.lo, hi = m.hi;
  if (lo === undefined || hi === undefined) {
    let mn = Infinity, mx = -Infinity; for (const v of data) { if (isFinite(v)) { if (v < mn) mn = v; if (v > mx) mx = v; } }
    if (m.symmetric) { const a = Math.max(Math.abs(mn), Math.abs(mx)) || 1; lo = -a; hi = a; } else { lo = mn; hi = mx > mn ? mx : mn + 1; }
  }
  const off = document.createElement('canvas'); off.width = nx; off.height = ny;
  const ctx = off.getContext('2d'); const img = ctx.createImageData(nx, ny);
  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    const v = data[j * nx + i]; const [r, g, b] = cmap(m.cmap || (m.symmetric ? 'rdbu' : 'inferno'), (v - lo) / (hi - lo));
    const p = ((ny - 1 - j) * nx + i) * 4; img.data[p] = r; img.data[p + 1] = g; img.data[p + 2] = b; img.data[p + 3] = 255;
  }
  ctx.putImageData(img, 0, 0);
  const c2 = canvas.getContext('2d'); c2.imageSmoothingEnabled = m.smooth !== false;
  c2.clearRect(0, 0, canvas.width, canvas.height); c2.drawImage(off, 0, 0, canvas.width, canvas.height);
  return { lo, hi };
}

/** Colour bar as a small canvas element. */
export function colorbar(name, lo, hi, { width = 180, label = '' } = {}) {
  const c = h('canvas', { width, height: 10, style: { width: width + 'px', height: '10px', borderRadius: '2px' } });
  const ctx = c.getContext('2d');
  for (let i = 0; i < width; i++) { const [r, g, b] = cmap(name, i / (width - 1)); ctx.fillStyle = `rgb(${r},${g},${b})`; ctx.fillRect(i, 0, 1, 10); }
  return h('div', { class: 'row', style: { gap: '6px', fontSize: '11px', color: 'var(--dim)' } }, tickfmt(lo), c, tickfmt(hi), label);
}

/** Table from rows of objects: cols = [{k, t, num?, d?}] */
export function table(cols, rows, { onclick } = {}) {
  return h('table', null, h('thead', null, h('tr', null, cols.map((c) => h('th', { class: c.num ? 'num' : null }, c.t)))),
    h('tbody', null, rows.map((r) => h('tr', { class: onclick ? 'click' : null, onclick: onclick ? () => onclick(r) : null },
      cols.map((c) => { const v = r[c.k]; return h('td', { class: c.num ? 'num' : c.mono ? 'mono' : null }, c.num && typeof v === 'number' ? tickfmtD(v, c.d) : (v ?? '–')); })))));
}
const tickfmtD = (v, d = 4) => { if (!isFinite(v)) return '–'; const a = Math.abs(v); return a !== 0 && (a >= 1e5 || a < 1e-3) ? v.toExponential(d - 1) : Number(v.toPrecision(d)).toString(); };
