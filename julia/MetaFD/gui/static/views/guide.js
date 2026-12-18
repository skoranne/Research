// User guide: step-by-step worked designs, one Markdown chapter per file in static/guide/<NN>_<topic>.md (listed by
// GET /api/guide/list, sorted by number; images in static/guide/img/). The Markdown is parsed here by a small, safe
// parser into a block / inline tree and built with h() (text nodes only: chapter text is never assigned to innerHTML).
// Supported: # headings, paragraphs, **bold**, *em* / _em_, `code`, fenced code, - / 1. lists (nested by indent),
// | tables |, > quotes, ---, ![alt](img/x.png) images, [text](url) links. Links: #/<view>[?...] opens a studio page,
// NN_topic.md opens another chapter, http(s) opens a new tab; anything else is shown as plain text.
// A fenced block ```studio-structure [page]``` holds a structure document (gui/SCHEMA.md): the page shows a card with
// "Load into the studio" (store.set) and "Load and open <page>".
// URL: #/guide?ch=<id>   #/guide?selftest=1 renders every chapter and reports problems in <pre id="guide-selftest">.
//      #/guide?ch=<id>&load=<k> loads the k-th (1-based) studio-structure block of the chapter and opens its page
//      (a deep link to a worked design; used for the guide's screenshots).
import * as app from '../app.js';

// ---------------------------------------------------------------- parser (pure; no DOM)
const LI = /^(\s*)([-*+]|\d{1,3}[.)])\s+(.*)$/;
const FENCE = /^\s*```(.*)$/;
const indentOf = (l) => l.match(/^\s*/)[0].replace(/\t/g, '    ').length;
const isTableSep = (l) => /^\s*\|?\s*:?-{3,}:?\s*(\|\s*:?-{3,}:?\s*)*\|?\s*$/.test(l || '');
const isBlockStart = (l) => /^\s*(#{1,6}\s|```|>|\|)/.test(l) || LI.test(l) || /^\s*(-{3,}|\*{3,})\s*$/.test(l);

/** Split a table row into cells (pipes inside `code` and \| do not split). */
export function splitRow(l) {
  let s = l.trim();
  if (s.startsWith('|')) s = s.slice(1);
  if (s.endsWith('|') && !s.endsWith('\\|')) s = s.slice(0, -1);
  const cells = []; let cur = '', code = false;
  for (let i = 0; i < s.length; i++) {
    const c = s[i];
    if (c === '\\' && s[i + 1] === '|') { cur += '|'; i++; continue; }
    if (c === '`') code = !code;
    if (c === '|' && !code) { cells.push(cur.trim()); cur = ''; continue; }
    cur += c;
  }
  cells.push(cur.trim());
  return cells;
}

/** Inline Markdown -> [{t: text|code|b|i|a|img|br, ...}] */
export function parseInline(s) {
  const out = []; let buf = '';
  const flush = () => { if (buf) { out.push({ t: 'text', v: buf }); buf = ''; } };
  const word = (c) => /[\p{L}\p{N}]/u.test(c || '');
  let i = 0;
  while (i < s.length) {
    const c = s[i], rest = s.slice(i);
    let m;
    if (c === '\\' && i + 1 < s.length && /[\\`*_[\]()#|!<>-]/.test(s[i + 1])) { buf += s[i + 1]; i += 2; continue; }
    if (c === '`') {
      const j = s.indexOf('`', i + 1);
      if (j > i) { flush(); out.push({ t: 'code', v: s.slice(i + 1, j) }); i = j + 1; continue; }
    }
    if (c === '!' && (m = /^!\[([^\]]*)\]\(\s*([^)\s]+)(?:\s+"[^"]*")?\s*\)/.exec(rest))) { flush(); out.push({ t: 'img', alt: m[1], src: m[2] }); i += m[0].length; continue; }
    if (c === '[' && (m = /^\[((?:[^[\]]|\[[^\]]*\])*)\]\(\s*([^)\s]+)\s*\)/.exec(rest))) { flush(); out.push({ t: 'a', href: m[2], kids: parseInline(m[1]) }); i += m[0].length; continue; }
    if (c === '*' && s[i + 1] === '*') {
      const j = s.indexOf('**', i + 2);
      if (j > i + 2) { flush(); out.push({ t: 'b', kids: parseInline(s.slice(i + 2, j)) }); i = j + 2; continue; }
    }
    if ((c === '*' || c === '_') && s[i + 1] && s[i + 1] !== ' ' && s[i + 1] !== c && !(c === '_' && word(s[i - 1]))) {
      let j = i + 1;
      while ((j = s.indexOf(c, j)) > 0) {
        if (s[j - 1] !== ' ' && !(c === '_' && word(s[j + 1])) && s[j + 1] !== c) break;
        j++;
      }
      if (j > i + 1) { flush(); out.push({ t: 'i', kids: parseInline(s.slice(i + 1, j)) }); i = j + 1; continue; }
    }
    buf += c; i++;
  }
  flush();
  return out;
}

/** Markdown text -> {blocks, warnings}. Blocks: h, p, code, list, table, quote, hr. */
export function parseMarkdown(text) {
  const warnings = [];
  const blocks = parseBlocks(String(text).replace(/\r\n?/g, '\n').split('\n'), warnings, 0);
  return { blocks, warnings };
}

function parseBlocks(lines, warnings, depth) {
  const blocks = []; let i = 0;
  if (depth > 12) { warnings.push('nesting deeper than 12 levels'); return blocks; }
  while (i < lines.length) {
    const l = lines[i];
    let m;
    if (!l.trim()) { i++; continue; }
    if ((m = FENCE.exec(l))) {
      const info = m[1].trim(); const body = []; i++;
      let closed = false;
      while (i < lines.length) { if (/^\s*```\s*$/.test(lines[i])) { closed = true; i++; break; } body.push(lines[i]); i++; }
      if (!closed) warnings.push(`unclosed code fence (${info || 'no language'})`);
      const [lang, ...args] = info.split(/\s+/);
      blocks.push({ t: 'code', lang: lang || '', args, text: body.join('\n') });
      continue;
    }
    if ((m = /^(#{1,6})\s+(.*?)\s*#*\s*$/.exec(l))) { blocks.push({ t: 'h', level: m[1].length, text: m[2], inl: parseInline(m[2]) }); i++; continue; }
    if (/^\s*(-{3,}|\*{3,}|_{3,})\s*$/.test(l)) { blocks.push({ t: 'hr' }); i++; continue; }
    if (/^\s*>/.test(l)) {
      const q = [];
      while (i < lines.length && /^\s*>/.test(lines[i])) { q.push(lines[i].replace(/^\s*>\s?/, '')); i++; }
      blocks.push({ t: 'quote', blocks: parseBlocks(q, warnings, depth + 1) });
      continue;
    }
    if (/^\s*\|/.test(l) && isTableSep(lines[i + 1])) {
      const head = splitRow(l), sep = splitRow(lines[i + 1]);
      const align = sep.map((c) => (/^:-+:$/.test(c) ? 'center' : /-:$/.test(c) ? 'right' : null));
      const rows = []; i += 2;
      while (i < lines.length && /^\s*\|/.test(lines[i])) {
        const r = splitRow(lines[i]);
        if (r.length !== head.length) warnings.push(`table row has ${r.length} cells, header has ${head.length}: ${lines[i].slice(0, 60)}`);
        rows.push(r.map(parseInline)); i++;
      }
      blocks.push({ t: 'table', head: head.map(parseInline), align, rows });
      continue;
    }
    if ((m = LI.exec(l))) { const r = parseList(lines, i, warnings, depth); blocks.push(r.block); i = r.next; continue; }
    // paragraph: until a blank line or the start of another block
    const p = [l.trim()]; i++;
    while (i < lines.length && lines[i].trim() && !isBlockStart(lines[i])) { p.push(lines[i].trim()); i++; }
    const txt = p.join(' ');
    blocks.push({ t: 'p', text: txt, inl: parseInline(txt) });
  }
  return blocks;
}

function parseList(lines, i, warnings, depth) {
  const m0 = LI.exec(lines[i]);
  const base = indentOf(lines[i]); const ordered = /\d/.test(m0[2]);
  const start = ordered ? parseInt(m0[2], 10) : 1;
  const items = []; let cur = null;
  while (i < lines.length) {
    const l = lines[i];
    if (!l.trim()) {
      let j = i + 1; while (j < lines.length && !lines[j].trim()) j++;
      if (j < lines.length && cur && (indentOf(lines[j]) > base || (LI.test(lines[j]) && indentOf(lines[j]) === base && /\d/.test(LI.exec(lines[j])[2]) === ordered))) {
        if (indentOf(lines[j]) > base) cur.sub.push('');
        i = j; continue;
      }
      break;
    }
    const m = LI.exec(l); const ind = indentOf(l);
    if (m && ind === base && /\d/.test(m[2]) === ordered) { cur = { text: [m[3]], sub: [] }; items.push(cur); i++; continue; }
    if (m && ind <= base) break;                                       // a sibling list of the other kind
    if (ind > base && cur) {
      if (!cur.sub.length && !m && !FENCE.test(l) && !/^\s*\|/.test(l)) cur.text.push(l.trim());
      else cur.sub.push(l);
      i++; continue;
    }
    if (cur && !isBlockStart(l)) { cur.text.push(l.trim()); i++; continue; }   // lazy continuation
    break;
  }
  const block = { t: 'list', ordered, start, items: items.map((it) => {
    const sub = it.sub;
    const ind = Math.min(...sub.filter((x) => x.trim()).map(indentOf), 1e9);
    const txt = it.text.join(' ');
    return { text: txt, inl: parseInline(txt), sub: sub.length ? parseBlocks(sub.map((x) => x.replace(/\t/g, '    ').slice(Math.min(ind, indentOf(x)))), warnings, depth + 1) : [] };
  }) };
  return { block, next: i };
}

// ---------------------------------------------------------------- link / image policy (pure)
const IMG_RE = /^(?:\.\/)?img\/[A-Za-z0-9][A-Za-z0-9_.-]*\.(?:png|jpe?g|svg|gif|webp)$/;
const CH_RE = /^(?:\.\/)?(\d{2}_[A-Za-z0-9][A-Za-z0-9_-]*)\.md(?:#[\w-]*)?$/;
/** Classify a link target: {kind: view|chapter|external|bad, view?, href?} */
export function classifyLink(href, views) {
  let m;
  if ((m = /^#\/(\w+)(?:\?[\w%.,=&+-]*)?$/.exec(href))) return views && !views.has(m[1]) ? { kind: 'bad', why: `no studio page '${m[1]}'` } : { kind: 'view', view: m[1], href };
  if ((m = CH_RE.exec(href))) return { kind: 'chapter', id: m[1], href: '#/guide?ch=' + m[1] };
  if (/^https?:\/\/[^\s<>"]+$/.test(href)) return { kind: 'external', href };
  return { kind: 'bad', why: `unsupported link target ${href}` };
}
export const imageSrc = (src) => (IMG_RE.test(src) ? 'guide/' + src.replace(/^\.\//, '') : null);

/** Structure-block check (client side): JSON object with a schema, source and layers. Returns an error string or null. */
export function checkStructureBlock(text) {
  let s;
  try { s = JSON.parse(text); } catch (e) { return 'studio-structure block is not valid JSON: ' + e.message; }
  if (!s || typeof s !== 'object' || Array.isArray(s)) return 'studio-structure block must be a JSON object';
  if (s.schema !== 'metafd-structure/1') return 'studio-structure block: schema must be "metafd-structure/1"';
  if (!s.source || !Array.isArray(s.layers) || !s.layers.length) return 'studio-structure block needs source and layers';
  return null;
}

// ---------------------------------------------------------------- page
export function create(root) {
  const views = new Set(app.VIEWS.filter((v) => v.id).map((v) => v.id));
  const left = app.h('div', { class: 'left guide-left', style: { width: '270px' } });
  const doc = app.h('div', { class: 'guide-doc' });
  const right = app.h('div', { class: 'tabbody guide-right' }, doc);
  root.append(app.h('div', { class: 'split' }, left, app.h('div', { class: 'right' }, right)));
  let chapters = [], cur = null;

  async function loadList() {
    try { chapters = (await app.api('/api/guide/list')).chapters; } catch (e) { chapters = []; app.toast(e.message); }
  }
  function renderLeft() {
    const { h, clear } = app;
    clear(left).append(h('h2', null, 'User guide'),
      h('div', { class: 'note' }, 'Worked designs done with this studio. Every number quoted is replayed by the regression suite (gui/test/t_guide_*.jl).'),
      h('div', { class: 'guide-toc' }, chapters.map((c) => h('a', { href: '#/guide?ch=' + c.id, class: 'guide-ch' + (cur && cur.id === c.id ? ' active' : ''), 'data-ch': c.id },
        h('span', { class: 'guide-num' }, String(c.num).padStart(2, '0')), h('span', null, c.title)))),
      chapters.length ? null : h('div', { class: 'empty' }, 'no chapters in gui/static/guide/'));
  }

  // ---- rendering of the tree with h(); warnings collected in ctx.warn
  function renderBlocks(blocks, ctx) {
    const { h } = app;
    return blocks.map((b) => {
      switch (b.t) {
        case 'h': {
          const el = h('h' + Math.min(6, b.level), { class: 'guide-h' }, renderInline(b.inl, ctx));
          if (b.level === 2) ctx.toc.push({ text: b.text, el });
          return el;
        }
        case 'p':
          if (b.inl.length === 1 && b.inl[0].t === 'img') return figure(b.inl[0], ctx);
          return h('p', null, renderInline(b.inl, ctx));
        case 'hr': return h('hr');
        case 'quote': return h('blockquote', { class: 'guide-quote' }, renderBlocks(b.blocks, ctx));
        case 'list': return h(b.ordered ? 'ol' : 'ul', b.ordered && b.start !== 1 ? { start: b.start } : null,
          b.items.map((it) => h('li', null, renderInline(it.inl, ctx), renderBlocks(it.sub, ctx))));
        case 'table': return h('div', { class: 'guide-tablewrap' }, h('table', { class: 'guide-table' },
          h('thead', null, h('tr', null, b.head.map((c, k) => h('th', { style: b.align[k] ? { textAlign: b.align[k] } : null }, renderInline(c, ctx))))),
          h('tbody', null, b.rows.map((r) => h('tr', null, r.map((c, k) => h('td', { style: b.align[k] ? { textAlign: b.align[k] } : null }, renderInline(c, ctx))))))));
        case 'code': return b.lang === 'studio-structure' ? structureCard(b, ctx) : h('pre', { class: 'code guide-code', 'data-lang': b.lang || null }, b.text);
        default: ctx.warn.push('unknown block ' + b.t); return null;
      }
    });
  }
  function renderInline(nodes, ctx) {
    const { h } = app;
    return nodes.map((n) => {
      switch (n.t) {
        case 'text': return n.v;
        case 'code': return h('code', { class: 'guide-ic' }, n.v);
        case 'b': return h('b', null, renderInline(n.kids, ctx));
        case 'i': return h('em', null, renderInline(n.kids, ctx));
        case 'img': { const src = imageSrc(n.src); if (!src) { ctx.warn.push('image outside static/guide/img: ' + n.src); return h('span', { class: 'guide-bad' }, `[image ${n.src}]`); }
          ctx.images.push(src); return h('img', { class: 'guide-inlineimg', src, alt: n.alt }); }
        case 'a': {
          const c = classifyLink(n.href, views);
          ctx.links.push({ href: n.href, kind: c.kind });
          if (c.kind === 'bad') { ctx.warn.push(c.why); return h('span', { class: 'guide-bad', title: c.why }, renderInline(n.kids, ctx)); }
          if (c.kind === 'external') return h('a', { href: c.href, target: '_blank', rel: 'noopener noreferrer' }, renderInline(n.kids, ctx));
          return h('a', { href: c.href, class: c.kind === 'view' ? 'guide-viewlink' : null }, renderInline(n.kids, ctx));
        }
        default: ctx.warn.push('unknown inline ' + n.t); return null;
      }
    });
  }
  function figure(img, ctx) {
    const { h } = app;
    const src = imageSrc(img.src);
    if (!src) { ctx.warn.push('image outside static/guide/img: ' + img.src); return h('p', { class: 'guide-bad' }, `[image ${img.src}]`); }
    ctx.images.push(src);
    const el = h('img', { src, alt: img.alt, loading: 'lazy' });
    el.addEventListener('error', () => { ctx.warn.push('image failed to load: ' + src); el.replaceWith(h('div', { class: 'guide-bad' }, `[missing image ${img.src}]`)); });
    return h('figure', { class: 'guide-fig' }, el, img.alt ? h('figcaption', null, img.alt) : null);
  }
  function structureCard(b, ctx) {
    const { h, store, toast, go } = app;
    const err = checkStructureBlock(b.text);
    ctx.blocks.push({ ok: !err });
    if (err) { ctx.warn.push(err); return h('div', { class: 'err' }, err); }
    const s = JSON.parse(b.text);
    const target = b.args.find((a) => views.has(a)) || 'structure';
    const tlabel = (app.VIEWS.find((v) => v.id === target) || {}).label || target;
    const load = (open) => { store.set(JSON.parse(b.text), 'guide'); toast(`structure “${s.name || 'unnamed'}” loaded into the studio`, 'success'); if (open) go(target); };
    const p = s.pattern || {};
    return h('div', { class: 'card guide-struct' },
      h('div', { class: 'row' }, h('span', { class: 'badge info' }, 'design'), h('b', null, s.name || 'structure'),
        h('span', { class: 'dim' }, `${p.type || 'none'} · λ = ${s.source.lambda_um} µm · ${s.layers.map((L) => `${typeof L.material === 'string' ? L.material : 'const'} ${L.thickness_um} µm`).join(' / ')} on ${typeof s.substrate === 'string' ? s.substrate : 'const'}`)),
      h('div', { class: 'row' }, h('button', { class: 'primary small', onclick: () => load(true) }, `Load and open ${tlabel}`),
        h('button', { class: 'small', onclick: () => load(false) }, 'Load into the studio')),
      h('details', null, h('summary', { class: 'dim' }, 'structure document (JSON)'), h('pre', { class: 'code guide-code' }, b.text)));
  }

  function renderChapter(c, el) {
    const { h, clear } = app;
    const ctx = { warn: [], links: [], images: [], blocks: [], toc: [] };
    let parsed;
    try {
      parsed = parseMarkdown(c.text);
      ctx.warn.push(...parsed.warnings);
      clear(el).append(renderBlocks(parsed.blocks, ctx));
    } catch (e) {
      ctx.warn.push('render failed: ' + (e.stack || e));
      clear(el).append(h('div', { class: 'err' }, 'chapter failed to render: ' + (e.message || e)));
    }
    return ctx;
  }

  async function showChapter(id) {
    const { h, clear, api } = app;
    const pick = chapters.find((c) => c.id === id) || chapters[0];
    if (!pick) { clear(doc).append(h('div', { class: 'empty' }, 'No guide chapters found.')); return; }
    try {
      cur = await api('/api/guide/chapter?id=' + encodeURIComponent(pick.id));
    } catch (e) { clear(doc).append(h('div', { class: 'err' }, e.message)); return; }
    const body = h('div', { class: 'guide-body' });
    const ctx = renderChapter(cur, body);
    const k = chapters.findIndex((c) => c.id === cur.id);
    const nav = h('div', { class: 'row guide-nav' },
      k > 0 ? h('a', { href: '#/guide?ch=' + chapters[k - 1].id }, '← ' + chapters[k - 1].title) : h('span'),
      k < chapters.length - 1 ? h('a', { href: '#/guide?ch=' + chapters[k + 1].id, style: { marginLeft: 'auto' } }, chapters[k + 1].title + ' →') : null);
    const toc = ctx.toc.length > 2 ? h('div', { class: 'guide-intoc' }, ctx.toc.map((t) => h('button', { class: 'small', onclick: () => t.el.scrollIntoView({ behavior: 'smooth', block: 'start' }) }, t.text))) : null;
    clear(doc).append(toc, body,
      ctx.warn.length ? h('div', { class: 'wv-warn guide-warn' }, 'Chapter problems: ' + ctx.warn.join(' · ')) : null, nav);
    right.scrollTop = 0;
    renderLeft();
  }

  async function loadBlock(id, k) {
    try {
      const c = await app.api('/api/guide/chapter?id=' + encodeURIComponent(id));
      const bl = [];
      const walk = (bs) => bs.forEach((b) => { if (b.t === 'code' && b.lang === 'studio-structure') bl.push(b); if (b.t === 'list') b.items.forEach((it) => walk(it.sub)); if (b.t === 'quote') walk(b.blocks); });
      walk(parseMarkdown(c.text).blocks);
      const b = bl[k - 1];
      if (!b || checkStructureBlock(b.text)) { app.toast(`chapter ${id} has no valid design block ${k}`); return false; }
      app.store.set(JSON.parse(b.text), 'guide');
      app.go(b.args.find((a) => views.has(a)) || 'structure');
      return true;
    } catch (e) { app.toast(e.message); return false; }
  }

  async function selftest() {
    const { h, clear, api } = app;
    const report = { chapters: [], ok: true };
    for (const c of chapters) {
      let r;
      try {
        const full = await api('/api/guide/chapter?id=' + encodeURIComponent(c.id));
        const el = h('div');
        const ctx = renderChapter(full, el);
        r = { id: c.id, ok: ctx.warn.length === 0, warnings: ctx.warn, links: ctx.links.length, images: ctx.images.length, structures: ctx.blocks.length,
          headings: el.querySelectorAll('h1,h2,h3').length, text_chars: el.textContent.length };
      } catch (e) { r = { id: c.id, ok: false, warnings: [String(e.message || e)] }; }
      report.ok = report.ok && r.ok;
      report.chapters.push(r);
    }
    clear(doc).append(h('h2', null, 'Guide self-test'), h('pre', { id: 'guide-selftest', class: 'code' }, JSON.stringify(report, null, 1)));
  }

  return {
    async show(p = {}) {
      await loadList();
      renderLeft();
      if (p.selftest) { await selftest(); return; }
      if (p.ch && p.load) { if (await loadBlock(p.ch, Number(p.load))) return; }
      await showChapter(p.ch || (cur && cur.id) || (chapters[0] && chapters[0].id));
    },
    context() { return cur ? app.h('span', null, 'guide ', app.h('b', null, cur.title)) : null; },
  };
}
