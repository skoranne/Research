// Multi-Dimensional Scale-Out Fabric Animator:
// Live interactive visualization of Dhillon-Karmarkar PG(2,q) Projective-Plane OCS (CRT Folded Torus Z_a x Z_b
// with Baer subplane cosets and 1-hop projective line routing) vs 2D/3D Multi-Hop Torus networks!

const BAER_PALETTE = ['#38bdf8', '#2dd4bf', '#a78bfa', '#fbbf24', '#fb7185', '#34d399', '#f472b6'];

export class ScaleOutAnimator {
  constructor(canvas, onPickNode) {
    this.cv = canvas;
    this.onPickNode = onPickNode;
    this.viz = null;
    this.t = 0;
    this.raf = null;
    this.lastTs = performance.now();
    this.nodeScreenPos = [];

    this.cv.addEventListener('click', (ev) => this._handleClick(ev));
    window.addEventListener('resize', () => this.draw());
    this._loop();
  }

  setViz(viz) {
    this.viz = viz;
    this.t = 0;
    this.draw();
  }

  _loop() {
    const now = performance.now();
    const dt = Math.min(0.05, (now - this.lastTs) / 1000);
    this.lastTs = now;
    this.t = (this.t + dt * 0.42) % 1.0;
    if (this.viz) this.draw();
    this.raf = requestAnimationFrame(() => this._loop());
  }

  _handleClick(ev) {
    if (!this.viz || !this.nodeScreenPos.length || !this.onPickNode) return;
    const r = this.cv.getBoundingClientRect();
    const mx = ev.clientX - r.left, my = ev.clientY - r.top;
    let best = -1, bd = 26;
    for (const p of this.nodeScreenPos) {
      const d = Math.hypot(mx - p.x, my - p.y);
      if (d < bd) { bd = d; best = p.id; }
    }
    if (best >= 0) this.onPickNode(best, ev.shiftKey);
  }

  draw() {
    const cv = this.cv;
    const rect = cv.getBoundingClientRect();
    const W = Math.max(640, rect.width || 960);
    const H = Math.max(360, rect.height || 460);
    const dpr = window.devicePixelRatio || 1;
    if (cv.width !== Math.round(W * dpr) || cv.height !== Math.round(H * dpr)) {
      cv.width = Math.round(W * dpr);
      cv.height = Math.round(H * dpr);
    }
    const g = cv.getContext('2d');
    g.setTransform(dpr, 0, 0, dpr, 0, 0);

    g.fillStyle = '#060a12';
    g.fillRect(0, 0, W, H);

    const v = this.viz;
    if (!v) return;

    this.nodeScreenPos = [];
    const padX = 28, padTop = 52, padBot = 34;

    // Header legend strip
    g.fillStyle = '#0c1424';
    g.fillRect(0, 0, W, 38);
    g.strokeStyle = '#1e2c46';
    g.beginPath(); g.moveTo(0, 38); g.lineTo(W, 38); g.stroke();
    g.font = '700 12px system-ui, sans-serif';
    g.textBaseline = 'middle';
    g.textAlign = 'left';
    g.fillStyle = '#e2e8f0';
    const title = v.kind === 'dk_plane'
      ? `Dhillon–Karmarkar PG(2,${v.q}) OCS (${v.n} Chiplets = ${v.n * 16} Physical Sites · ${v.is_2d_torus ? `Folded Torus Z${v.rows}×Z${v.cols}` : `Cyclic Plane Z${v.n}`})`
      : v.kind === 'torus_3d'
        ? `3D Torus 4×4×4 (64 Chiplets = 1,024 Sites · 4 Stacked Z-Planes)`
        : `2D Torus 8×8 (64 Chiplets = 1,024 Sites · Periodic N/S & E/W Wrap Links)`;
    g.fillText(title, 16, 19);

    g.textAlign = 'right';
    g.font = '600 11px ui-monospace, monospace';
    g.fillStyle = '#94a3b8';
    g.fillText('Click node = Dst · Shift+Click = Src', W - 16, 19);

    if (v.kind === 'dk_plane') {
      this._drawDKPlane(g, v, W, H, padX, padTop, padBot);
    } else if (v.kind === 'torus_3d') {
      this._drawTorus3D(g, v, W, H, padX, padTop, padBot);
    } else {
      this._drawTorus2D(g, v, W, H, padX, padTop, padBot);
    }
  }

  _drawDKPlane(g, v, W, H, padX, padTop, padBot) {
    const pos = new Map();
    const drawW = W - padX * 2;
    const drawH = H - padTop - padBot;

    if (v.is_2d_torus) {
      // Plot points on the CRT folded torus grid Z_rows x Z_cols
      const cellW = drawW / v.cols;
      const cellH = drawH / v.rows;
      // Draw faint torus grid lines
      g.strokeStyle = 'rgba(56, 189, 248, 0.08)';
      g.lineWidth = 1;
      for (let r = 0; r < v.rows; r++) {
        const y = padTop + (r + 0.5) * cellH;
        g.beginPath(); g.moveTo(padX + cellW * 0.3, y); g.lineTo(W - padX - cellW * 0.3, y); g.stroke();
      }
      for (let c = 0; c < v.cols; c++) {
        const x = padX + (c + 0.5) * cellW;
        g.beginPath(); g.moveTo(x, padTop + cellH * 0.3); g.lineTo(x, H - padBot - cellH * 0.3); g.stroke();
      }
      for (const nd of v.nodes) {
        const x = padX + (nd.c + 0.5) * cellW;
        const y = padTop + (nd.r + 0.5) * cellH;
        pos.set(nd.id, { x, y, nd });
        this.nodeScreenPos.push({ id: nd.id, x, y });
      }
    } else {
      // Cyclic plane ring Z_n (e.g., Palomar PG(2,5) n=31)
      const cx = W / 2, cy = padTop + drawH / 2;
      const rx = Math.min(drawW * 0.44, 380), ry = Math.min(drawH * 0.43, 175);
      g.beginPath(); g.ellipse(cx, cy, rx, ry, 0, 0, Math.PI * 2);
      g.strokeStyle = 'rgba(56, 189, 248, 0.14)'; g.lineWidth = 1.5; g.stroke();
      for (const nd of v.nodes) {
        const ang = (nd.id / v.n) * Math.PI * 2 - Math.PI / 2;
        const x = cx + Math.cos(ang) * rx;
        const y = cy + Math.sin(ang) * ry;
        pos.set(nd.id, { x, y, nd });
        this.nodeScreenPos.push({ id: nd.id, x, y });
      }
    }

    // 1. Draw amber dashed MULTI-HOP TORUS path for comparison!
    const tpath = v.torus_path || [];
    if (tpath.length >= 2) {
      g.save();
      g.strokeStyle = 'rgba(251, 191, 36, 0.72)';
      g.lineWidth = 2.4;
      g.setLineDash([6, 5]);
      for (let i = 0; i < tpath.length - 1; i++) {
        const a = pos.get(tpath[i]), b = pos.get(tpath[i + 1]);
        if (!a || !b) continue;
        g.beginPath(); g.moveTo(a.x, a.y); g.lineTo(b.x, b.y); g.stroke();
      }
      g.restore();
      // Animated amber torus packet (moves slowly hop-by-hop)
      const segF = this.t * (tpath.length - 1);
      const si = Math.min(tpath.length - 2, Math.floor(segF));
      const sf = segF - si;
      const pa = pos.get(tpath[si]), pb = pos.get(tpath[si + 1]);
      if (pa && pb) this._photon(g, pa.x, pa.y, pb.x, pb.y, sf, '#fbbf24', 4.5);
    }

    // 2. Highlight ALL q+1 points on the unique Dhillon-Karmarkar projective line L_k!
    const hub = pos.get(v.hub_line);
    const lpts = v.line_points || [];
    if (hub) {
      for (const ptId of lpts) {
        const p = pos.get(ptId);
        if (!p || ptId === v.hub_line) continue;
        g.beginPath(); g.moveTo(p.x, p.y); g.lineTo(hub.x, hub.y);
        g.strokeStyle = 'rgba(167, 139, 250, 0.32)';
        g.lineWidth = 1.6;
        g.stroke();
      }
    }

    // 3. Bright 1-HOP Dhillon-Karmarkar optical path: src -> Hub L_k -> dst!
    const pSrc = pos.get(v.src), pDst = pos.get(v.dst);
    if (pSrc && pDst && hub) {
      g.save();
      g.strokeStyle = '#34d399';
      g.lineWidth = 3.2;
      g.beginPath();
      g.moveTo(pSrc.x, pSrc.y);
      g.quadraticCurveTo(hub.x, hub.y, pDst.x, pDst.y);
      g.stroke();
      g.restore();

      // Fast 1-hop photon flying from src -> hub -> dst (twice as fast visually to illustrate 1-hop vs multi-hop!)
      const p1 = (this.t * 1.8) % 1.0;
      const qx = (1 - p1) * (1 - p1) * pSrc.x + 2 * (1 - p1) * p1 * hub.x + p1 * p1 * pDst.x;
      const qy = (1 - p1) * (1 - p1) * pSrc.y + 2 * (1 - p1) * p1 * hub.y + p1 * p1 * pDst.y;
      g.beginPath(); g.arc(qx, qy, 6, 0, Math.PI * 2); g.fillStyle = '#ffffff'; g.fill();
      g.beginPath(); g.arc(qx, qy, 12, 0, Math.PI * 2); g.fillStyle = 'rgba(52, 211, 153, 0.45)'; g.fill();
    }

    // 4. Draw all chiplets (colored by Baer subplane coset if square q!)
    const rad = v.n > 50 ? 11 : 17;
    for (const nd of v.nodes) {
      const p = pos.get(nd.id);
      if (!p) continue;
      const isSrc = nd.id === v.src, isDst = nd.id === v.dst, isHub = nd.id === v.hub_line;
      const baerCol = BAER_PALETTE[nd.baer % BAER_PALETTE.length];

      g.beginPath();
      g.arc(p.x, p.y, isSrc || isDst ? rad + 3 : rad, 0, Math.PI * 2);
      g.fillStyle = isSrc ? '#0284c7' : isDst ? '#059669' : isHub ? '#4c1d95' : (nd.on_line ? '#1e1b4b' : '#0f172a');
      g.fill();
      g.strokeStyle = isSrc ? '#7dd3fc' : isDst ? '#6ee7b7' : isHub ? '#e879f9' : (nd.on_line ? '#a78bfa' : baerCol);
      g.lineWidth = isSrc || isDst || isHub ? 2.6 : (nd.on_line ? 2.0 : 1.2);
      g.stroke();

      g.fillStyle = '#f8fafc';
      g.font = `700 ${v.n > 50 ? 9 : 11}px ui-monospace, monospace`;
      g.textAlign = 'center';
      g.textBaseline = 'middle';
      g.fillText(String(nd.id), p.x, p.y);
      if (isSrc || isDst || isHub) {
        g.font = '800 9px ui-monospace, monospace';
        g.fillStyle = isSrc ? '#7dd3fc' : isDst ? '#6ee7b7' : '#e879f9';
        g.fillText(isSrc ? 'SRC' : isDst ? 'DST' : `HUB L${v.hub_line}`, p.x, p.y - rad - 8);
      }
    }

    // Legend footer
    g.textAlign = 'left';
    g.font = '600 11px ui-monospace, monospace';
    g.fillStyle = '#34d399';
    g.fillText(`● Green Arc = Dhillon–Karmarkar 1-Hop OCS (${v.dk_il_dB} dB, Line L${v.hub_line})`, 16, H - 14);
    g.fillStyle = '#fbbf24';
    g.fillText(`--- Amber = Multi-Hop Torus (${v.torus_hops} hops, ${v.torus_il_dB} dB)`, Math.min(W * 0.52, 470), H - 14);
  }

  _drawTorus2D(g, v, W, H, padX, padTop, padBot) {
    const pos = new Map();
    const cellW = (W - padX * 2) / 8;
    const cellH = (H - padTop - padBot) / 8;

    // Grid edges
    g.strokeStyle = 'rgba(56, 189, 248, 0.14)';
    g.lineWidth = 1.2;
    for (let r = 0; r < 8; r++) {
      const y = padTop + (r + 0.5) * cellH;
      g.beginPath(); g.moveTo(padX + cellW * 0.3, y); g.lineTo(W - padX - cellW * 0.3, y); g.stroke();
    }
    for (let c = 0; c < 8; c++) {
      const x = padX + (c + 0.5) * cellW;
      g.beginPath(); g.moveTo(x, padTop + cellH * 0.3); g.lineTo(x, H - padBot - cellH * 0.3); g.stroke();
    }
    for (const nd of v.nodes) {
      const x = padX + (nd.c + 0.5) * cellW;
      const y = padTop + (nd.r + 0.5) * cellH;
      pos.set(nd.id, { x, y });
      this.nodeScreenPos.push({ id: nd.id, x, y });
    }
    this._drawMultiHopPathAndNodes(g, v, pos, 13, W, H);
  }

  _drawTorus3D(g, v, W, H, padX, padTop, padBot) {
    // 4 stacked 4x4 planes side-by-side (Z = 0, 1, 2, 3) with vertical/horizontal wrap edges
    const pos = new Map();
    const planeW = (W - padX * 2 - 36) / 4;
    const planeH = H - padTop - padBot - 24;

    for (let z = 0; z < 4; z++) {
      const px = padX + z * (planeW + 12);
      const py = padTop + 18;
      g.fillStyle = '#0b1220';
      g.strokeStyle = '#24324d';
      g.lineWidth = 1.3;
      g.fillRect(px, py, planeW, planeH);
      g.strokeRect(px, py, planeW, planeH);
      g.fillStyle = '#94a3b8';
      g.font = '700 11px ui-monospace, monospace';
      g.textAlign = 'center';
      g.fillText(`Z-Layer ${z} (16 chiplets)`, px + planeW / 2, padTop + 8);

      const cw = planeW / 4, ch = planeH / 4;
      for (let r = 0; r < 4; r++) {
        for (let c = 0; c < 4; c++) {
          const id = z * 16 + r * 4 + c;
          const x = px + (c + 0.5) * cw;
          const y = py + (r + 0.5) * ch;
          pos.set(id, { x, y });
          this.nodeScreenPos.push({ id, x, y });
        }
      }
    }
    this._drawMultiHopPathAndNodes(g, v, pos, 11, W, H);
  }

  _drawMultiHopPathAndNodes(g, v, pos, rad, W, H) {
    const path = v.torus_path || [];
    if (path.length >= 2) {
      g.strokeStyle = '#fbbf24';
      g.lineWidth = 2.8;
      for (let i = 0; i < path.length - 1; i++) {
        const a = pos.get(path[i]), b = pos.get(path[i + 1]);
        if (!a || !b) continue;
        g.beginPath(); g.moveTo(a.x, a.y); g.lineTo(b.x, b.y); g.stroke();
      }
      const segF = this.t * (path.length - 1);
      const si = Math.min(path.length - 2, Math.floor(segF));
      const pa = pos.get(path[si]), pb = pos.get(path[si + 1]);
      if (pa && pb) this._photon(g, pa.x, pa.y, pb.x, pb.y, segF - si, '#fbbf24', 5.5);
    }
    const inPath = new Set(path);
    for (const nd of v.nodes) {
      const p = pos.get(nd.id);
      if (!p) continue;
      const isSrc = nd.id === v.src, isDst = nd.id === v.dst;
      g.beginPath(); g.arc(p.x, p.y, isSrc || isDst ? rad + 2.5 : rad, 0, Math.PI * 2);
      g.fillStyle = isSrc ? '#0284c7' : isDst ? '#059669' : (inPath.has(nd.id) ? '#422006' : '#0f172a');
      g.fill();
      g.strokeStyle = isSrc ? '#7dd3fc' : isDst ? '#6ee7b7' : (inPath.has(nd.id) ? '#fbbf24' : '#334155');
      g.lineWidth = isSrc || isDst ? 2.4 : 1.2;
      g.stroke();
      g.fillStyle = '#e2e8f0';
      g.font = `700 ${rad < 12 ? 8.5 : 10}px ui-monospace, monospace`;
      g.textAlign = 'center'; g.textBaseline = 'middle';
      g.fillText(String(nd.id), p.x, p.y);
    }
    g.textAlign = 'left';
    g.font = '600 11px ui-monospace, monospace';
    g.fillStyle = '#fbbf24';
    g.fillText(`Multi-Hop Torus Path: ${v.torus_hops} optical seam hops (${v.torus_il_dB} dB)  vs  Dhillon–Karmarkar PG(2,8) OCS: 1 hop (~0.31 dB)`, 16, H - 14);
  }

  _photon(g, x0, y0, x1, y1, prog, col, r) {
    const px = x0 + (x1 - x0) * prog, py = y0 + (y1 - y0) * prog;
    g.beginPath(); g.arc(px, py, r, 0, Math.PI * 2); g.fillStyle = '#fff'; g.fill();
    g.beginPath(); g.arc(px, py, r * 2, 0, Math.PI * 2); g.fillStyle = col; g.globalAlpha = 0.4; g.fill(); g.globalAlpha = 1;
  }
}
