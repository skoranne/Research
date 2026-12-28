// PRAMATRA Photonic PIC-ASIC Operational-Semantics Live Canvas Animator
// Supports BOTH:
//   Mode A: Native 4x4 Die (16 sites s0..s15, 24 NN link tiles or Palomar PG-OCS crossbar)
//   Mode B: Scale-Out 4 x (4x4) Quad-Chiplet Cluster (64 sites s0..s63 across C0..C3 interconnected via
//           2x2 Optical Torus Seams OR Central Dhillon-Karmarkar PG(2,q) Optical Circuit Switch!)

const INNER_LOCAL = new Set([5, 6, 9, 10]);

export class PramatraAnimator {
  constructor(chipCanvas, waveCanvas, callbacks = {}) {
    this.cv = chipCanvas;
    this.wv = waveCanvas;
    this.cb = callbacks;

    this.events = [];
    this.totalCycles = 1;
    this.curCycle = 0;
    this.playing = false;
    this.speed = 1.0;
    this.lastTs = 0;
    this.rafId = null;

    this.mode = 'qasm';        // 'qasm' | 'qec'
    this.scaleMode = 'native_4x4'; // 'native_4x4' | 'cluster_64'
    this.nSites = 16;
    this.topology = 'grid4x4';
    this.fusion = 'direct50';
    this.qlabelsBySite = new Array(16).fill('');
    this.siteRoles = {};
    this.qecData = null;

    this._bindWaveScrub();
    window.addEventListener('resize', () => this.draw());
  }

  loadCompileResult(data) {
    this.mode = 'qasm';
    this.qecData = null;
    this.scaleMode = data.scale_mode || 'native_4x4';
    this.nSites = data.n_sites || (this.scaleMode === 'cluster_64' ? 64 : 16);
    this.topology = data.stage3_map_route.topology;
    this.fusion = data.stage5_pic_control.fusion;
    this.events = data.stage5_pic_control.events || [];
    this.totalCycles = Math.max(1, data.stage5_pic_control.total_cycles || 1);

    this.qlabelsBySite = new Array(this.nSites).fill('');
    this.siteRoles = {};
    const ancSet = new Set(data.ancilla_sites || []);
    const initPlace = data.stage3_map_route.init_place || [];
    const qlabels = data.qlabels || [];
    initPlace.forEach((site, qidx) => {
      if (site >= 0 && site < this.nSites) {
        this.qlabelsBySite[site] = qlabels[qidx] || `q[${qidx}]`;
        this.siteRoles[site] = ancSet.has(site) ? 'anc' : 'qubit';
      }
    });

    this.curCycle = 0;
    this.playing = false;
    this._syncUI();
    this.draw();
  }

  loadQecResult(qec) {
    this.mode = 'qec';
    this.qecData = qec;
    this.scaleMode = qec.scale_mode || 'native_4x4';
    this.nSites = qec.n_sites || (this.scaleMode === 'cluster_64' ? 64 : 16);
    this.topology = qec.topology || (this.nSites === 64 ? 'dk_pgocs' : 'pgocs');
    this.fusion = 'boosted75';
    this.events = qec.events || [];
    this.totalCycles = Math.max(1, qec.total_cycles || 1);
    this.qlabelsBySite = qec.qlabels_by_site || new Array(this.nSites).fill('');
    this.siteRoles = {};
    for (const [k, v] of Object.entries(qec.site_roles || {})) {
      this.siteRoles[Number(k)] = v;
    }

    this.curCycle = 0;
    this.playing = true;
    this.lastTs = performance.now();
    this._syncUI();
    this._loop();
  }

  play() {
    if (!this.events.length) return;
    if (this.curCycle >= this.totalCycles) this.curCycle = 0;
    this.playing = true;
    this.lastTs = performance.now();
    this._syncUI();
    this._loop();
  }

  pause() {
    this.playing = false;
    if (this.rafId) { cancelAnimationFrame(this.rafId); this.rafId = null; }
    this._syncUI();
    this.draw();
  }

  togglePlay() { this.playing ? this.pause() : this.play(); }
  reset() { this.pause(); this.curCycle = 0; this._syncUI(); this.draw(); }
  setSpeed(s) { this.speed = Number(s) || 1.0; }
  seekCycle(c) { this.curCycle = Math.max(0, Math.min(this.totalCycles, Number(c))); this._syncUI(); this.draw(); }

  stepEvent(dir) {
    this.pause();
    if (!this.events.length) return;
    const cur = this.curCycle;
    if (dir > 0) {
      const nxt = this.events.find((e) => e.cycle > cur + 1e-6);
      this.curCycle = nxt ? nxt.cycle : this.totalCycles;
    } else {
      let prev = 0;
      for (const e of this.events) { if (e.cycle < cur - 1e-6) prev = e.cycle; else break; }
      this.curCycle = prev;
    }
    this._syncUI();
    this.draw();
  }

  jumpToPhase(phase) {
    this.pause();
    const hit = this.events.find((e) => e.phase_tag === phase);
    if (hit) { this.curCycle = hit.cycle; this._syncUI(); this.draw(); return true; }
    return false;
  }

  _loop() {
    if (!this.playing) return;
    const now = performance.now();
    const dt = Math.min(0.06, (now - this.lastTs) / 1000);
    this.lastTs = now;
    const baseCycPerSec = Math.max(4.5, Math.min(40, this.totalCycles / 11.0));
    this.curCycle += dt * baseCycPerSec * this.speed;
    if (this.curCycle >= this.totalCycles) {
      this.curCycle = this.totalCycles;
      this.playing = false;
      this._syncUI();
      this.draw();
      return;
    }
    this._syncUI();
    this.draw();
    this.rafId = requestAnimationFrame(() => this._loop());
  }

  _stateAt(c) {
    const N = this.nSites;
    const sites = Array.from({ length: N }, (_, id) => ({
      id, alive: false, node: 0, photons: 0, pauliX: 0, phase: 0, dacHex: '0x0000',
      bit: null, fault: null, fixed: false, flashColor: null, flashAmt: 0,
    }));
    const bonds = new Map();
    const beams = [];
    const cbits = new Map();
    const synZ = this.qecData ? this.qecData.syndrome_Z.map(() => null) : [];
    const synX = this.qecData ? this.qecData.syndrome_X.map(() => null) : [];

    let activePhase = 'INIT';
    let lastEv = null;
    let dacPhase = 0, dacHex = '0x0000', dacActive = false;
    let detectorFlash = 0, detectorVal = -1;
    let qecBanner = '';
    let linkOkCount = 0, linkTryCount = 0, readCount = 0, seamOkCount = 0;

    const win = Math.max(2.6, Math.min(5.0, this.totalCycles * 0.06 + 2.2));

    for (const e of this.events) {
      if (e.cycle > c + 0.001) break;
      lastEv = e;
      activePhase = e.phase_tag || activePhase;
      const age = c - e.cycle;
      const l1 = e.lane, l2 = e.lane2;

      if (e.type === 'NODE' || e.type === 'BOND') {
        if (l1 >= 0 && l1 < N) {
          sites[l1].alive = true; sites[l1].node = e.node; sites[l1].photons = e.try || 1;
          if (age < win) {
            sites[l1].flashColor = '#38bdf8'; sites[l1].flashAmt = Math.max(0, 1 - age / win);
            beams.push({ kind: 'init', to: l1, prog: Math.min(1, age / (win * 0.65)), color: '#38bdf8' });
          }
        }
      } else if (e.type === 'LINK') {
        linkTryCount++;
        if (l1 >= 0 && l2 >= 0 && l1 < N && l2 < N) {
          const a = Math.min(l1, l2), b = Math.max(l1, l2), key = `${a}-${b}`;
          const isSeam = Math.floor(a / 16) !== Math.floor(b / 16);
          if (!bonds.has(key)) bonds.set(key, { a, b, ok: false, tries: 0, isSeam });
          const bd = bonds.get(key); bd.tries++; bd.age = age;
          if (age < win) {
            beams.push({ kind: isSeam ? 'seam' : 'link', a: l1, b: l2, prog: Math.min(1, age / (win * 0.85)), color: isSeam ? '#e879f9' : '#38bdf8' });
          }
        }
      } else if (e.type === 'HERALD') {
        const ok = e.result >= 128;
        if (ok) linkOkCount++;
        if (l1 >= 0 && l2 >= 0 && l1 < N && l2 < N) {
          const a = Math.min(l1, l2), b = Math.max(l1, l2), key = `${a}-${b}`;
          const isSeam = Math.floor(a / 16) !== Math.floor(b / 16);
          if (ok && isSeam) seamOkCount++;
          const prev = bonds.get(key) || { a, b, ok: false, tries: 1, isSeam };
          prev.ok = prev.ok || ok; prev.lastOk = ok; prev.heraldAge = age;
          bonds.set(key, prev);
          if (age < win) {
            const col = ok ? (isSeam ? '#e879f9' : '#34d399') : '#fbbf24';
            sites[l1].flashColor = col; sites[l1].flashAmt = Math.max(0, 1 - age / win);
            sites[l2].flashColor = col; sites[l2].flashAmt = Math.max(0, 1 - age / win);
          }
        }
      } else if (e.type === 'PHASE') {
        dacPhase = e.phase_rad; dacHex = e.dac_hex; dacActive = age < win * 1.3;
        if (l1 >= 0 && l1 < N) {
          sites[l1].phase = e.phase_rad; sites[l1].dacHex = e.dac_hex;
          if (age < win) { sites[l1].flashColor = '#a78bfa'; sites[l1].flashAmt = Math.max(0, 1 - age / win); }
        }
      } else if (e.type === 'READ' || e.type === 'READZ') {
        readCount++;
        if (l1 >= 0 && l1 < N && age < win) {
          beams.push({ kind: 'read', from: l1, prog: Math.min(1, age / (win * 0.75)), color: e.type === 'READ' ? '#a78bfa' : '#34d399' });
        }
      } else if (e.type === 'CLICK' || e.type === 'CLICKZ') {
        if (age < win) { detectorFlash = Math.max(0, 1 - age / win); detectorVal = e.result; }
        if (l1 >= 0 && l1 < N) {
          if (e.type === 'CLICK') sites[l1].pauliX ^= (e.result & 1);
          if (this.mode === 'qec' && this.qecData) {
            const zi = this.qecData.az_sites.indexOf(l1); if (zi >= 0) synZ[zi] = e.result;
            const xi = this.qecData.ax_sites.indexOf(l1); if (xi >= 0) synX[xi] = e.result;
          }
          if (age < win) {
            sites[l1].flashColor = e.result === 1 && this.mode === 'qec' ? '#fb7185' : '#a78bfa';
            sites[l1].flashAmt = Math.max(0, 1 - age / win);
          }
        }
      } else if (e.type === 'BIT') {
        if (l1 >= 0 && l1 < N) {
          sites[l1].bit = e.result; sites[l1].alive = false;
          if (e.node2 > 0) cbits.set(e.node2 - 1, e.result);
          if (age < win) { sites[l1].flashColor = '#34d399'; sites[l1].flashAmt = Math.max(0, 1 - age / win); }
        }
      } else if (e.type === 'FAULT') {
        if (l1 >= 0 && l1 < N) { sites[l1].fault = this.qecData ? this.qecData.fault_type : 'FAULT'; sites[l1].fixed = false; }
      } else if (e.type === 'QEC_DECODE') {
        qecBanner = e.desc;
      } else if (e.type === 'QEC_FIX') {
        if (l1 >= 0 && l1 < N) {
          sites[l1].fixed = true; sites[l1].fault = null; sites[l1].pauliX ^= 1;
          sites[l1].flashColor = '#34d399'; sites[l1].flashAmt = 1.0;
        }
        qecBanner = e.desc;
      }
    }

    return {
      sites, bonds, beams, cbits, synZ, synX, activePhase, lastEv,
      dacPhase, dacHex, dacActive, detectorFlash, detectorVal, qecBanner,
      linkOkCount, linkTryCount, readCount, seamOkCount,
    };
  }

  _syncUI() {
    const st = this._stateAt(this.curCycle);
    if (this.cb.onUpdate) {
      this.cb.onUpdate({
        cycle: this.curCycle, totalCycles: this.totalCycles,
        playing: this.playing, phase: st.activePhase, event: st.lastEv,
      });
    }
  }

  draw() {
    this._drawChip();
    this._drawWave();
  }

  _drawChip() {
    const cv = this.cv;
    const rect = cv.getBoundingClientRect();
    const W = Math.max(620, rect.width || 880);
    const H = Math.max(420, rect.height || 540);
    const dpr = window.devicePixelRatio || 1;
    if (cv.width !== Math.round(W * dpr) || cv.height !== Math.round(H * dpr)) {
      cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr);
    }
    const g = cv.getContext('2d');
    g.setTransform(dpr, 0, 0, dpr, 0, 0);

    const st = this._stateAt(this.curCycle);
    const is64 = this.nSites === 64;

    // Background
    g.fillStyle = '#060a12';
    g.fillRect(0, 0, W, H);
    g.strokeStyle = 'rgba(56, 189, 248, 0.04)';
    g.lineWidth = 1;
    for (let x = 20; x < W; x += 28) { g.beginPath(); g.moveTo(x, 0); g.lineTo(x, H); g.stroke(); }
    for (let y = 20; y < H; y += 28) { g.beginPath(); g.moveTo(0, y); g.lineTo(W, y); g.stroke(); }

    const padX = 16;
    const rightW = Math.min(215, Math.max(172, W * 0.24));
    const topH = 44;
    const botH = 50;
    const gridX = padX;
    const gridY = topH + 12;
    const gridW = W - rightW - padX * 2 - 14;
    const gridH = H - topH - botH - 24;

    // 1. TOP BUS
    const topCol = (this.topology === 'pgocs' || this.topology === 'dk_pgocs') ? '#a78bfa' : '#38bdf8';
    this._roundRect(g, gridX, 8, gridW, topH - 4, 8, '#0c1527', topCol, 1.4);
    g.fillStyle = topCol;
    g.font = '700 11.5px system-ui, sans-serif';
    g.textBaseline = 'middle';
    g.textAlign = 'left';
    const topTitle = is64
      ? (this.topology === 'dk_pgocs'
          ? '4 × (4×4) = 64-Qubit Cluster  ·  Dhillon–Karmarkar PG(2,q) OCS Crossbar (0 SWAPs, 1-Hop Seams)'
          : '4 × (4×4) = 64-Qubit Cluster  ·  2×2 Optical Torus (8×8 Periodic Seam Mesh + SABRE SWAPs)')
      : (this.topology === 'pgocs'
          ? 'Native 4×4 Die (16 Sites)  ·  GHZ-3 / TLS Factory + Palomar PG-OCS (0 SWAPs)'
          : 'Native 4×4 Die (16 Sites)  ·  GHZ-3 / TLS Factory + 24 Nearest-Neighbor Link Tiles');
    g.fillText(topTitle, gridX + 12, 8 + (topH - 4) / 2);

    // 2. Compute site centers (either single 4x4 die OR 4 quad chiplets C0..C3!)
    const centers = [];
    let siteW, siteH;
    const hubPt = { x: gridX + gridW / 2, y: gridY + gridH / 2 };

    if (!is64) {
      const colGap = gridW / 4, rowGap = gridH / 4;
      siteW = Math.min(116, colGap * 0.66);
      siteH = Math.min(72, rowGap * 0.68);
      for (let s = 0; s < 16; s++) {
        centers.push({ x: gridX + ((s % 4) + 0.5) * colGap, y: gridY + (Math.floor(s / 4) + 0.5) * rowGap });
      }
    } else {
      // 4 Chiplets C0(TL), C1(TR), C2(BL), C3(BR) with central optical OCS seam channel between them!
      const seamGapX = 36, seamGapY = 26;
      const chW = (gridW - seamGapX) / 2;
      const chH = (gridH - seamGapY) / 2;
      const colGap = (chW - 14) / 4;
      const rowGap = (chH - 22) / 4;
      siteW = Math.max(30, colGap * 0.80);
      siteH = Math.max(24, rowGap * 0.78);

      // Draw the 4 chiplet die frames
      for (let ch = 0; ch < 4; ch++) {
        const cr = Math.floor(ch / 2), cc = ch % 2;
        const cx = gridX + cc * (chW + seamGapX);
        const cy = gridY + cr * (chH + seamGapY);
        this._roundRect(g, cx, cy, chW, chH, 9, '#09101d', '#243a5e', 1.5);
        g.fillStyle = '#7dd3fc';
        g.font = '700 10px ui-monospace, monospace';
        g.textAlign = 'left'; g.textBaseline = 'top';
        const act = st.sites.slice(16 * ch, 16 * ch + 16).filter((x) => x.alive).length;
        g.fillText(`CHIPLET C${ch} (s${16 * ch}..s${16 * ch + 15}) · ${act} live`, cx + 8, cy + 4);
        for (let loc = 0; loc < 16; loc++) {
          const lr = Math.floor(loc / 4), lc = loc % 4;
          centers.push({
            x: cx + 7 + (lc + 0.5) * colGap,
            y: cy + 18 + (lr + 0.5) * rowGap,
          });
        }
      }

      // Draw Central Optical Seam Hub between the 4 chiplets!
      const isDK = this.topology === 'dk_pgocs' || this.topology === 'pgocs';
      g.save();
      // Seam trunks connecting C0-C1, C2-C3, C0-C2, C1-C3
      g.strokeStyle = isDK ? 'rgba(167, 139, 250, 0.45)' : 'rgba(45, 212, 191, 0.45)';
      g.lineWidth = 2.4;
      g.beginPath();
      g.moveTo(gridX + chW, gridY + chH * 0.5); g.lineTo(gridX + chW + seamGapX, gridY + chH * 0.5);
      g.moveTo(gridX + chW, gridY + chH + seamGapY + chH * 0.5); g.lineTo(gridX + chW + seamGapX, gridY + chH + seamGapY + chH * 0.5);
      g.moveTo(gridX + chW * 0.5, gridY + chH); g.lineTo(gridX + chW * 0.5, gridY + chH + seamGapY);
      g.moveTo(gridX + chW + seamGapX + chW * 0.5, gridY + chH); g.lineTo(gridX + chW + seamGapX + chW * 0.5, gridY + chH + seamGapY);
      g.stroke();

      // Central OCS badge
      this._roundRect(g, hubPt.x - 42, hubPt.y - 16, 84, 32, 7, isDK ? '#24133a' : '#0c2426', isDK ? '#e879f9' : '#2dd4bf', 1.8);
      g.textAlign = 'center'; g.textBaseline = 'middle';
      g.fillStyle = isDK ? '#f0abfc' : '#5eead4';
      g.font = '800 9.5px ui-monospace, monospace';
      g.fillText(isDK ? 'DK PG-OCS' : '2×2 TORUS', hubPt.x, hubPt.y - 4);
      g.fillStyle = '#cbd5e1';
      g.font = '600 8px ui-monospace, monospace';
      g.fillText(`${st.seamOkCount} seams`, hubPt.x, hubPt.y + 7);
      g.restore();
    }

    // 3. Draw intra-chip edges & link tiles
    const adjLocal = (a, b) => Math.floor(a / 16) === Math.floor(b / 16) &&
      Math.abs(Math.floor((a % 16) / 4) - Math.floor((b % 16) / 4)) + Math.abs((a % 4) - (b % 4)) === 1;

    for (let a = 0; a < this.nSites; a++) {
      for (let b = a + 1; b < this.nSites; b++) {
        if (!adjLocal(a, b)) continue;
        const pa = centers[a], pb = centers[b];
        const bd = st.bonds.get(`${a}-${b}`);
        const mx = (pa.x + pb.x) / 2, my = (pa.y + pb.y) / 2;

        g.strokeStyle = bd && bd.ok ? 'rgba(45, 212, 191, 0.8)' : 'rgba(71, 85, 105, 0.35)';
        g.lineWidth = bd && bd.ok ? (is64 ? 1.8 : 2.3) : 1.0;
        g.beginPath(); g.moveTo(pa.x, pa.y); g.lineTo(pb.x, pb.y); g.stroke();

        if (!is64 || (bd && bd.ok)) {
          const activeFlash = bd && bd.heraldAge !== undefined && bd.heraldAge < 4.5;
          const tileCol = activeFlash ? (bd.lastOk ? '#34d399' : '#fbbf24') : (bd && bd.ok ? '#2dd4bf' : '#1e293b');
          const sz = is64 ? (activeFlash ? 6 : 4) : (activeFlash ? 9.5 : 7);
          g.save(); g.translate(mx, my); g.rotate(Math.PI / 4);
          g.fillStyle = tileCol; g.strokeStyle = bd && bd.ok ? '#5eead4' : '#475569'; g.lineWidth = 1;
          g.fillRect(-sz / 2, -sz / 2, sz, sz); g.strokeRect(-sz / 2, -sz / 2, sz, sz);
          g.restore();
        }
      }
    }

    // 4. Inter-Chiplet Optical Seam / PG-OCS Arcs!
    for (const [, bd] of st.bonds) {
      if (adjLocal(bd.a, bd.b)) continue;
      const pa = centers[bd.a], pb = centers[bd.b];
      const activeFlash = bd.heraldAge !== undefined && bd.heraldAge < 5.0;
      g.save();
      g.beginPath();
      g.moveTo(pa.x, pa.y);
      if (is64 && bd.isSeam) {
        g.quadraticCurveTo(hubPt.x, hubPt.y, pb.x, pb.y);
        g.strokeStyle = activeFlash ? '#f0abfc' : 'rgba(232, 121, 249, 0.58)';
      } else {
        const ctrlY = Math.min(pa.y, pb.y) - 34;
        g.quadraticCurveTo((pa.x + pb.x) / 2, Math.max(20, ctrlY), pb.x, pb.y);
        g.strokeStyle = activeFlash ? '#34d399' : 'rgba(167, 139, 250, 0.52)';
      }
      g.lineWidth = activeFlash ? 2.8 : 1.5;
      g.setLineDash(activeFlash ? [] : [5, 4]);
      g.stroke();
      g.restore();
    }

    // 5. QEC Violated Check Highlights
    if (this.mode === 'qec' && this.qecData) {
      for (const chk of this.qecData.checks) {
        const synVal = chk.kind === 'Z' ? st.synZ[chk.index] : st.synX[chk.index];
        if (synVal === 1) {
          const ap = centers[chk.anc_site];
          for (const ds of chk.support_sites) {
            const dp = centers[ds];
            g.beginPath(); g.moveTo(ap.x, ap.y); g.lineTo(dp.x, dp.y);
            g.strokeStyle = 'rgba(251, 113, 133, 0.36)'; g.lineWidth = 2.1; g.stroke();
          }
        }
      }
    }

    // 6. Draw Sites (16 rich cards in Mode A; 64 crisp micro-tiles in Mode B!)
    for (let s = 0; s < this.nSites; s++) {
      const { x, y } = centers[s];
      const si = st.sites[s];
      const ql = this.qlabelsBySite[s];
      const role = this.siteRoles[s] || '';
      const isUsed = ql !== '' || si.alive || si.bit !== null;
      const isInner = INNER_LOCAL.has(s % 16);

      let bg = isUsed ? '#101d34' : '#0a101b';
      let border = isUsed ? '#334e73' : '#1b263b';
      let bw = 1.2;
      if (role === 'az') { bg = '#151833'; border = '#818cf8'; }
      else if (role === 'ax') { bg = '#1e1530'; border = '#c084fc'; }
      if (si.alive) { bg = '#0f2538'; border = '#38bdf8'; bw = 1.8; }
      if (si.bit !== null) { bg = '#0d2621'; border = '#34d399'; bw = 1.7; }
      if (si.fault) { bg = '#3a0e1d'; border = '#fb7185'; bw = 2.5; }
      if (si.fixed) { bg = '#0b2f24'; border = '#34d399'; bw = 2.5; }

      const rx = x - siteW / 2, ry = y - siteH / 2;
      this._roundRect(g, rx, ry, siteW, siteH, is64 ? 5 : 8, bg, border, bw);

      if (si.flashAmt > 0.05 && si.flashColor) {
        g.save(); g.globalAlpha = si.flashAmt * 0.48;
        this._roundRect(g, rx - 2.5, ry - 2.5, siteW + 5, siteH + 5, is64 ? 7 : 10, 'transparent', si.flashColor, 2.5);
        g.restore();
      }

      if (!is64) {
        // Rich 16-site tile layout
        g.font = '700 10.5px ui-monospace, monospace';
        g.fillStyle = isInner ? '#fbbf24' : '#64748b';
        g.textAlign = 'left'; g.textBaseline = 'top';
        g.fillText(`s${s}${isInner ? '*' : ''}`, rx + 6, ry + 5);
        if (ql) {
          g.fillStyle = role === 'az' ? '#a5b4fc' : role === 'ax' ? '#e879f9' : '#f8fafc';
          g.textAlign = 'right'; g.fillText(ql, rx + siteW - 6, ry + 5);
        }
        if (si.alive) {
          const cx = rx + 18, cy = ry + siteH * 0.56;
          g.beginPath(); g.arc(cx, cy, 9, 0, Math.PI * 2); g.strokeStyle = 'rgba(56, 189, 248, 0.35)'; g.lineWidth = 2; g.stroke();
          const ang = (this.curCycle * 1.4 + s * 0.9) % (Math.PI * 2);
          g.beginPath(); g.arc(cx + Math.cos(ang) * 9, cy + Math.sin(ang) * 9, 3.2, 0, Math.PI * 2);
          g.fillStyle = si.fault ? '#fb7185' : '#38bdf8'; g.fill();
          g.textAlign = 'left'; g.fillStyle = '#bae6fd'; g.font = '600 10px ui-monospace, monospace';
          g.fillText(`#${si.node} (${si.photons}ph)`, rx + 33, ry + siteH * 0.41);
        } else if (si.bit !== null) {
          g.textAlign = 'center'; g.fillStyle = '#34d399'; g.font = '800 14px ui-monospace, monospace';
          g.fillText(`BIT = ${si.bit}`, x, ry + siteH * 0.42);
        } else if (!isUsed) {
          g.textAlign = 'center'; g.fillStyle = '#334155'; g.font = '10px ui-monospace, monospace';
          g.fillText('idle', x, ry + siteH * 0.46);
        }
        g.textAlign = 'left'; g.font = '700 9.5px ui-monospace, monospace';
        if (si.fault) { g.fillStyle = '#fb7185'; g.fillText(`⚠ ${si.fault} FAULT!`, rx + 6, ry + siteH - 15); }
        else if (si.fixed) { g.fillStyle = '#34d399'; g.fillText('✓ PAULI FIXED', rx + 6, ry + siteH - 15); }
        else if (isUsed) {
          g.fillStyle = si.pauliX ? '#fbbf24' : '#64748b'; g.fillText(`X:${si.pauliX}`, rx + 6, ry + siteH - 15);
          if (si.dacHex !== '0x0000') { g.textAlign = 'right'; g.fillStyle = '#c4b5fd'; g.fillText(si.dacHex, rx + siteW - 6, ry + siteH - 15); }
        }
      } else {
        // Compact 64-site micro-tile layout
        g.textAlign = 'center'; g.textBaseline = 'middle';
        g.font = '700 8.5px ui-monospace, monospace';
        g.fillStyle = si.fault ? '#fda4af' : si.fixed ? '#6ee7b7' : (ql ? '#f8fafc' : '#475569');
        g.fillText(ql || `s${s}`, x, ry + siteH * 0.34);
        if (si.fault) {
          g.fillStyle = '#fb7185'; g.font = '800 8px ui-monospace, monospace'; g.fillText('⚠ERR', x, ry + siteH * 0.72);
        } else if (si.fixed) {
          g.fillStyle = '#34d399'; g.font = '800 8px ui-monospace, monospace'; g.fillText('✓FIX', x, ry + siteH * 0.72);
        } else if (si.bit !== null) {
          g.fillStyle = '#34d399'; g.font = '800 9.5px ui-monospace, monospace'; g.fillText(`=${si.bit}`, x, ry + siteH * 0.72);
        } else if (si.alive) {
          const ang = (this.curCycle * 1.4 + s * 0.7) % (Math.PI * 2);
          g.beginPath(); g.arc(x + Math.cos(ang) * 4.5, ry + siteH * 0.72 + Math.sin(ang) * 2.5, 2.3, 0, Math.PI * 2);
          g.fillStyle = '#38bdf8'; g.fill();
        }
      }
    }

    // 7. RIGHT PANEL: DAC Phase Gauge + SNSPD Bank + Live Counters
    const rpX = gridX + gridW + 14, rpY = 8, rpH = H - botH - 18;
    this._roundRect(g, rpX, rpY, rightW, rpH, 9, '#0d1324', '#312e81', 1.5);
    g.textAlign = 'left'; g.textBaseline = 'top';
    g.fillStyle = '#c4b5fd'; g.font = '700 11px system-ui, sans-serif';
    g.fillText('Read Tile · 16-bit DAC', rpX + 12, rpY + 10);

    const dialCx = rpX + rightW / 2, dialCy = rpY + 80, dialR = 38;
    g.beginPath(); g.arc(dialCx, dialCy, dialR, 0, Math.PI * 2);
    g.fillStyle = '#070b14'; g.fill();
    g.strokeStyle = st.dacActive ? '#a78bfa' : '#334155'; g.lineWidth = st.dacActive ? 2.5 : 1.4; g.stroke();
    g.strokeStyle = '#1e293b'; g.lineWidth = 1;
    g.beginPath(); g.moveTo(dialCx - dialR, dialCy); g.lineTo(dialCx + dialR, dialCy);
    g.moveTo(dialCx, dialCy - dialR); g.lineTo(dialCx, dialCy + dialR); g.stroke();
    const aDial = -st.dacPhase;
    g.beginPath(); g.moveTo(dialCx, dialCy);
    g.lineTo(dialCx + Math.cos(aDial) * (dialR - 5), dialCy + Math.sin(aDial) * (dialR - 5));
    g.strokeStyle = '#c4b5fd'; g.lineWidth = 2.6; g.stroke();
    g.beginPath(); g.arc(dialCx + Math.cos(aDial) * (dialR - 5), dialCy + Math.sin(aDial) * (dialR - 5), 3.6, 0, Math.PI * 2);
    g.fillStyle = '#f472b6'; g.fill();

    g.textAlign = 'center'; g.font = '700 10.5px ui-monospace, monospace'; g.fillStyle = '#e2e8f0';
    g.fillText(`DAC ${st.dacHex}`, dialCx, dialCy + dialR + 7);
    g.fillStyle = '#94a3b8'; g.font = '10px ui-monospace, monospace';
    g.fillText(`α = ${st.dacPhase.toFixed(3)} rad`, dialCx, dialCy + dialR + 21);

    const detY = dialCy + dialR + 40, detH = 70;
    this._roundRect(g, rpX + 12, detY, rightW - 24, detH, 7, '#09141d', st.detectorFlash > 0.1 ? '#34d399' : '#263656', st.detectorFlash > 0.1 ? 2.2 : 1.2);
    g.textAlign = 'left'; g.fillStyle = '#5eead4'; g.font = '700 10.5px system-ui, sans-serif';
    g.fillText('SNSPD / PNR Bank', rpX + 20, detY + 8);
    for (let d = 0; d < 2; d++) {
      const bw2 = (rightW - 48) / 2, bx = rpX + 20 + d * (bw2 + 8);
      const lit = st.detectorFlash > 0.1 && st.detectorVal === d;
      this._roundRect(g, bx, detY + 26, bw2, 32, 5, lit ? '#065f46' : '#0f172a', lit ? '#34d399' : '#334155', 1.4);
      g.textAlign = 'center'; g.fillStyle = lit ? '#ecfdf5' : '#64748b'; g.font = '800 11.5px ui-monospace, monospace';
      g.fillText(`D${d}${lit ? ' ⚡' : ''}`, bx + bw2 / 2, detY + 37);
    }

    const cntY = detY + detH + 14;
    g.font = '600 10.5px ui-monospace, monospace';
    const rows = [
      ['Active Sites', `${st.sites.filter((x) => x.alive).length} / ${this.nSites}`, '#38bdf8'],
      ['Heralded CZ', `${st.linkOkCount}/${st.linkTryCount}`, '#34d399'],
      is64 ? ['OCS Seams', `${st.seamOkCount} links`, '#e879f9'] : ['Optical Reads', `${st.readCount}`, '#a78bfa'],
      ['Fusion', this.fusion, '#fbbf24'],
    ];
    rows.forEach(([k, v, col], idx) => {
      const yy = cntY + idx * 23;
      if (yy + 16 < rpY + rpH) {
        g.fillStyle = '#94a3b8'; g.textAlign = 'left'; g.fillText(k, rpX + 14, yy);
        g.fillStyle = col; g.textAlign = 'right'; g.fillText(v, rpX + rightW - 14, yy);
      }
    });

    // 8. ANIMATED PHOTON WAVEPACKETS
    for (const bm of st.beams) {
      if (bm.kind === 'init') {
        const p = centers[bm.to]; if (p) this._drawPhoton(g, p.x, topH, p.x, p.y, bm.prog, bm.color);
      } else if (bm.kind === 'link') {
        const pa = centers[bm.a], pb = centers[bm.b];
        if (pa && pb) {
          const mx = (pa.x + pb.x) / 2, my = (pa.y + pb.y) / 2;
          this._drawPhoton(g, pa.x, pa.y, mx, my, bm.prog, '#38bdf8');
          this._drawPhoton(g, pb.x, pb.y, mx, my, bm.prog, '#2dd4bf');
        }
      } else if (bm.kind === 'seam') {
        const pa = centers[bm.a], pb = centers[bm.b];
        if (pa && pb) {
          this._drawPhoton(g, pa.x, pa.y, hubPt.x, hubPt.y, bm.prog, '#e879f9');
          this._drawPhoton(g, pb.x, pb.y, hubPt.x, hubPt.y, bm.prog, '#34d399');
        }
      } else if (bm.kind === 'read') {
        const p = centers[bm.from]; if (p) this._drawPhoton(g, p.x, p.y, rpX + 14, detY + 34, bm.prog, bm.color);
      }
    }

    // 9. BOTTOM FPGA & QEC DECODER RAIL
    const botY = H - botH;
    this._roundRect(g, padX, botY, W - padX * 2, botH - 8, 8, '#101424', '#fbbf24', 1.4);
    g.textAlign = 'left'; g.textBaseline = 'middle';
    const bMid = botY + (botH - 8) / 2;

    if (this.mode === 'qec' && this.qecData) {
      g.fillStyle = '#fde68a'; g.font = '700 11px ui-monospace, monospace';
      g.fillText('7nm FD-SOI QEC BUS:', padX + 12, bMid);
      const szHit = st.synZ.filter((v) => v === 1).length;
      const sxHit = st.synX.filter((v) => v === 1).length;
      const synTxt = st.synZ.length <= 4
        ? `sZ=[${st.synZ.map((v) => (v === null ? '·' : v)).join('')}] sX=[${st.synX.map((v) => (v === null ? '·' : v)).join('')}]`
        : `Violated: ${szHit} Z-chk · ${sxHit} X-chk`;
      g.fillStyle = (szHit + sxHit) > 0 ? '#fb7185' : '#34d399';
      g.fillText(synTxt, padX + 162, bMid);
      g.fillStyle = '#e2e8f0'; g.font = '600 11px system-ui, sans-serif';
      g.fillText((st.qecBanner || 'Extracting stabilizer checks across cluster…').slice(0, 76), padX + 342, bMid);
    } else {
      g.fillStyle = '#fde68a'; g.font = '700 11px ui-monospace, monospace';
      g.fillText('1 GHz FPGA CONTROLLER · CLASSICAL REGISTER:', padX + 12, bMid);
      const keys = Array.from(st.cbits.keys()).sort((a, b) => a - b);
      let cx = padX + 332;
      if (!keys.length) {
        g.fillStyle = '#64748b'; g.font = '11px ui-monospace, monospace';
        g.fillText('(awaiting Z-basis SNSPD readout events…)', cx, bMid);
      } else {
        for (const k of keys.slice(0, 14)) {
          const val = st.cbits.get(k);
          this._roundRect(g, cx, bMid - 11, 42, 22, 4, val ? '#065f46' : '#1e293b', val ? '#34d399' : '#475569', 1.1);
          g.fillStyle = val ? '#ecfdf5' : '#cbd5e1'; g.textAlign = 'center'; g.font = '700 10.5px ui-monospace, monospace';
          g.fillText(`c${k}=${val}`, cx + 21, bMid);
          cx += 46;
          if (cx + 44 > W - padX) break;
        }
      }
    }
  }

  _drawPhoton(g, x0, y0, x1, y1, prog, color) {
    const px = x0 + (x1 - x0) * prog, py = y0 + (y1 - y0) * prog;
    const tx = x0 + (x1 - x0) * Math.max(0, prog - 0.25), ty = y0 + (y1 - y0) * Math.max(0, prog - 0.25);
    const grad = g.createLinearGradient(tx, ty, px, py);
    grad.addColorStop(0, 'rgba(56,189,248,0)'); grad.addColorStop(1, color);
    g.strokeStyle = grad; g.lineWidth = 3.2;
    g.beginPath(); g.moveTo(tx, ty); g.lineTo(px, py); g.stroke();
    g.beginPath(); g.arc(px, py, 4.6, 0, Math.PI * 2); g.fillStyle = '#ffffff'; g.fill();
    g.beginPath(); g.arc(px, py, 8.8, 0, Math.PI * 2); g.fillStyle = color; g.globalAlpha = 0.35; g.fill(); g.globalAlpha = 1.0;
  }

  _roundRect(g, x, y, w, h, r, fill, stroke, lw = 1) {
    g.beginPath();
    g.moveTo(x + r, y); g.lineTo(x + w - r, y); g.quadraticCurveTo(x + w, y, x + w, y + r);
    g.lineTo(x + w, y + h - r); g.quadraticCurveTo(x + w, y + h, x + w - r, y + h);
    g.lineTo(x + r, y + h); g.quadraticCurveTo(x, y + h, x, y + h - r);
    g.lineTo(x, y + r); g.quadraticCurveTo(x, y, x + r, y); g.closePath();
    if (fill && fill !== 'transparent') { g.fillStyle = fill; g.fill(); }
    if (stroke) { g.strokeStyle = stroke; g.lineWidth = lw; g.stroke(); }
  }

  _drawWave() {
    const cv = this.wv;
    const rect = cv.getBoundingClientRect();
    const W = Math.max(620, rect.width || 880), H = Math.max(120, rect.height || 155);
    const dpr = window.devicePixelRatio || 1;
    if (cv.width !== Math.round(W * dpr) || cv.height !== Math.round(H * dpr)) {
      cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr);
    }
    const g = cv.getContext('2d');
    g.setTransform(dpr, 0, 0, dpr, 0, 0);
    g.fillStyle = '#05080f'; g.fillRect(0, 0, W, H);

    const LW = 118, topH = 22, trackH = (H - topH - 6) / 4;
    const tracks = [
      { label: 'INIT (NODE)',   types: new Set(['NODE', 'BOND']), color: '#38bdf8' },
      { label: 'CZ / OCS SEAM', types: new Set(['LINK', 'HERALD']), color: '#2dd4bf' },
      { label: 'DAC / READ',    types: new Set(['PHASE', 'READ', 'CLICK']), color: '#a78bfa' },
      { label: 'BIT / QEC',     types: new Set(['READZ', 'CLICKZ', 'BIT', 'FAULT', 'QEC_DECODE', 'QEC_FIX']), color: '#fb7185' },
    ];
    const X = (cyc) => LW + (cyc / Math.max(1, this.totalCycles)) * (W - LW - 16);

    g.fillStyle = '#0c1322'; g.fillRect(0, 0, W, topH);
    g.strokeStyle = '#1e2c46'; g.beginPath(); g.moveTo(0, topH); g.lineTo(W, topH); g.stroke();
    g.font = '600 10px ui-monospace, monospace'; g.fillStyle = '#94a3b8'; g.textBaseline = 'middle'; g.textAlign = 'left';
    g.fillText('CONTROL BUS', 10, topH / 2);

    for (let i = 0; i <= 8; i++) {
      const cyc = Math.round((this.totalCycles * i) / 8), x = X(cyc);
      g.strokeStyle = 'rgba(51, 65, 85, 0.45)'; g.beginPath(); g.moveTo(x, topH); g.lineTo(x, H); g.stroke();
      g.fillStyle = '#64748b'; g.fillText(`${cyc}c`, x + 3, topH / 2);
    }
    tracks.forEach((tr, idx) => {
      const y = topH + idx * trackH;
      g.strokeStyle = '#141f34'; g.beginPath(); g.moveTo(0, y + trackH); g.lineTo(W, y + trackH); g.stroke();
      g.fillStyle = tr.color; g.font = '700 10px ui-monospace, monospace'; g.fillText(tr.label, 10, y + trackH / 2);
    });
    for (const e of this.events) {
      const ti = tracks.findIndex((t) => t.types.has(e.type));
      if (ti < 0) continue;
      const x = X(e.cycle), y = topH + ti * trackH;
      const isSeam = e.lane >= 0 && e.lane2 >= 0 && Math.floor(e.lane / 16) !== Math.floor(e.lane2 / 16);
      let col = tracks[ti].color;
      if (e.type === 'HERALD') col = e.result >= 128 ? (isSeam ? '#e879f9' : '#34d399') : '#fbbf24';
      else if (e.type === 'LINK' && isSeam) col = '#e879f9';
      else if (e.type === 'QEC_FIX' || e.type === 'BIT') col = '#34d399';
      else if (e.type === 'FAULT') col = '#fb7185';
      g.fillStyle = col;
      g.fillRect(x, y + 6, Math.max(3, (W - LW - 16) / Math.max(25, this.totalCycles) * 1.4), trackH - 12);
    }
    const px = X(this.curCycle);
    g.strokeStyle = '#f8fafc'; g.lineWidth = 2; g.beginPath(); g.moveTo(px, 0); g.lineTo(px, H); g.stroke();
    g.fillStyle = '#38bdf8'; g.beginPath(); g.moveTo(px - 5, 0); g.lineTo(px + 5, 0); g.lineTo(px, 8); g.closePath(); g.fill();
  }

  _bindWaveScrub() {
    let dragging = false;
    const seek = (ev) => {
      const r = this.wv.getBoundingClientRect();
      const frac = Math.max(0, Math.min(1, (ev.clientX - r.left - 118) / Math.max(1, r.width - 134)));
      this.pause(); this.seekCycle(frac * this.totalCycles);
    };
    this.wv.addEventListener('pointerdown', (ev) => { dragging = true; this.wv.setPointerCapture(ev.pointerId); seek(ev); });
    this.wv.addEventListener('pointermove', (ev) => { if (dragging) seek(ev); });
    this.wv.addEventListener('pointerup', () => { dragging = false; });
  }
}
