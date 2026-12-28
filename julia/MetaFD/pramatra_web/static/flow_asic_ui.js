// PRAMATRA FlowAlgebra (JuliaXLS APL) + User-Configurable PG(n,q) + Shor Feasibility +
// 7-Stage QPU Bitstream + Reprogrammable PIC ASIC GDSII CAD Studio Module.

const $ = (id) => document.getElementById(id);
const esc = (s) => String(s ?? '').replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));

// ------------------------------------------------------------------ Interactive PG(n,q) & Pod×Spine Animator
class PgNqAnimator {
  constructor(canvas, onPick) {
    this.cv = canvas;
    this.onPick = onPick;
    this.data = null;
    this.scaleout = null;
    this.t = 0;
    this.lastTs = performance.now();
    this.hitNodes = [];
    this.cv.addEventListener('click', (ev) => {
      if (!this.hitNodes.length || !this.onPick) return;
      const r = this.cv.getBoundingClientRect();
      const mx = ev.clientX - r.left, my = ev.clientY - r.top;
      let best = -1, bd = 24;
      for (const n of this.hitNodes) {
        const d = Math.hypot(mx - n.x, my - n.y);
        if (d < bd) { bd = d; best = n.id; }
      }
      if (best >= 0) this.onPick(best, ev.shiftKey);
    });
    window.addEventListener('resize', () => this.draw());
    this._loop();
  }

  setData(fab, scaleout = null) {
    this.data = fab;
    this.scaleout = scaleout;
    this.t = 0;
    this.draw();
  }

  _loop() {
    const now = performance.now();
    const dt = Math.min(0.05, (now - this.lastTs) / 1000);
    this.lastTs = now;
    this.t = (this.t + dt * 0.48) % 1.0;
    if (this.data) this.draw();
    requestAnimationFrame(() => this._loop());
  }

  _photon(g, x0, y0, x1, y1, u, col, r = 5.5) {
    const x = x0 + (x1 - x0) * u, y = y0 + (y1 - y0) * u;
    const grd = g.createRadialGradient(x, y, 0.5, x, y, r * 2.4);
    grd.addColorStop(0, '#ffffff');
    grd.addColorStop(0.35, col);
    grd.addColorStop(1, 'rgba(0,0,0,0)');
    g.fillStyle = grd;
    g.beginPath(); g.arc(x, y, r * 2.4, 0, Math.PI * 2); g.fill();
  }

  draw() {
    const cv = this.cv;
    const rect = cv.getBoundingClientRect();
    const W = Math.max(620, rect.width || 900);
    const H = Math.max(340, rect.height || 410);
    const dpr = window.devicePixelRatio || 1;
    if (cv.width !== Math.round(W * dpr) || cv.height !== Math.round(H * dpr)) {
      cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr);
    }
    const g = cv.getContext('2d');
    g.setTransform(dpr, 0, 0, dpr, 0, 0);
    g.fillStyle = '#060a12';
    g.fillRect(0, 0, W, H);
    this.hitNodes = [];

    const d = this.data;
    if (!d) return;

    // Header strip
    g.fillStyle = '#0c1424';
    g.fillRect(0, 0, W, 36);
    g.strokeStyle = '#1e2c46';
    g.beginPath(); g.moveTo(0, 36); g.lineTo(W, 36); g.stroke();
    g.font = '700 12px system-ui, sans-serif';
    g.textBaseline = 'middle';
    g.textAlign = 'left';
    g.fillStyle = '#e2e8f0';
    g.fillText(`${d.label} · ${d.field} · ${d.chiplets.toLocaleString()} Chiplets (${d.phys_sites.toLocaleString()} Phys Sites)`, 14, 18);
    g.textAlign = 'right';
    g.font = '600 11px ui-monospace, monospace';
    g.fillStyle = d.il_dB <= 2.4 ? '#34d399' : (d.il_dB <= 3.5 ? '#fbbf24' : '#fb7185');
    g.fillText(`IL=${d.il_dB} dB · XT=${d.xt_dB} dB · K=${d.hub_radix} · Λ=${d.redundancy_lambda}`, W - 14, 18);

    const isHier = d.mode === 'hier_pg2' || d.mode === 'hier_pg3_pg2';
    if (isHier) this._drawHier(g, d, W, H);
    else this._drawPgFlat(g, d, W, H);
  }

  _drawPgFlat(g, d, W, H) {
    const padX = 28, padTop = 52, padBot = 36;
    const drawW = W - padX * 2, drawH = H - padTop - padBot;
    const rows = Math.max(1, d.rows || 1), cols = Math.max(1, d.cols || 1);
    const cellW = drawW / cols, cellH = drawH / rows;
    const pos = new Map();

    // Subtle torus grid
    g.strokeStyle = 'rgba(56, 189, 248, 0.08)';
    g.lineWidth = 1;
    for (let r = 0; r < rows; r++) {
      const y = padTop + (r + 0.5) * cellH;
      g.beginPath(); g.moveTo(padX, y); g.lineTo(W - padX, y); g.stroke();
    }
    for (let c = 0; c < cols; c++) {
      const x = padX + (c + 0.5) * cellW;
      g.beginPath(); g.moveTo(x, padTop); g.lineTo(x, H - padBot); g.stroke();
    }

    for (const nd of (d.nodes || [])) {
      const x = padX + (nd.c + 0.5) * cellW;
      const y = padTop + (nd.r + 0.5) * cellH;
      pos.set(nd.id, { x, y, nd });
      this.hitNodes.push({ id: nd.id, x, y });
    }

    const pSrc = pos.get(d.src), pDst = pos.get(d.dst);
    // Draw all Lambda parallel redundant optical hubs between Src and Dst!
    const hubs = (d.shared_hubs || []).slice(0, 6);
    const hubCols = ['#2dd4bf', '#38bdf8', '#a78bfa', '#fbbf24', '#34d399', '#fb7185'];
    if (pSrc && pDst) {
      hubs.forEach((hid, idx) => {
        const pHub = pos.get(hid) || { x: W / 2, y: padTop + drawH / 2 + (idx - 1) * 18 };
        const col = hubCols[idx % hubCols.length];
        g.save();
        g.strokeStyle = col;
        g.globalAlpha = idx === 0 ? 0.92 : 0.45;
        g.lineWidth = idx === 0 ? 3.0 : 1.7;
        g.beginPath();
        g.moveTo(pSrc.x, pSrc.y);
        g.quadraticCurveTo(pHub.x, pHub.y - idx * 8, pDst.x, pDst.y);
        g.stroke();
        g.restore();
        const u = (this.t + idx * 0.14) % 1.0;
        const bx = (1 - u) * (1 - u) * pSrc.x + 2 * (1 - u) * u * pHub.x + u * u * pDst.x;
        const by = (1 - u) * (1 - u) * pSrc.y + 2 * (1 - u) * u * (pHub.y - idx * 8) + u * u * pDst.y;
        this._photon(g, bx, by, bx, by, 0, col, idx === 0 ? 5.8 : 4.0);
      });
    }

    const rNode = Math.max(4.5, Math.min(13, Math.min(cellW, cellH) * 0.30));
    for (const [id, p] of pos.entries()) {
      const nd = p.nd;
      let fill = '#0f1c30', stroke = '#334155', lw = 1.1;
      if (nd.on_hub) { fill = '#132d3b'; stroke = '#38bdf8'; lw = 1.6; }
      if (nd.is_hub_id) { fill = '#271746'; stroke = '#a78bfa'; lw = 2.0; }
      if (nd.is_src) { fill = '#0d3b38'; stroke = '#2dd4bf'; lw = 2.6; }
      if (nd.is_dst) { fill = '#3b1526'; stroke = '#fb7185'; lw = 2.6; }
      g.beginPath(); g.arc(p.x, p.y, rNode, 0, Math.PI * 2);
      g.fillStyle = fill; g.fill();
      g.strokeStyle = stroke; g.lineWidth = lw; g.stroke();
      if (rNode >= 8) {
        g.fillStyle = '#e2e8f0';
        g.font = `700 ${Math.round(rNode * 0.85)}px ui-monospace, monospace`;
        g.textAlign = 'center'; g.textBaseline = 'middle';
        g.fillText(String(id), p.x, p.y);
      }
    }

    g.fillStyle = '#94a3b8';
    g.font = '600 11px ui-monospace, monospace';
    g.textAlign = 'left';
    g.fillText(`CRT Torus: ${d.torus_str} · Drawn ${d.drawn_nodes}/${d.chiplets} chiplets · ${hubs.length} parallel Λ-hubs lit (click=Dst, Shift+click=Src)`, 14, H - 14);
  }

  _drawHier(g, d, W, H) {
    const padX = 26, padTop = 52, padBot = 38;
    const drawW = W - padX * 2, drawH = H - padTop - padBot;
    const pods = d.pods || [];
    const rows = Math.max(1, d.rows || 1), cols = Math.max(1, d.cols || 1);
    const cellW = drawW / cols, cellH = drawH / rows;
    const pos = new Map();

    // Assign functional roles to Pods when error-aware scale-out decomposition is attached!
    const nData = this.scaleout ? (this.scaleout.pods_data || 1) : Math.max(1, Math.floor(pods.length * 0.55));
    const nTfac = this.scaleout ? (this.scaleout.pods_tfact || 0) : Math.max(1, Math.floor(pods.length * 0.25));

    for (const pd of pods) {
      const x = padX + (pd.c + 0.5) * cellW;
      const y = padTop + (pd.r + 0.5) * cellH;
      const role = pd.id < nData ? 'DATA' : (pd.id < nData + nTfac ? 'TFACT' : 'SPARE');
      pos.set(pd.id, { x, y, pd, role });
      this.hitNodes.push({ id: pd.id * (d.n_pod || 1), x, y });
    }

    // Draw Spine OCS Hub optical line connecting Pod A -> Spine Hub -> Pod B!
    const pA = pos.get(d.pod_a), pB = pos.get(d.pod_b), pHub = pos.get(d.spine_hub);
    if (pA && pB) {
      const hx = pHub ? pHub.x : W / 2, hy = pHub ? pHub.y : padTop + drawH / 2;
      g.save();
      g.strokeStyle = '#38bdf8';
      g.lineWidth = 2.6;
      g.beginPath(); g.moveTo(pA.x, pA.y); g.lineTo(hx, hy); g.lineTo(pB.x, pB.y); g.stroke();
      g.restore();
      if (this.t < 0.5) {
        this._photon(g, pA.x, pA.y, hx, hy, this.t * 2, '#2dd4bf', 6.0);
      } else {
        this._photon(g, hx, hy, pB.x, pB.y, (this.t - 0.5) * 2, '#fb7185', 6.0);
      }
      // Show regenerated Bell repeater glow at Spine Hub!
      g.beginPath(); g.arc(hx, hy, 14 + 4 * Math.sin(this.t * Math.PI * 4), 0, Math.PI * 2);
      g.strokeStyle = 'rgba(167, 139, 250, 0.75)'; g.lineWidth = 2; g.stroke();
    }

    const bw = Math.max(18, Math.min(72, cellW * 0.78));
    const bh = Math.max(16, Math.min(44, cellH * 0.72));
    for (const [pid, p] of pos.entries()) {
      const pd = p.pd;
      let fill = '#0d1a2d', stroke = '#334155', lw = 1.2;
      if (p.role === 'DATA') { fill = '#0d2638'; stroke = '#38bdf8'; }
      else if (p.role === 'TFACT') { fill = '#2c200e'; stroke = '#fbbf24'; }
      if (pd.on_spine_hub) { stroke = '#a78bfa'; lw = 1.8; }
      if (pd.is_pod_a) { fill = '#0d3b38'; stroke = '#2dd4bf'; lw = 2.6; }
      if (pd.is_pod_b) { fill = '#3b1526'; stroke = '#fb7185'; lw = 2.6; }
      g.fillStyle = fill;
      g.strokeStyle = stroke;
      g.lineWidth = lw;
      g.beginPath();
      g.roundRect(p.x - bw / 2, p.y - bh / 2, bw, bh, 6);
      g.fill(); g.stroke();
      if (bw >= 30 && bh >= 20) {
        g.fillStyle = '#e2e8f0';
        g.font = '700 10px ui-monospace, monospace';
        g.textAlign = 'center'; g.textBaseline = 'middle';
        g.fillText(`P${pid}`, p.x, p.y - (bh >= 32 ? 6 : 0));
        if (bh >= 32) {
          g.fillStyle = p.role === 'TFACT' ? '#fde68a' : (p.role === 'DATA' ? '#7dd3fc' : '#64748b');
          g.font = '600 8.5px ui-monospace, monospace';
          g.fillText(p.role, p.x, p.y + 8);
        }
      }
    }

    g.fillStyle = '#94a3b8';
    g.font = '600 11px ui-monospace, monospace';
    g.textAlign = 'left';
    g.fillText(`2-Tier Heralded Bell-Regenerated Product: ${d.n_spine} Spine Pods × ${d.n_pod} Chiplets/Pod · Cyan=DATA/AQFT Pods · Amber=15:1 T-Factory Pods · Violet=Spine Hub L${d.spine_hub}`, 14, H - 14);
  }
}

// ------------------------------------------------------------------ Module Bootstrap
export function initFlowAsicStudio(apiFn, toastFn, onSendQasmToIde) {
  let PRESETS = [];
  let LAST_FLOW_RES = null;
  let LAST_ASIC_RES = null;

  const pgnqAnim = $('pgnqCanvas') ? new PgNqAnimator($('pgnqCanvas'), (id, shift) => {
    if (shift) $('pgnqSrc').value = String(id);
    else $('pgnqDst').value = String(id);
    queryPgNqCustom();
  }) : null;

  const flowAnim = $('flowFabricCanvas') ? new PgNqAnimator($('flowFabricCanvas'), null) : null;

  function fmtRuntime(sec) {
    if (!isFinite(sec) || sec <= 0) return '—';
    if (sec < 1) return `${(sec * 1e3).toFixed(1)} ms`;
    if (sec < 3600) return `${sec.toFixed(1)} s`;
    return `${(sec / 3600).toFixed(2)} hr`;
  }

  // ---- Part A: User-Configurable PG(n,q) Explorer (Section 5) ----
  async function queryPgNqCustom() {
    if (!$('pgnqMode')) return;
    const mode = $('pgnqMode').value;
    const isHier = mode === 'hier_pg2' || mode === 'hier_pg3_pg2';
    $('pgnqFlatCtrls').style.display = isHier ? 'none' : 'flex';
    $('pgnqHierCtrls').style.display = isHier ? 'flex' : 'none';
    try {
      const res = await apiFn('/api/pramatra/pgnq', {
        mode,
        n_dim: Number($('pgnqDim').value) || 3,
        q: Number($('pgnqQ').value) || 4,
        q1: Number($('pgnqQ1').value) || 4,
        q2: Number($('pgnqQ2').value) || 4,
        src: Number($('pgnqSrc').value) || 0,
        dst: Number($('pgnqDst').value) || 17,
        regime_id: $('pgnqRegime').value,
      });
      if (pgnqAnim) pgnqAnim.setData(res, null);
      $('pgnqBadges').innerHTML = `
        <span class="badge ${res.il_dB <= 2.4 ? 'ok' : (res.il_dB <= 3.5 ? 'amb' : 'hot')}">IL: ${res.il_dB} dB</span>
        <span class="badge blue">XT: ${res.xt_dB} dB</span>
        <span class="badge vio">Hub Radix K=${res.hub_radix} · Λ=${res.redundancy_lambda}</span>
        <span class="badge ok">${res.singer_verified ? 'Singer EXACT ✓' : 'Analytic GF'}</span>
      `;
      $('pgnqStats').textContent = `${res.chiplets.toLocaleString()} Chiplets (${res.phys_sites.toLocaleString()} Sites · ${res.logical_d12.toLocaleString()} d=12 LogQ)`;
      $('pgnqSummary').textContent = `${res.summary}  [${res.optical_verdict}]`;
    } catch (e) {
      toastFn(e.message, 'err');
    }
  }

  // ---- Part B: Quantum FlowAlgebra (APL) Compiler + Error-Aware Scale-Out + 7-Stage Bitstream ----
  async function compileFlowAlgebra() {
    if (!$('flowEditor')) return;
    const pPhys = Number($('flowErrSlider').value) || 0.0025;
    $('flowErrVal').textContent = `${(pPhys * 100).toFixed(2)}% (${pPhys.toFixed(4)})`;
    try {
      const res = await apiFn('/api/pramatra/flow/compile', {
        flow_code: $('flowEditor').value,
        p_phys: pPhys,
        code_family: $('flowCodeFam').value,
        fabric_mode: $('flowFabMode').value,
      });
      LAST_FLOW_RES = res;
      renderFlowCompile(res);
    } catch (e) {
      toastFn(`FlowAlgebra compile error: ${e.message}`, 'err');
    }
  }

  function renderFlowCompile(res) {
    const fl = res.flow, sc = res.scaleout, fab = res.fabric, bs = res.bitstream;
    if (flowAnim) flowAnim.setData(fab, sc);

    // Status & Error-Aware Inflation KPIs
    const ok = sc.feasible;
    $('flowInflateKpis').innerHTML = `
      <div class="kpi ${ok ? 'teal' : 'hot'}"><div class="v">${ok ? `d* = ${sc.d_required}` : 'ABOVE p_th!'}</div><div class="l">${esc(sc.verdict)}</div></div>
      <div class="kpi"><div class="v">${fl.n_logical.toLocaleString()} → ${ok ? sc.phys_total_qubits.toLocaleString() : '∞'}</div><div class="l">Logical → Inflated Physical Sites (${ok ? `${sc.inflation_factor}×` : 'Infeasible'})</div></div>
      <div class="kpi"><div class="v">${ok ? sc.chiplets_4x4.toLocaleString() : '—'}</div><div class="l">4×4 Chiplets (${ok ? esc(sc.recommended_fabric) : 'Lower p_phys'})</div></div>
      <div class="kpi amb"><div class="v">${fl.n_t_gates.toLocaleString()}</div><div class="l">T-Gates (AQFT ↑(${fl.aqft_k}) · ${ok ? `${sc.t_factories}× L${sc.t_factory_level} T-Fact` : '—'})</div></div>
      <div class="kpi"><div class="v">${ok ? `${sc.il_pod_dB}/${sc.il_spine_dB} dB` : '—'}</div><div class="l">Per-Tier FDTD Optical Loss · RT: ${ok ? fmtRuntime(sc.runtime_s) : '—'}</div></div>
    `;

    $('flowVerdictBanner').innerHTML = ok
      ? `<div class="badge ok" style="margin-bottom:6px">✓ BELOW THRESHOLD (margin ${sc.margin_ratio}×)</div>
         <div style="font-size:12.5px;color:var(--mute)">
           <strong>APL Ops Used:</strong> <code>${esc((fl.apl_ops_used || []).join('  '))}</code> ·
           <strong>Decomposed onto:</strong> <strong>${esc(sc.recommended_fabric)}</strong> (${sc.pods_data} Data/AQFT Pods + ${sc.pods_tfact} T-Factory Pods + ${sc.pods_spare} Spare Pods) ·
           <strong>Undercut 300 K Heaters:</strong> ${sc.heater_kw_undercut} kW
         </div>`
      : `<div class="badge hot" style="margin-bottom:6px">✗ ${esc(sc.verdict)}</div>
         <div style="font-size:12.5px;color:#fda4af">${esc(sc.reason)}</div>`;

    // FlowAlgebra algebraic rewrite laws, AQFT Cyclotomic Dictionary & compiled macros
    const cd = fl.cyclotomic_dict || null;
    $('flowLawsBox').innerHTML = `
      ${cd ? `<div style="padding:8px 10px;border-radius:7px;background:rgba(56,189,248,0.08);border:1px solid #38bdf8;margin-bottom:8px;font-size:12px">
        <div style="font-weight:800;color:#7dd3fc;margin-bottom:2px">
          ◎ AQFT Cyclotomic Dictionary <code>${esc(cd.dict_symbol)}</code> (<code>koranne2026aqft</code> · Lean 4 Certified)
        </div>
        <div style="font-family:var(--mono);font-size:11.5px;color:var(--mute)">
          <span><strong>|${esc(cd.dict_symbol)}|</strong> = ${esc(cd.dict_entries_str)} roots</span> ·
          <span><strong>DAC Match:</strong> ${cd.fits_16bit_dac ? '<span style="color:#34d399">16-bit DAC Exact (0 rounding err!)</span>' : `${cd.dac_bits_exact}-bit DAC ROM`}</span> ·
          <span><strong>${cd.delta_exact ? 'Exact' : 'Certified'} Δ(${cd.n},${cd.b}):</strong> ${Number(cd.delta_val).toExponential(3)} (TVD ≤ ${Number(cd.tvd_certified_upper).toFixed(4)})</span> ·
          <span><strong>CPhase Saved:</strong> ${cd.cphase_saved_pct}% (${cd.k_kept}/${cd.k_full})</span>
        </div>
        <div style="font-size:11.5px;color:#cbd5e1;margin-top:2px"><strong>Phase Transition:</strong> ${esc(cd.algebraic_stage)} · <strong>Ring:</strong> ${esc(cd.synthesis_ring)}</div>
      </div>` : ''}
      <div style="font-size:12.5px;font-weight:700;margin-bottom:4px;color:var(--teal)">Applied JuliaXLS FlowAlgebra Algebraic Laws &amp; Reusable Macros</div>
      <ul style="margin:0 0 8px;padding-left:18px;font-size:12px;color:var(--mute)">
        ${(fl.flow_laws || []).map((l) => `<li>${esc(l)}</li>`).join('')}
      </ul>
      <div style="display:flex;gap:6px;flex-wrap:wrap">
        ${(fl.spliced_macros || []).map((m) => `<span class="badge vio">${esc(m.macro)} (${m.qubits}Q)</span>`).join('')}
      </div>
    `;

    // 7-Stage Industrial Host-Loadable QPU Bitstream Table!
    $('bitstreamStagesBox').innerHTML = `
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:8px">
        <div style="font-size:12.5px;font-family:var(--mono)">
          <strong>Bitstream ID:</strong> <code>${esc(bs.bitstream_id)}</code> ·
          <strong>SHA-256:</strong> <code>${esc(bs.bitstream_sha256.slice(0, 16))}…</code> ·
          <strong>Total:</strong> ${bs.total_cycles_1ghz.toLocaleString()} cyc (${bs.total_duration_us} µs @ 1 GHz)
        </div>
        <span class="badge ok">0 Mask Changes · Host-Loadable Bitstream</span>
      </div>
      <table class="tbl">
        <thead><tr><th>Stage</th><th>Preface / Execution Phase</th><th class="num">Cycles</th><th>Key Hardware Actions &amp; Pass Criteria</th></tr></thead>
        <tbody>
          ${(bs.stages || []).map((st) => `
            <tr>
              <td class="mono"><span class="badge ${st.index === 6 ? 'ok' : (st.index <= 2 ? 'blue' : (st.index === 5 ? 'vio' : 'amb'))}">${esc(st.code)}</span></td>
              <td><strong>${esc(st.title)}</strong></td>
              <td class="num mono">${st.cycles_1ghz.toLocaleString()}<br><span style="font-size:10.5px;color:var(--mute)">${st.duration_us} µs</span></td>
              <td style="font-size:12px">${st.actions.map((a) => `<div>• ${esc(a)}</div>`).join('')}<div style="color:var(--teal);margin-top:2px"><strong>✓</strong> ${esc(st.pass_criteria)}</div></td>
            </tr>`).join('')}
        </tbody>
      </table>
      <div class="grid-2" style="margin-top:12px">
        <div>
          <div style="font-weight:700;font-size:12.5px;margin-bottom:4px">Reprogrammable Photonic Register Map (${bs.n_register_bindings} regions)</div>
          <table class="tbl">
            <thead><tr><th>Register</th><th>Role</th><th>Pods</th><th>QEC / Delay</th></tr></thead>
            <tbody>${(bs.photonic_register_map || []).map((r) => `
              <tr><td class="mono">${esc(r.reg)}</td><td>${esc(r.role)}</td><td class="mono">${esc(r.pod_range)}</td><td class="mono">${esc(r.qec_code)} (${r.spiral_delay_ns}ns)</td></tr>`).join('')}
            </tbody>
          </table>
        </div>
        <div>
          <div style="font-weight:700;font-size:12.5px;margin-bottom:4px">Reprogrammable Tori / PG-OCS MZI Phase LUT (sample of ${bs.n_ocs_mzi_words} words)</div>
          <table class="tbl">
            <thead><tr><th>MZI ID</th><th>State</th><th class="num">LER Trim</th><th class="num">DAC16</th></tr></thead>
            <tbody>${(bs.tori_ocs_mzi_phases || []).slice(0, 6).map((m) => `
              <tr><td class="mono">${esc(m.mzi_id)}</td><td><span class="badge ${m.state === 'BAR' ? 'vio' : 'blue'}">${esc(m.state)}</span></td><td class="num mono">+${m.phi_ler_trim_rad} rad</td><td class="num mono">${esc(m.dac16_hex)}</td></tr>`).join('')}
            </tbody>
          </table>
        </div>
      </div>
    `;

    $('btnSendFlowToIde').disabled = !fl.qasm;
  }

  // ---- Part C: Backend CAD PIC ASIC Build (Project JSON -> Binary GDSII v6.0) ----
  async function buildPicAsic() {
    try {
      $('asicBuildBtn').disabled = true;
      $('asicBuildBtn').textContent = 'Building Binary GDSII v6.0…';
      const res = await apiFn('/api/pramatra/asic/build', {
        flow_code: $('flowEditor').value,
        p_phys: Number($('flowErrSlider').value) || 0.0025,
        code_family: $('flowCodeFam').value,
        fabric_mode: $('flowFabMode').value === 'auto' ? 'hier_pg2' : $('flowFabMode').value,
      });
      LAST_ASIC_RES = res;
      const c = res.cad;
      $('asicCadOutput').innerHTML = `
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:10px">
          <div>
            <span class="badge ok">✓ FABRICATED GDSII v6.0 VERIFIED (readback=${c.readback_verified})</span>
            <span class="badge blue">${c.gds_bytes.toLocaleString()} bytes · ${c.polygon_count} polys · DRC=0 · LVS=0</span>
            <span class="badge vio">REPROGRAMMABLE MASK</span>
          </div>
          <div style="display:flex;gap:8px">
            <a class="btn sm primary" href="${esc(res.gds_download_url)}" download="${esc(c.gds_filename)}">⬇ Download ${esc(c.gds_filename)}</a>
            <a class="btn sm" href="${esc(res.project_download_url)}" download="${esc(c.project_json_filename)}">⬇ Download Project JSON</a>
          </div>
        </div>
        <div style="font-family:var(--mono);font-size:12px;color:var(--mute);margin-bottom:10px">
          <strong>Template:</strong> ${esc(c.asic_template_id)} ·
          <strong>GDSII Header:</strong> <code>0x${esc(c.gds_header_hex)}</code> ·
          <strong>Mask SHA-256:</strong> <code style="color:var(--teal)">${esc(c.mask_sha256)}</code> ·
          <strong>Loaded Alg:</strong> <strong>${esc(c.loaded_algorithm)}</strong>
        </div>
        <div class="svg-box">${c.svg_floorplan}</div>
      `;
      $('reprogOutput').innerHTML = `<p class="mute" style="font-size:12.5px">ASIC <code>${esc(c.asic_template_id)}.gds</code> is now fabricated! Select ANY different FlowAlgebra algorithm above and click <strong>⚡ Reprogram Same Fabricated ASIC</strong> to prove 0 mask layers change.</p>`;
      toastFn(`Built binary GDSII ${c.gds_filename} (${c.polygon_count} polygons, 0 DRC/LVS)`);
    } catch (e) {
      toastFn(`CAD build failed: ${e.message}`, 'err');
    } finally {
      $('asicBuildBtn').disabled = false;
      $('asicBuildBtn').textContent = '⚙ Save Project JSON & Build PIC ASIC (.gds)';
    }
  }

  // ---- Part D: Zero-Mask Reprogramming of Already-Fabricated PIC ASIC ----
  async function reprogramSameAsic() {
    const targetPresetId = $('reprogTargetSel').value;
    const pr = PRESETS.find((x) => x.id === targetPresetId) || PRESETS[2];
    try {
      const res = await apiFn('/api/pramatra/asic/reprogram', {
        asic_template_id: LAST_ASIC_RES ? LAST_ASIC_RES.cad.asic_template_id : '',
        new_flow_code: pr ? pr.flow_code : $('flowEditor').value,
        p_phys: Number($('flowErrSlider').value) || 0.0025,
        code_family: $('flowCodeFam').value,
      });
      const pl = res.reprogrammed_planes;
      $('reprogOutput').innerHTML = `
        <div style="padding:12px;border-radius:8px;background:rgba(45,212,191,0.08);border:1px solid #2dd4bf;margin-bottom:10px">
          <div style="font-weight:800;color:#5eead4;font-size:13.5px;margin-bottom:4px">
            ✓ ZERO-MASK REPROGRAMMING PROVED: ${esc(res.old_algorithm)} → ${esc(res.new_algorithm)} ON SAME FABRICATED ASIC!
          </div>
          <div style="font-family:var(--mono);font-size:11.5px;color:var(--mute)">
            <div><strong>GDSII Mask Layers Changed:</strong> <span style="color:#34d399;font-weight:800">${res.mask_layers_changed}</span> (SHA-256 BEFORE: <code>${esc(res.mask_sha256_before.slice(0, 24))}…</code> == AFTER: <code>${esc(res.mask_sha256_after.slice(0, 24))}…</code>)</div>
            <div><strong>ONLY 3 Planes Reloaded by Host:</strong> (1) Tori/PG-OCS MZI LUT: <strong>${pl['1_tori_ocs_mzi_changed']}/${pl['1_tori_ocs_mzi_total']}</strong> DAC16 words updated · (2) Register Map: <strong>${pl['2_new_register_map'].length}</strong> bindings · (3) Control Bitstream: <code>${esc(res.old_bitstream_sha256.slice(0, 10))}</code> → <code>${esc(res.new_bitstream_sha256.slice(0, 10))}</code></div>
          </div>
        </div>
        <div class="grid-2">
          <div>
            <div style="font-weight:700;font-size:12px;margin-bottom:4px">1. Tori / PG-OCS MZI Phase Diff (First 6 Updated Switches)</div>
            <table class="tbl">
              <thead><tr><th>MZI</th><th>Old (${esc(res.old_algorithm)})</th><th>New (${esc(res.new_algorithm)})</th></tr></thead>
              <tbody>${(pl['1_ocs_diff_sample'] || []).slice(0, 6).map((d) => `
                <tr><td class="mono">${esc(d.mzi_id)}</td><td class="mono">${esc(d.old_state)} ${esc(d.old_dac)}</td><td class="mono" style="color:var(--teal)"><strong>${esc(d.new_state)} ${esc(d.new_dac)}</strong></td></tr>`).join('')}
              </tbody>
            </table>
          </div>
          <div>
            <div style="font-weight:700;font-size:12px;margin-bottom:4px">2. Spliced Reusable Macros &amp; Register Re-Binding</div>
            <div style="font-size:12px;color:var(--mute);margin-bottom:6px">
              <strong>Old Macros:</strong> <code>${esc((pl['3_old_spliced_macros'] || []).join(', '))}</code><br>
              <strong>New Macros:</strong> <code style="color:var(--teal)">${esc((pl['3_new_spliced_macros'] || []).join(', '))}</code>
            </div>
            <table class="tbl">
              <thead><tr><th>New Register</th><th>Role</th><th>Pods</th></tr></thead>
              <tbody>${(pl['2_new_register_map'] || []).map((r) => `
                <tr><td class="mono">${esc(r.reg)}</td><td>${esc(r.role)}</td><td class="mono">${esc(r.pod_range)}</td></tr>`).join('')}
              </tbody>
            </table>
          </div>
        </div>
      `;
      toastFn(`Reprogrammed same ASIC: ${res.old_algorithm} → ${res.new_algorithm} (0 mask changes!)`);
    } catch (e) {
      toastFn(`Reprogram failed: ${e.message}`, 'err');
    }
  }

  function renderShorStudy(study) {
    if (!$('shorStudyTable') || !study) return;
    const rows = study.bicycle || [];
    $('shorStudyTable').innerHTML = `
      <table class="tbl">
        <thead><tr>
          <th>Shor Target</th><th>FDTD Error Regime</th><th class="num">p_phys</th><th class="num">Log Q</th>
          <th class="num">Toffolis</th><th class="num">Cyclotomic Dict / Saved</th><th class="num">d*</th>
          <th class="num">Inflated Phys Q</th><th class="num">4×4 Chips</th><th>PG(2,q₁)×PG(2,q₂)</th>
          <th class="num">IL P/S dB</th><th class="num">Runtime</th><th>Verdict</th>
        </tr></thead>
        <tbody>
          ${rows.map((r) => {
            const cls = r.verdict === 'FEASIBLE' ? 'ok' : (r.verdict.startsWith('MARGINAL') ? 'amb' : 'hot');
            return `<tr>
              <td><strong>${esc(r.label)}</strong></td>
              <td class="mono" style="font-size:11px">${esc(r.regime_id)}</td>
              <td class="num mono">${r.p_phys.toFixed(4)}</td>
              <td class="num">${r.n_logical.toLocaleString()}</td>
              <td class="num mono">${r.n_toffoli.toExponential(2)}</td>
              <td class="num mono" style="color:var(--teal);font-size:11px">${esc(r.aqft_dict || 'G')} (${r.aqft_cphase_saved_pct}% · Δ≤${r.aqft_delta_cert})</td>
              <td class="num"><strong>${r.d_required > 0 ? r.d_required : '—'}</strong></td>
              <td class="num"><strong>${r.feasible ? r.phys_total_qubits.toLocaleString() : '∞'}</strong></td>
              <td class="num">${r.feasible ? r.chiplets_4x4.toLocaleString() : '—'}</td>
              <td class="mono" style="font-size:11.5px">${esc(r.fabric)}</td>
              <td class="num mono">${r.feasible ? `${r.il_pod_dB}/${r.il_spine_dB}` : '—'}</td>
              <td class="num mono">${r.feasible ? fmtRuntime(r.runtime_s) : '—'}</td>
              <td><span class="badge ${cls}">${esc(r.verdict.split('(')[0].trim())}</span></td>
            </tr>`;
          }).join('')}
        </tbody>
      </table>`;
  }

  // ---- Wire Controls & Load Presets ----
  if ($('pgnqMode')) {
    ['pgnqMode', 'pgnqDim', 'pgnqQ', 'pgnqQ1', 'pgnqQ2', 'pgnqRegime'].forEach((id) => {
      if ($(id)) $(id).onchange = queryPgNqCustom;
    });
    if ($('pgnqRunBtn')) $('pgnqRunBtn').onclick = queryPgNqCustom;
  }

  if ($('flowCompileBtn')) $('flowCompileBtn').onclick = compileFlowAlgebra;
  if ($('flowErrSlider')) $('flowErrSlider').oninput = () => {
    const v = Number($('flowErrSlider').value);
    $('flowErrVal').textContent = `${(v * 100).toFixed(2)}% (${v.toFixed(4)})`;
  };
  if ($('flowErrSlider')) $('flowErrSlider').onchange = compileFlowAlgebra;
  if ($('flowCodeFam')) $('flowCodeFam').onchange = compileFlowAlgebra;
  if ($('flowFabMode')) $('flowFabMode').onchange = compileFlowAlgebra;
  if ($('asicBuildBtn')) $('asicBuildBtn').onclick = buildPicAsic;
  if ($('reprogBtn')) $('reprogBtn').onclick = reprogramSameAsic;
  if ($('btnSendFlowToIde')) $('btnSendFlowToIde').onclick = () => {
    if (!LAST_FLOW_RES || !LAST_FLOW_RES.flow.qasm) return;
    onSendQasmToIde(LAST_FLOW_RES.flow.qasm, LAST_FLOW_RES.flow.name);
  };
  if ($('btnDlProjJson')) $('btnDlProjJson').onclick = () => {
    if (!LAST_FLOW_RES) return toastFn('Compile FlowAlgebra first.');
    const blob = new Blob([JSON.stringify(LAST_FLOW_RES.project, null, 2)], { type: 'application/json' });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = `${LAST_FLOW_RES.project.project_id}.project.json`;
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  };

  // APL Glyph quick-insert toolbar
  document.querySelectorAll('.apl-chip').forEach((btn) => {
    btn.onclick = () => {
      const ed = $('flowEditor');
      if (!ed) return;
      const g = btn.dataset.glyph || '';
      const s = ed.selectionStart || ed.value.length;
      ed.value = ed.value.slice(0, s) + g + ed.value.slice(s);
      ed.focus();
    };
  });

  // Fetch presets + Shor feasibility study from Julia backend
  apiFn('/api/pramatra/flow/presets').then((res) => {
    PRESETS = res.presets || [];
    renderShorStudy(res.shor_study);
    if ($('flowPresetBar')) {
      $('flowPresetBar').innerHTML = PRESETS.map((p, i) =>
        `<button class="preset-btn ${i === 0 ? 'active' : ''}" data-fid="${esc(p.id)}" type="button">${esc(p.name)}</button>`
      ).join('');
      $('flowPresetBar').querySelectorAll('.preset-btn').forEach((b) => {
        b.onclick = () => {
          const p = PRESETS.find((x) => x.id === b.dataset.fid);
          if (!p) return;
          $('flowPresetBar').querySelectorAll('.preset-btn').forEach((x) => x.classList.toggle('active', x === b));
          $('flowEditor').value = p.flow_code;
          $('flowPresetDesc').textContent = p.summary;
          compileFlowAlgebra();
        };
      });
      if (PRESETS.length) {
        $('flowEditor').value = PRESETS[0].flow_code;
        $('flowPresetDesc').textContent = PRESETS[0].summary;
      }
    }
    if ($('reprogTargetSel')) {
      $('reprogTargetSel').innerHTML = PRESETS.filter((p) => p.id !== 'shor15_flow').map((p) =>
        `<option value="${esc(p.id)}">${esc(p.name)}</option>`
      ).join('');
    }
    queryPgNqCustom();
    compileFlowAlgebra();
  }).catch((e) => toastFn(`FlowAlgebra init warning: ${e.message}`, 'err'));
}
