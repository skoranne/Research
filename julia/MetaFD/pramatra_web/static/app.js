// PRAMATRA 4x4 -> 64Q -> PG(2,q) Photonic QPU Web Studio — Frontend Controller
import { PramatraAnimator } from './animator.js';
import { ScaleOutAnimator } from './scaleout_anim.js';
import { initFlowAsicStudio } from './flow_asic_ui.js';

const TOKEN = document.querySelector('meta[name=pw-token]')?.content || '';
const $ = (id) => document.getElementById(id);

let EXAMPLES_4X4 = [];
let EXAMPLES_64  = [];
let SCALE_MODE   = 'native_4x4'; // 'native_4x4' | 'cluster_64'
let LAST_COMPILE = null;
let LAST_QEC     = null;
let ACTIVE_STAGE = 1;
let ANIM         = null;
let SCALE_ANIM   = null;
let SWEEP_TIMER  = null;

async function api(path, body = null) {
  const opt = { method: body ? 'POST' : 'GET', headers: { 'X-PW-Token': TOKEN } };
  if (body) { opt.headers['Content-Type'] = 'application/json'; opt.body = JSON.stringify(body); }
  const r = await fetch(path, opt);
  const data = await r.json().catch(() => ({}));
  if (!r.ok) {
    if (r.status === 403 && !sessionStorage.getItem('pw.reloaded')) {
      sessionStorage.setItem('pw.reloaded', '1'); location.reload();
    }
    throw new Error(data.error || `${r.status} ${r.statusText}`);
  }
  sessionStorage.removeItem('pw.reloaded');
  return data;
}

function toast(msg, kind = 'err') {
  const el = $('toast'); el.textContent = msg; el.className = kind; el.style.display = 'block';
  clearTimeout(toast._t); toast._t = setTimeout(() => { el.style.display = 'none'; }, 5500);
}
function esc(s) {
  return String(s ?? '').replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
}
function downloadBlob(data, filename, mime) {
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([data], { type: mime }));
  a.download = filename; a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 5000);
}

// ==================== PART I: ARCHITECTURE & CRITICAL AUDIT ====================
function renderArch(arch) {
  $('archLossTable').innerHTML = `
    <table class="tbl">
      <thead><tr><th>4×4 Architecture Tier</th><th class="num">Link Loss</th><th class="num">Read Loss</th><th>Dominant Loss Parts</th></tr></thead>
      <tbody>${arch.architectures.map((a) => `
        <tr>
          <td><strong>${esc(a.name)}</strong></td>
          <td class="num">${a.link_loss_pct.toFixed(2)}%</td>
          <td class="num">${a.read_loss_pct.toFixed(2)}%</td>
          <td style="font-size:12px;color:var(--mute)">${a.breakdown.slice(0, 3).map((b) => `${esc(b.part)} (${b.pct}%)`).join(' · ')}</td>
        </tr>`).join('')}</tbody>
    </table>`;

  const bom = arch.bom20k;
  $('bomSummary').innerHTML = `
    <strong>Total: $${bom.total_usd.toLocaleString()} USD</strong> (budget $${bom.budget_usd.toLocaleString()}, margin $${(bom.budget_usd - bom.total_usd).toLocaleString()}) ·
    2-fold coincidence rate: <code>${bom.two_fold_Hz.toLocaleString()} Hz</code> · ${esc(bom.scope)}.`;

  const t = arch.tls;
  $('tlsSpecGrid').innerHTML = `
    <table class="tbl"><tbody>
      <tr><td>Emitter / Wavelength</td><td class="num"><strong>${esc(t.ion)}</strong> · ${t.wavelength_nm} nm</td></tr>
      <tr><td>Cavity Q / Mode Vol / Purcell P</td><td class="num">Q = ${t.cavity_Q.toLocaleString()} · V = ${t.mode_vol_um3} µm³ · P = ${t.purcell_P}</td></tr>
      <tr><td>Cavity β / Guide Escape / Time Window</td><td class="num">β = ${t.beta_pct}% · Esc = ${t.escape_pct}% · W = ${t.window_ns || 500} ns</td></tr>
      <tr><td>HOM Visibility / Bell Fidelity</td><td class="num" style="color:var(--teal)"><strong>V = ${t.visibility_pct}% · F_Bell = ${t.bell_fidelity_pct}%</strong></td></tr>
      <tr><td>Heralded Link Rate / Nuclear T₂</td><td class="num">${t.link_rate_kHz} kHz · T₂ = ${t.mem_coherence_s} s (¹⁶⁷Er memory)</td></tr>
    </tbody></table>`;

  const o = arch.ocs;
  $('ocsSpecsBox').innerHTML = `
    <ul style="margin:0;padding-left:18px">
      <li><strong>Topology:</strong> ${esc(o.topology)}</li>
      <li><strong>4th-Order FDTD Switch:</strong> IL = <code>${o.mzi_il_dB} dB</code>/MZI · XT = <code>${o.mzi_xt_dB} dB</code> · RL = <code>${o.mzi_rl_dB} dB</code></li>
      <li><strong>Scale-Out Path:</strong> ${esc(o.ports_scale)}</li>
      <li><strong>Async Fiber Seam Buffers:</strong> Timeout rate <code>${esc(o.async_buffer_timeout_pct)}</code></li>
      <li><strong>Real-Time CMOS Decoder:</strong> ${esc(o.decoder)}</li>
    </ul>`;

  $('qecCodeTable').innerHTML = `
    <table class="tbl">
      <thead><tr><th>CSS / QLDPC Code</th><th class="num">n</th><th class="num">k</th><th class="num">d</th><th class="num">k/n</th><th>PRAMATRA Footprint</th></tr></thead>
      <tbody>${arch.qec_codes.map((c) => `
        <tr><td><strong>${esc(c.name)}</strong></td><td class="num">${c.n}</td><td class="num">${c.k}</td><td class="num">${c.d}</td><td class="num">${c.rate}</td><td>${esc(c.chiplets)}</td></tr>`).join('')}
      </tbody>
    </table>`;
}

function renderAudit(audit) {
  // Top 5 Engineering Hard Truths
  $('hardTruthsGrid').innerHTML = audit.hard_truths.map((ht) => {
    const cls = ht.severity === 'CRITICAL' ? '' : ht.severity === 'HIGH' ? 'high' : 'med';
    const bcls = ht.severity === 'CRITICAL' ? 'hot' : ht.severity === 'HIGH' ? 'amb' : 'blue';
    return `
      <div class="truth-card ${cls}">
        <span class="badge ${bcls}">#${ht.rank} · ${esc(ht.severity)}</span>
        <h4>${esc(ht.title)}</h4>
        <p>${esc(ht.detail)}</p>
      </div>`;
  }).join('');

  // A. Loss Wall
  $('auditLossSweep').innerHTML = `
    <table class="tbl">
      <thead><tr><th class="num">ε Loss</th><th>Hardware Regime</th><th class="num">Direct Node</th><th class="num">Grice75 Link</th><th class="num">Deg-4 Node</th><th>Verdict</th></tr></thead>
      <tbody>${audit.loss_sweep.map((r) => {
        const ok = r.status.startsWith('PASS');
        const marg = r.status.startsWith('MARGINAL');
        return `<tr>
          <td class="num"><strong>${r.eps_pct}%</strong></td>
          <td style="font-size:12px">${esc(r.label)}</td>
          <td class="num">${r.direct_node_surv_pct}%</td>
          <td class="num">${r.grice75_link_pct}%</td>
          <td class="num">${r.grice75_deg4_node_pct}%</td>
          <td><span class="badge ${ok ? 'ok' : marg ? 'amb' : 'hot'}">${esc(r.status)}</span></td>
        </tr>`;
      }).join('')}</tbody>
    </table>`;

  // B. Sign-Error & Seam Wall
  $('auditSignSeam').innerHTML = `
    <table class="tbl">
      <thead><tr><th>Regime (BP+OSD-2 Surface Code)</th><th class="num">d=3</th><th class="num">d=5</th><th class="num">d=7</th><th>Verdict</th></tr></thead>
      <tbody>${audit.sign_seam.map((r) => {
        const ok = r.verdict.startsWith('PASS');
        const marg = r.verdict.startsWith('MARGINAL');
        return `<tr>
          <td style="font-size:12px">${esc(r.regime)}</td>
          <td class="num">${r.d3.toFixed(3)}</td>
          <td class="num">${r.d5.toFixed(3)}</td>
          <td class="num"><strong>${r.d7.toFixed(3)}</strong></td>
          <td><span class="badge ${ok ? 'ok' : marg ? 'amb' : 'hot'}">${esc(r.verdict)}</span></td>
        </tr>`;
      }).join('')}</tbody>
    </table>`;

  // C. Operational Efficiency
  $('auditEfficiency').innerHTML = `
    <table class="tbl">
      <thead><tr><th>Operation / QEC Round</th><th class="num">Raw Photons</th><th class="num">Cycles</th><th class="num">Rate (MHz)</th><th>Notes</th></tr></thead>
      <tbody>${audit.efficiency.map((r) => `
        <tr>
          <td style="font-size:12.5px"><strong>${esc(r.unit)}</strong></td>
          <td class="num">${r.photons.toLocaleString()}</td>
          <td class="num">${r.cycles_1GHz}</td>
          <td class="num">${r.rate_MHz}</td>
          <td style="font-size:12px;color:var(--mute)">${esc(r.loss_tol)}</td>
        </tr>`).join('')}</tbody>
    </table>`;

  // D. Physical vs Logical Qubits
  $('auditPhysLog').innerHTML = `
    <table class="tbl">
      <thead><tr><th>Machine Scale</th><th class="num">Phys</th><th>Code</th><th>FT Logical Qubits</th><th class="num">Ratio</th></tr></thead>
      <tbody>${audit.phys_vs_log.map((r) => `
        <tr>
          <td style="font-size:12px"><strong>${esc(r.scale)}</strong></td>
          <td class="num">${r.phys_sites.toLocaleString()}</td>
          <td style="font-size:12px">${esc(r.code)}</td>
          <td style="font-size:12px;color:var(--teal)"><strong>${esc(r.logical_q)}</strong></td>
          <td class="num">${esc(r.phys_per_log)}</td>
        </tr>`).join('')}</tbody>
    </table>`;
}

// ==================== PART II: MODE A (4x4) & MODE B (64Q) IDE ====================
function setScaleMode(mode, autoRun = true) {
  SCALE_MODE = mode;
  document.querySelectorAll('#modeSwitch .mode-btn').forEach((b) => {
    b.classList.toggle('active', b.dataset.mode === mode);
  });
  const sel = $('selTopo');
  if (mode === 'cluster_64') {
    sel.innerHTML = `
      <option value="dk_pgocs">4×(4×4) + Dhillon–Karmarkar PG-OCS (All-to-All, 0 SWAPs)</option>
      <option value="torus_2x2">4×(4×4) 2×2 Optical Torus (8×8 Seam Mesh + SABRE SWAPs)</option>
    `;
  } else {
    sel.innerHTML = `
      <option value="grid4x4">4×4 Grid (24 NN Edges + SABRE SWAPs)</option>
      <option value="pgocs">4×4 + Palomar PG-OCS (All-to-All, 0 SWAPs)</option>
    `;
  }
  renderPresets();
  if (autoRun) compileAndRun();
}

function renderPresets() {
  const list = SCALE_MODE === 'cluster_64' ? EXAMPLES_64 : EXAMPLES_4X4;
  const bar = $('presetBar');
  bar.innerHTML = '';
  list.forEach((ex, i) => {
    const b = document.createElement('button');
    b.type = 'button';
    b.className = 'btn sm' + (i === 0 ? ' active-pill' : '');
    b.textContent = ex.name.split(' (')[0];
    b.title = ex.summary;
    b.onclick = () => {
      [...bar.children].forEach((x) => x.classList.remove('active-pill'));
      b.classList.add('active-pill');
      $('qasmInput').value = ex.qasm;
      $('presetDesc').textContent = `${ex.category} · ${ex.qubits} qubits — ${ex.summary}`;
      if (ex.id === 'steane713') $('selTopo').value = 'pgocs';
      compileAndRun();
    };
    bar.appendChild(b);
  });
  if (list.length > 0) {
    $('qasmInput').value = list[0].qasm;
    $('presetDesc').textContent = `${list[0].category} · ${list[0].qubits} qubits — ${list[0].summary}`;
  }
}

async function compileAndRun() {
  const btn = $('runBtn');
  btn.disabled = true;
  btn.textContent = '⏳ Compiling & Simulating in Julia…';
  try {
    const payload = {
      qasm: $('qasmInput').value,
      scale_mode: SCALE_MODE,
      topology: $('selTopo').value,
      fusion: $('selFusion').value,
      optimize: $('chkOpt').checked,
      phase_grid: Number($('selGrid').value),
      shots: Number($('numShots').value) || 256,
      loss_pct: Number($('numLoss').value) || 0,
      seed: Number($('numSeed').value) || 1,
    };
    const t0 = performance.now();
    const res = await api('/api/pramatra/compile', payload);
    const ms = Math.round(performance.now() - t0);
    LAST_COMPILE = res;

    const s3 = res.stage3_map_route;
    const s5 = res.stage5_pic_control;
    $('stMeta1').textContent = `${res.stage1_parse.n_qubits}q · ${res.stage1_parse.counts.total} ops`;
    $('stMeta2').textContent = `${res.stage2_transpile.two_qubit_before}→${res.stage2_transpile.two_qubit_after} 2Q`;
    $('stMeta3').textContent = res.scale_mode === 'cluster_64'
      ? `${s3.swaps} SWAP · ${s3.seam_links} seams`
      : `${s3.swaps} SWAP · ${s3.grid_violations} viol`;
    $('stMeta4').textContent = `${res.stage4_mbqc_plan.n_cz} CZ · ${res.stage4_mbqc_plan.n_u} U`;
    $('stMeta5').textContent = `${s5.n_events} ev · ${s5.total_cycles}c`;
    $('stMeta6').textContent = `word ${res.stage6_execution.traced_word}` + (res.stage6_execution.tvd !== null ? ` · TVD ${res.stage6_execution.tvd}` : '');
    if (!LAST_QEC) $('stMeta7').textContent = res.is_qec_circuit ? 'QEC Circuit' : 'Interactive';

    const topoLbl = res.scale_mode === 'cluster_64'
      ? (s3.topology === 'dk_pgocs' ? `64Q Dhillon–Karmarkar OCS (${s3.seam_links} seams, 0 SWAP)` : `64Q 2×2 Torus (${s3.swaps} SWAPs, ${s3.seam_links} seams)`)
      : (s3.topology === 'pgocs' ? '4×4 Palomar PG-OCS (0 SWAP)' : `4×4 Grid (${s3.swaps} SWAPs)`);
    $('animBadges').innerHTML = `
      <span class="badge ${s5.timing_ok ? 'ok' : 'hot'}">${s5.timing_ok ? '✓ 0 Timing Violations' : '✗ Timing Error'}</span>
      <span class="badge ${s5.replay_ok ? 'ok' : 'amb'}">${s5.replay_ok ? '✓ Event Replay Exact' : '⚠ Replay Info'}</span>
      <span class="badge vio">${esc(topoLbl)}</span>
    `;
    $('animSubtitle').textContent = `${res.scale_mode === 'cluster_64' ? '4×(4×4) 64-Site Cluster' : 'Native 4×4 Die'}: ${res.stage1_parse.n_qubits} qubits → ${s3.active_sites.length}/${res.n_sites} physical sites · ${s5.n_events} PIC events (${s5.duration_ns} ns)`;
    $('runMeta').textContent = `Compiled in ${ms} ms · readout = ${res.stage6_execution.traced_word} · ${s5.stats.total_photons} photons · ${res.stage6_execution.shots_kept}/${res.stage6_execution.shots_requested} shots`;

    ANIM.loadCompileResult(res);
    ANIM.play();
    renderStage(ACTIVE_STAGE);
  } catch (e) {
    toast(e.message, 'err');
  } finally {
    btn.disabled = false;
    btn.textContent = '▶ Compile, Verify & Animate on PRAMATRA QPU';
  }
}

async function runLiveQec() {
  const btn = $('runQecBtn');
  btn.disabled = true;
  try {
    const code = $('qecCode').value;
    const fault_type = $('qecFault').value;
    const fault_data_idx = Number($('qecTarget').value) || 1;
    const topology = (code === 'surface_d5_64' || code === 'pg24_64') ? 'dk_pgocs' : $('selTopo').value;
    const res = await api('/api/pramatra/qec', { code, fault_type, fault_data_idx, topology });
    LAST_QEC = res;

    $('stMeta7').textContent = res.logical_preserved ? 'FIXED ✓' : 'DETECTED';
    $('animBadges').innerHTML = `
      <span class="badge hot">⚡ LIVE QEC: ${esc(res.title.split(' (')[0])}</span>
      <span class="badge ${res.logical_preserved ? 'ok' : 'amb'}">${res.logical_preserved ? '✓ Logical Qubit Preserved' : '⚠ Distance-2 Detected'}</span>
      <span class="badge vio">FD-SOI: ${res.decoder_latency_ns} ns</span>
      ${res.seam_checks !== undefined ? `<span class="badge blue">${res.seam_checks} OCS Seam Checks (${res.seam_pct}%)</span>` : ''}
    `;
    $('animSubtitle').textContent = `${res.title} · Fault=${res.fault_type} on d[${res.fault_data_idx - 1}] (s${res.fault_site})`;

    ANIM.loadQecResult(res);
    selectStage(7);
    toast(res.decoder_action, res.logical_preserved ? 'ok' : 'err');
  } catch (e) {
    toast(e.message, 'err');
  } finally {
    btn.disabled = false;
  }
}

// ==================== STAGE INSPECTOR TABS ====================
function selectStage(n) {
  ACTIVE_STAGE = Number(n);
  document.querySelectorAll('.stage-tab').forEach((t) => t.classList.toggle('active', Number(t.dataset.stage) === ACTIVE_STAGE));
  renderStage(ACTIVE_STAGE);
}

function renderStage(n) {
  const p = $('stagePanel');
  if (n === 7) { renderStage7Qec(p); return; }
  if (!LAST_COMPILE) { p.innerHTML = '<p class="mute">Run a circuit in the IDE above to inspect every stage.</p>'; return; }
  const d = LAST_COMPILE;

  if (n === 1) {
    const s1 = d.stage1_parse;
    p.innerHTML = `
      <h3 style="margin:0 0 6px">Stage 1 — OpenQASM 2.0 Parser &amp; AST (<code>qc_parse</code>)</h3>
      <p style="margin:0 0 12px;font-size:13px;color:var(--mute)">
        Parsed <strong>${s1.n_qubits} qubits</strong> (target capacity: ${d.n_sites} sites across ${d.n_chiplets} chiplet${d.n_chiplets > 1 ? 's' : ''}),
        <strong>${s1.n_cbits} classical bits</strong>, ${s1.counts.total} operations. Dynamic feed-forward: <strong>${s1.dynamic ? 'YES' : 'NO'}</strong>.
      </p>
      <div class="scroll-x" style="max-height:360px;overflow-y:auto">
        <table class="tbl"><thead><tr><th class="num">#</th><th>Kind</th><th>Gate / Op</th><th>Qubits</th><th>CBit</th><th>Cond</th></tr></thead>
        <tbody>${s1.ast.map((o) => `<tr><td class="num">${o.idx}</td><td><span class="badge ${o.kind === 'gate' ? 'blue' : o.kind === 'measure' ? 'vio' : 'amb'}">${esc(o.kind)}</span></td><td class="mono"><strong>${esc(o.name)}</strong>${o.params.length ? `(${o.params.join(', ')})` : ''}</td><td class="mono">${o.qubits.map((q) => d.qlabels[q] || `q[${q}]`).join(', ')}</td><td class="mono">${o.cbit !== undefined ? `c[${o.cbit}]` : '—'}</td><td class="mono" style="color:var(--amber)">${esc(o.cond || '—')}</td></tr>`).join('')}</tbody></table>
      </div>`;
  } else if (n === 2) {
    const s2 = d.stage2_transpile;
    p.innerHTML = `
      <h3 style="margin:0 0 6px">Stage 2 — Logical Transpiler &amp; Link Compression (<code>src/qpuopt.jl</code>)</h3>
      <p style="font-size:13.5px;color:var(--mute);margin:0 0 12px">
        2-qubit optical links: <strong>${s2.two_qubit_before} → ${s2.two_qubit_after}</strong> (<strong style="color:var(--teal)">${s2.reduction_pct}% reduction</strong>; reachable basis states: <code>${s2.states_explored}</code>).
      </p>
      <div class="grid-2">
        <div><div style="font-size:12px;font-weight:700;color:var(--mute);text-transform:uppercase">Optimization Passes</div>
          <ul style="font-size:13px;margin:8px 0 0;padding-left:18px">${s2.passes.map((x) => `<li style="margin-bottom:5px">${esc(x)}</li>`).join('')}</ul></div>
        <div><div style="font-size:12px;font-weight:700;color:var(--mute);text-transform:uppercase">Transpiled OpenQASM 2.0</div><pre class="code">${esc(s2.qasm_opt)}</pre></div>
      </div>`;
  } else if (n === 3) {
    const s3 = d.stage3_map_route;
    const initMap = new Map();
    s3.init_place.forEach((site, q) => initMap.set(site, d.qlabels[q] || `q[${q}]`));
    const ancSet = new Set(d.ancilla_sites || []);
    let mapHtml = '';
    if (s3.n_sites === 64) {
      mapHtml = `<div class="grid64-wrap">${[0, 1, 2, 3].map((ch) => `
        <div class="chiplet-box">
          <div class="chiplet-hdr"><span>CHIPLET C${ch} (s${16 * ch}..s${16 * ch + 15})</span><span>${s3.per_chiplet_active[ch]} active</span></div>
          <div class="grid44-compact">${Array.from({ length: 16 }, (_, l) => {
            const s = 16 * ch + l; const lbl = initMap.get(s) || `s${s}`;
            const cls = ['cell64', initMap.has(s) ? 'active' : '', ancSet.has(s) ? 'anc' : ''].join(' ');
            return `<div class="${cls}" title="site s${s}">${esc(lbl)}</div>`;
          }).join('')}</div>
        </div>`).join('')}</div>`;
    } else {
      mapHtml = `<div class="grid44-mini">${Array.from({ length: 16 }, (_, s) => {
        const inner = [5, 6, 9, 10].includes(s); const lbl = initMap.get(s) || '—';
        const cls = ['cell44', lbl !== '—' ? 'active' : '', inner ? 'inner' : '', ancSet.has(s) ? 'anc' : ''].join(' ');
        return `<div class="${cls}"><div class="sid">site s${s}${inner ? ' · inner*' : ''}</div><div class="qlbl">${esc(lbl)}</div></div>`;
      }).join('')}</div>`;
    }
    const swapRows = s3.swap_log.length === 0
      ? `<tr><td colspan="4" style="color:var(--teal)">0 SWAPs inserted (${s3.topology.includes('ocs') ? 'Dhillon–Karmarkar / Palomar PG-OCS all-to-all optical routing!' : 'all 2Q gates adjacent!'})</td></tr>`
      : s3.swap_log.map((sw) => `<tr><td class="num">#${sw.swap_idx}</td><td class="mono">s${sw.from_site} ↔ s${sw.to_site}${sw.is_seam ? ' [SEAM]' : ''}</td><td class="mono">${esc(d.qlabels[sw.moved_qubit] || `q[${sw.moved_qubit}]`)}</td><td class="mono">${sw.displaced_qubit === null ? '(empty)' : esc(d.qlabels[sw.displaced_qubit] || `q[${sw.displaced_qubit}]`)}</td></tr>`).join('');
    const edgeRows = s3.edge_loads.map((e) => `
      <tr><td class="mono">s${e.u} ↔ s${e.v}</td><td class="num">${e.count}</td><td><span class="badge ${e.is_seam ? 'hot' : e.neighbor ? 'ok' : 'vio'}">${e.is_seam ? `Inter-Chiplet Seam C${e.chiplets[0]}↔C${e.chiplets[1]}` : e.neighbor ? 'Local NN Edge' : 'PG-OCS Arc'}</span></td></tr>`).join('');
    p.innerHTML = `
      <div style="display:flex;justify-content:space-between;flex-wrap:wrap;gap:8px;margin-bottom:10px">
        <h3 style="margin:0">Stage 3 — ${s3.n_sites === 64 ? '4×(4×4) = 64-Site Multi-Chiplet' : '4×4'} Placement &amp; Optical Routing</h3>
        <div>
          <span class="badge ${s3.grid_violations === 0 ? 'ok' : 'hot'}">Violations: ${s3.grid_violations}</span>
          <span class="badge blue">SWAPs: ${s3.swaps}</span>
          ${s3.n_sites === 64 ? `<span class="badge hot">Optical Seams: ${s3.seam_links}/${s3.intra_links + s3.seam_links} (${s3.seam_pct}%)</span>` : `<span class="badge amb">Inner Crossings: ${s3.inner_sites_used.length}</span>`}
        </div>
      </div>
      <div class="grid-2">
        <div>
          <div style="font-size:12px;font-weight:700;color:var(--mute);margin-bottom:8px;text-transform:uppercase">Initial Physical Chip Placement</div>
          ${mapHtml}
          <div style="margin-top:12px;font-size:12px;font-weight:700;color:var(--mute);text-transform:uppercase">Inserted SWAP Log</div>
          <div class="scroll-x" style="max-height:150px;overflow-y:auto;margin-top:4px"><table class="tbl"><thead><tr><th class="num">SWAP</th><th>Edge</th><th>Moved</th><th>Displaced</th></tr></thead><tbody>${swapRows}</tbody></table></div>
        </div>
        <div>
          <div style="font-size:12px;font-weight:700;color:var(--mute);text-transform:uppercase">Optical Link Utilization (Intra-Chip vs Inter-Chiplet Seam)</div>
          <div class="scroll-x" style="max-height:160px;overflow-y:auto;margin-top:4px"><table class="tbl"><thead><tr><th>Link</th><th class="num">Count</th><th>Type</th></tr></thead><tbody>${edgeRows || '<tr><td colspan="3">No 2Q links</td></tr>'}</tbody></table></div>
          <div style="margin-top:10px;font-size:12px;font-weight:700;color:var(--mute);text-transform:uppercase">Routed OpenQASM (<code>qreg s[${s3.n_sites}]</code>)</div>
          <pre class="code" style="max-height:180px">${esc(s3.qasm_routed)}</pre>
        </div>
      </div>`;
  } else if (n === 4) {
    const s4 = d.stage4_mbqc_plan;
    p.innerHTML = `
      <h3 style="margin:0 0 6px">Stage 4 — Native PRAMATRA MBQC Plan &amp; Live-Lane Schedule (<code>qasm_plan</code>)</h3>
      <p style="font-size:13.5px;color:var(--mute);margin:0 0 12px">
        Lowered into <strong>${s4.n_cz} heralded CZ links</strong>, <strong>${s4.n_u} Euler H·Z(α) unitaries</strong>, <strong>${s4.n_measure} Z-readouts</strong>, <strong>${s4.n_reset} resets</strong>. Peak live entangled lanes: <strong style="color:var(--teal)">${s4.live_width}</strong>.
      </p>
      <div class="scroll-x" style="max-height:360px;overflow-y:auto">
        <table class="tbl"><thead><tr><th class="num">#</th><th>Op</th><th>Site(s)</th><th>Photonic Realization</th><th>Flush</th><th>End</th></tr></thead>
        <tbody>${s4.ops.map((o) => `<tr><td class="num">${o.idx}</td><td><span class="badge ${o.kind === 'cz' ? 'ok' : o.kind === 'u' ? 'blue' : o.kind === 'measure' ? 'vio' : 'amb'}">${esc(o.kind.toUpperCase())}</span></td><td class="mono">s${o.site}${o.site2 >= 0 ? `↔s${o.site2}` : ''}</td><td style="font-size:12.5px">${esc(o.desc)}</td><td class="mono" style="font-size:11.5px;color:var(--mute)">${o.flushes.length ? `s${o.flushes.join(',s')}` : '—'}</td><td class="mono" style="font-size:11.5px;color:var(--mute)">${o.ends.length ? `s${o.ends.join(',s')}` : '—'}</td></tr>`).join('')}</tbody></table>
      </div>`;
  } else if (n === 5) {
    const s5 = d.stage5_pic_control;
    p.innerHTML = `
      <div style="display:flex;justify-content:space-between;flex-wrap:wrap;gap:8px;margin-bottom:10px">
        <div>
          <h3 style="margin:0">Stage 5 — Compiled 1 GHz PIC Control Logic &amp; Event Replay Proof</h3>
          <p style="margin:4px 0 0;font-size:13px;color:var(--mute)">${s5.n_events} binary events · ${s5.total_cycles} cycles (${s5.duration_ns} ns) · ${s5.stats.total_photons} total photons. <em>Click any row to seek the animator!</em></p>
        </div>
        <div style="display:flex;gap:6px;flex-wrap:wrap">
          <span class="badge ${s5.timing_ok ? 'ok' : 'hot'}">check_events: ${s5.timing_ok ? 'PASS (0 rules)' : `${s5.broken_rules.length} broken`}</span>
          <span class="badge ${s5.replay_ok ? 'ok' : 'amb'}">replay: ${s5.replay_ok ? `EXACT (p=${s5.replayed_prob})` : esc(s5.replay_error)}</span>
        </div>
      </div>
      <div class="scroll-x" style="max-height:360px;overflow-y:auto">
        <table class="tbl" id="evTbl"><thead><tr><th class="num">Cyc</th><th class="num">ns</th><th>Phase</th><th>Event</th><th>Site(s)</th><th>Tile</th><th>16b DAC</th><th class="num">Res</th><th>Hardware Action</th></tr></thead>
        <tbody>${s5.events.slice(0, 350).map((e) => `<tr style="cursor:pointer" data-cyc="${e.cycle}"><td class="num">${e.cycle}</td><td class="num">${e.time_ns}</td><td><span class="badge ${e.phase_tag === 'INIT' ? 'blue' : e.phase_tag === 'PROCESS' ? 'ok' : e.phase_tag === 'QEC' ? 'hot' : 'vio'}">${esc(e.phase_tag)}</span></td><td class="mono"><strong>${esc(e.type)}</strong></td><td class="mono">${e.lane >= 0 ? `s${e.lane}` : '—'}${e.lane2 >= 0 ? `↔s${e.lane2}` : ''}</td><td class="mono">${e.tile >= 0 ? `T${e.tile}` : '—'}</td><td class="mono" style="color:var(--violet)">${e.dac_hex}</td><td class="num">${e.result}</td><td style="font-size:12.5px">${esc(e.desc)}</td></tr>`).join('')}</tbody></table>
      </div>`;
    const evTbl = $('evTbl');
    if (evTbl) evTbl.querySelectorAll('tr[data-cyc]').forEach((tr) => {
      tr.onclick = () => { ANIM.pause(); ANIM.seekCycle(Number(tr.dataset.cyc)); $('animator').scrollIntoView({ behavior: 'smooth', block: 'nearest' }); };
    });
  } else if (n === 6) {
    const s6 = d.stage6_execution;
    const refMap = new Map((s6.exact_reference || []).map((x) => [x.bits, x.prob]));
    const bars = s6.counts.map((c) => {
      const rp = refMap.get(c.bits);
      return `<div class="hist-row"><div class="mono"><strong>${esc(c.bits)}</strong></div><div class="hist-track"><div class="hist-fill" style="width:${Math.min(100, c.prob * 100)}%"></div>${rp !== undefined ? `<div class="hist-ref" style="left:${Math.min(99, rp * 100)}%"></div>` : ''}</div><div class="mono" style="text-align:right;font-size:12px">${c.count} (${(c.prob * 100).toFixed(1)}%)${rp !== undefined ? ` <span style="color:var(--hot)">[${(rp * 100).toFixed(1)}%]</span>` : ''}</div></div>`;
    }).join('');
    p.innerHTML = `
      <h3 style="margin:0 0 10px">Stage 6 — Multi-Shot Clocked Execution &amp; Hardware Loss Budget</h3>
      <div class="grid-2">
        <div>
          <div style="display:flex;gap:8px;flex-wrap:wrap;margin-bottom:10px">
            <span class="badge ok">Traced ${esc(s6.register)}: ${esc(s6.traced_word)}</span>
            <span class="badge blue">Yield: ${s6.shots_kept}/${s6.shots_requested} (${s6.herald_yield_pct}%)</span>
            ${s6.tvd !== null ? `<span class="badge ok">TVD vs Exact Statevector: ${s6.tvd}</span>` : '<span class="badge vio">Wide / Dynamic Circuit (Event Replay Verified)</span>'}
          </div>
          ${bars || '<p class="mute">All shots discarded at high optical loss injection.</p>'}
        </div>
        <div>
          <div style="font-size:12px;font-weight:700;color:var(--mute);text-transform:uppercase;margin-bottom:6px">Single-Photon Loss Budget</div>
          <table class="tbl"><thead><tr><th>Hardware Tier</th><th class="num">Link</th><th class="num">Read</th></tr></thead>
          <tbody>${s6.loss_budgets.map((lb) => `<tr><td>${esc(lb.label)}</td><td class="num">${lb.link_loss_pct.toFixed(2)}%</td><td class="num">${lb.read_loss_pct.toFixed(2)}%</td></tr>`).join('')}</tbody></table>
        </div>
      </div>`;
  }
}

function renderStage7Qec(p) {
  if (!LAST_QEC) {
    p.innerHTML = `
      <h3 style="margin:0 0 8px">Stage 7 — Live QEC Syndrome Extraction &amp; Real-Time 7nm FD-SOI Decoder</h3>
      <p style="font-size:13.5px;color:var(--mute)">Use the <strong>⚡ LIVE QEC SIMULATOR</strong> bar below the animator to inject faults into <strong>Steane [[7,1,3]] (13/16)</strong>, <strong>Surface d=5 [[25,1,5]] (49/64 across 4 chiplets!)</strong>, or <strong>PG(2,4) [[22,2,6]] (64/64)</strong>.</p>
      <button class="btn qec-btn" id="inlineQecBtn" type="button">▶ Run Live QEC Fault-Recovery Demo Now</button>`;
    if ($('inlineQecBtn')) $('inlineQecBtn').onclick = runLiveQec;
    return;
  }
  const q = LAST_QEC;
  p.innerHTML = `
    <div style="display:flex;justify-content:space-between;flex-wrap:wrap;gap:8px;margin-bottom:10px">
      <h3 style="margin:0">Stage 7 — ${esc(q.title)}</h3>
      <div style="display:flex;gap:6px;flex-wrap:wrap">
        <span class="badge hot">Fault: ${esc(q.fault_type)} on d[${q.fault_data_idx - 1}] (s${q.fault_site})</span>
        <span class="badge ${q.logical_preserved ? 'ok' : 'amb'}">${q.logical_preserved ? '✓ LOGICAL STATE RESTORED' : '⚠ DETECTED (d=2)'}</span>
        ${q.seam_checks !== undefined ? `<span class="badge blue">${q.seam_checks} OCS Seam Checks (${q.seam_pct}%)</span>` : ''}
      </div>
    </div>
    <p style="font-size:13.5px;margin:0 0 12px;padding:10px 14px;border-radius:8px;background:var(--bg2);border:1px solid var(--line)">
      <strong>7nm FD-SOI Tier-1 Decoder (${q.decoder_latency_ns} ns):</strong> ${esc(q.decoder_action)}
    </p>
    <div class="scroll-x" style="max-height:300px;overflow-y:auto">
      <table class="tbl"><thead><tr><th>Stabilizer</th><th>Ancilla Site</th><th>Data Support Sites</th><th class="num">Syndrome</th></tr></thead>
      <tbody>${q.checks.map((c) => `<tr><td><span class="badge ${c.kind === 'Z' ? 'blue' : 'vio'}">${c.kind}-Check #${c.index}</span></td><td class="mono">s${c.anc_site}</td><td class="mono" style="font-size:11.5px">${c.support_sites.map((s) => `s${s}`).join(', ')}</td><td class="num"><strong style="color:${c.syndrome ? 'var(--hot)' : 'var(--teal)'}">${c.syndrome} ${c.syndrome ? 'VIOLATED' : 'CLEAN'}</strong></td></tr>`).join('')}</tbody></table>
    </div>`;
}

// ==================== PART III: LARGE-SCALE TORUS & DHILLON-KARMARKAR OCS ====================
async function queryScaleOutFabric() {
  const fabric = $('scaleFabricSel').value;
  const src = Number($('scaleSrc').value) || 0;
  const dst = Number($('scaleDst').value) || 1;
  try {
    const res = await api('/api/pramatra/scaleout', { fabric, src, dst });
    const v = res.viz;
    $('scaleSrc').max = String(v.n - 1);
    $('scaleDst').max = String(v.n - 1);
    $('scaleSrc').value = String(v.src);
    $('scaleDst').value = String(v.dst);
    SCALE_ANIM.setViz(v);

    $('scaleBadges').innerHTML = `
      <span class="badge ok">DK-OCS: ${v.dk_hops} hop (${v.dk_il_dB} dB)</span>
      <span class="badge amb">Torus: ${v.torus_hops} hops (${v.torus_il_dB} dB)</span>
      ${v.baer_count ? `<span class="badge vio">${v.baer_count} Baer Subplanes</span>` : ''}
    `;
    $('scaleStats').textContent = `${v.n} Chiplets (${v.n * 16} Sites)`;
    $('scaleSummary').textContent = v.summary;

    // Render full multi-dimensional catalog table once/always updated
    $('scaleCatalogTable').innerHTML = `
      <table class="tbl">
        <thead><tr><th>Family</th><th>Fabric Architecture</th><th class="num">Chiplets</th><th class="num">Phys Sites</th><th class="num">d=12 Log Q</th><th class="num">Deg</th><th class="num">Diam (Hops)</th><th>Torus / CRT Embed</th><th>Baer Subplanes</th><th class="num">Worst IL (dB)</th></tr></thead>
        <tbody>${res.catalog.map((r) => `
          <tr>
            <td><span class="badge ${r.non_blocking ? 'ok' : 'amb'}">${esc(r.family)}</span></td>
            <td><strong>${esc(r.name)}</strong></td>
            <td class="num">${r.chiplets}</td>
            <td class="num">${r.phys_sites.toLocaleString()}</td>
            <td class="num" style="color:var(--teal)"><strong>${r.logical_d12 || '—'}</strong></td>
            <td class="num">${r.degree}</td>
            <td class="num"><strong style="color:${r.diameter_hops === 1 ? 'var(--teal)' : 'var(--amber)'}">${r.diameter_hops}</strong></td>
            <td class="mono">${esc(r.torus_embed)}</td>
            <td class="mono" style="font-size:11.5px">${esc(r.baer_subplanes)}</td>
            <td class="num">${r.worst_il_dB.toFixed(2)}</td>
          </tr>`).join('')}</tbody>
      </table>`;
  } catch (e) {
    toast(e.message, 'err');
  }
}

// ==================== BOOTSTRAP ====================
async function init() {
  $('themeBtn').onclick = () => {
    const cur = document.documentElement.getAttribute('data-theme') || 'dark';
    document.documentElement.setAttribute('data-theme', cur === 'dark' ? 'light' : 'dark');
  };

  ANIM = new PramatraAnimator($('chipCanvas'), $('waveCanvas'), {
    onUpdate: ({ cycle, totalCycles, playing, phase, event }) => {
      $('btnPlay').textContent = playing ? '⏸ Pause' : '▶ Play';
      const sc = $('cycScrub');
      sc.max = String(Math.max(1, Math.ceil(totalCycles)));
      sc.value = String(Math.round(cycle));
      $('narrCyc').textContent = `Cycle ${Math.round(cycle)} / ${totalCycles} · ${Math.round(cycle)}.0 ns`;
      $('narrText').textContent = event ? event.desc : 'Cycle 0: Photonic sites idle, awaiting resource-state switch (INIT)';
      const np = $('narrPhase');
      np.textContent = phase;
      np.className = 'badge ' + (phase === 'INIT' ? 'blue' : phase === 'PROCESS' ? 'ok' : phase === 'QEC' ? 'hot' : 'vio');
      document.querySelectorAll('.phase-pill').forEach((el) => el.classList.toggle('active', el.dataset.phase === phase));
    },
  });

  SCALE_ANIM = new ScaleOutAnimator($('scaleCanvas'), (nodeId, isShift) => {
    if (isShift) $('scaleSrc').value = String(nodeId);
    else $('scaleDst').value = String(nodeId);
    queryScaleOutFabric();
  });

  // Playback & mode bindings
  $('btnPlay').onclick = () => ANIM.togglePlay();
  $('btnReset').onclick = () => ANIM.reset();
  $('btnPrev').onclick = () => ANIM.stepEvent(-1);
  $('btnNext').onclick = () => ANIM.stepEvent(1);
  $('selSpeed').onchange = (e) => ANIM.setSpeed(e.target.value);
  $('cycScrub').oninput = (e) => { ANIM.pause(); ANIM.seekCycle(e.target.value); };

  document.querySelectorAll('#modeSwitch .mode-btn').forEach((b) => {
    b.onclick = () => setScaleMode(b.dataset.mode, true);
  });
  document.querySelectorAll('.phase-pill').forEach((el) => {
    el.onclick = () => {
      const ph = el.dataset.phase;
      if (ph === 'QEC' && !ANIM.jumpToPhase('QEC')) runLiveQec();
      else ANIM.jumpToPhase(ph);
    };
  });
  document.querySelectorAll('.stage-tab').forEach((tab) => { tab.onclick = () => selectStage(tab.dataset.stage); });

  $('qecCode').onchange = () => {
    const code = $('qecCode').value;
    const sel = $('qecTarget');
    if (code === 'steane713') {
      sel.innerHTML = [0, 1, 2, 4, 5, 6, 9].map((s, i) => `<option value="${i + 1}" ${i === 2 ? 'selected' : ''}>d[${i}] (s${s})</option>`).join('');
    } else if (code === 'code422') {
      sel.innerHTML = [5, 6, 9, 10].map((s, i) => `<option value="${i + 1}">d[${i}] (s${s})</option>`).join('');
    } else if (code === 'surface_d5_64') {
      sel.innerHTML = Array.from({ length: 25 }, (_, i) => `<option value="${i + 1}" ${i === 12 ? 'selected' : ''}>d[${i}] (Surface d=5)</option>`).join('');
    } else {
      sel.innerHTML = Array.from({ length: 22 }, (_, i) => `<option value="${i + 1}" ${i === 7 ? 'selected' : ''}>d[${i}] (PG(2,4))</option>`).join('');
    }
  };

  $('runBtn').onclick = compileAndRun;
  $('runQecBtn').onclick = runLiveQec;
  $('hero64Btn').onclick = () => {
    $('studio').scrollIntoView({ behavior: 'smooth' });
    setScaleMode('cluster_64', true);
  };
  $('heroQecBtn').onclick = () => {
    $('studio').scrollIntoView({ behavior: 'smooth' });
    setTimeout(runLiveQec, 350);
  };
  $('scaleFabricSel').onchange = () => { $('scaleSrc').value = '0'; $('scaleDst').value = '11'; queryScaleOutFabric(); };
  $('scaleRouteBtn').onclick = queryScaleOutFabric;
  $('scaleCycleBtn').onclick = () => {
    if (SWEEP_TIMER) { clearInterval(SWEEP_TIMER); SWEEP_TIMER = null; $('scaleCycleBtn').textContent = '⟳ Auto-Sweep Traffic'; return; }
    $('scaleCycleBtn').textContent = '⏹ Stop Sweep';
    SWEEP_TIMER = setInterval(() => {
      const mx = Number($('scaleDst').max) || 20;
      $('scaleDst').value = String((Number($('scaleDst').value) + 3) % (mx + 1));
      queryScaleOutFabric();
    }, 1700);
  };

  $('dlQpueBtn').onclick = () => {
    if (!LAST_COMPILE) return toast('Compile a circuit first.');
    const raw = Uint8Array.from(atob(LAST_COMPILE.stage5_pic_control.qpue_b64), (c) => c.charCodeAt(0));
    downloadBlob(raw, `pramatra_${SCALE_MODE}.qpue`, 'application/octet-stream');
  };
  $('dlTsvBtn').onclick = () => {
    if (!LAST_COMPILE) return toast('Compile a circuit first.');
    downloadBlob(LAST_COMPILE.stage5_pic_control.tsv, `pramatra_${SCALE_MODE}_control.tsv`, 'text/tab-separated-values');
  };

  // Load everything from live Julia server
  try {
    const [info, arch, audit, exs] = await Promise.all([
      api('/api/info'),
      api('/api/pramatra/arch'),
      api('/api/pramatra/audit'),
      api('/api/pramatra/examples'),
    ]);
    $('serverBadge').textContent = `Julia ${info.julia} · ${info.threads}T · Live`;
    $('serverBadge').className = 'badge ok';
    renderArch(arch);
    renderAudit(audit);
    EXAMPLES_4X4 = exs.examples_4x4 || exs.examples || [];
    EXAMPLES_64  = exs.examples_64 || [];
    renderPresets();
    await Promise.all([compileAndRun(), queryScaleOutFabric()]);
    initFlowAsicStudio(api, toast, (qasmCode, flowName) => {
      $('qasmInput').value = qasmCode;
      $('presetDesc').textContent = `Loaded compiled OpenQASM 2.0 from JuliaXLS FlowAlgebra (@flow ${flowName})`;
      $('studio').scrollIntoView({ behavior: 'smooth' });
      setTimeout(compileAndRun, 250);
    });
  } catch (e) {
    $('serverBadge').textContent = 'Connection error';
    $('serverBadge').className = 'badge hot';
    toast(`Backend initialization failed: ${e.message}`, 'err');
  }
}

init();
