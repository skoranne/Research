# PRAMATRA video: factual basis

Collected 2026-12-28 from worktree `cv-qpu-66c517` at HEAD `43c8377`. Paths are relative to the repo root.
`R/` stands for `julia/MetaFD/results/`, `M/` for `LaTeX/monograph/`, `W/` for `julia/MetaFD/pramatra_web/static/`.
Live site: http://localhost:8795/. The API needs the `pw-token` meta value; the routes are in `julia/MetaFD/pramatra_web/serve.jl:100-176`
(`/api/info`, `/api/pramatra/{arch,audit,examples,scaleout,pgnq,flow/presets,flow/compile,asic/build,asic/reprogram,compile,qec}`).

**Read this first.** Everything below comes from simulation: FDTD, Monte Carlo, or a GDSII generator. No chip has been fabricated or measured, and no photon has been detected.
Wherever the narration says "verified", it means "verified in simulation". Items marked **CLAIM-CHECK** use stronger wording than the evidence supports.

---
## 1. What PRAMATRA is
- It is a one-way, measurement-based photonic QPU: a 4×4 grid of 16 qubit sites (s0..s15). Each site holds one live photonic lane in a delay loop, which is fed heralded GHZ-3 or TLS nodes and wired to 24 nearest-neighbour link tiles, or all-to-all through a PG-OCS. (W/index.html:143)
- Four inner "crossing sites" (s5, s6, s9, s10) send photons through multimode crossings rated at 1.6 mdB on their way to the perimeter detectors. (W/index.html:144)
- The native operations are a CZ link tile (heralded, 50 % unboosted or 75 % Grice-boosted) and the one-qubit step H·Z(α), which teleports the state onto a fresh node. Every single-qubit unitary needs at most 2 such steps. Feed-forward runs through a Pauli frame: x ← s⊕parity, φ ← πx+p_b. (W/index.html, section 3)
- Event vocabulary: NODE, BOND, LINK, HERALD, PHASE, READ, CLICK, READZ, CLICKZ, BIT. (W/index.html; R/pramatra/shor15_boosted_trace.tsv header)
- There are two entanglement substrates. (A) All-photonic guarded-leaf MBQC with Grice 75 % fusion (`src/oneway.jl`, `src/qpuleaf.jl`). (B) TLS ¹⁶⁷Er³⁺:LiNbO₃ spin-photon cavities (`src/tlsqpu.jl`). (W/index.html:180-182)
- v1 → v2 audit: the review found 5 EM/calibration defects and 4 architectural bottlenecks. (M/ch01_scope.tex:38-54)
- The monograph has 16 chapters and 2 appendices (M/ch01..ch16, app_a, app_b). The commit messages give its length as 91, 93 and 96 pages at successive steps (git log 665b6d3, 53229ac, 544e586).
- Two die variants exist: `sin810` (passive Si₃N₄ + TiN heaters, 810 nm, room temperature) and `soi1310` (SOI/SiN hybrid with EO, 1310 nm). (pramatra_asic/gen_pramatra_asic.jl:1-6)
- Simulation only: FDTD fields, tile S-matrices, Monte-Carlo QEC, GDSII (DRC/LVS run against an *assumed* 27-rule deck), the `.qpue` replay, and LLM/OCS traffic.
- Not built: the chip, the sources, the detectors, the FPGA firmware and the decoder ASIC. The BOM in Section 15 is a priced plan only.
**Visuals**
- 4×4 site grid with the 24 link tiles; take the site and tile lists from `/api/pramatra/arch` (JSON).
- A lane-timeline animation driven by `R/pramatra/shor15_boosted_trace.tsv` (TSV: cycle, time_ns, event, lane, lane2, node, node2, tile, try, phase_rad, dac, result, step).

## 2. Physics
- Qubit encoding: dual-rail photons, with MZI and coupler tiles acting as beam splitters. (M/ch02_bloch_gates.tex:126)
- The HOM / two-qubit gate background is in M/ch02_bloch_gates.tex:208. Distinguishability enters the model as the visibility V.
- Bosonic permanent bridge: the FDTD S(λ) is fed into Fock amplitudes. (M/ch03_fdtd.tex:16)
- Source (squeezing check): at pump 0.003 and 20 pts/λ, |U|²=1.01654, |V|²=0.01652, so |U|²−|V|²−1 = 1.7e-05. At pump 0.010 and 14 pts/λ, |U|²=1.19002, |V|²=0.18784, deviation 2.2e-03; the source attributes this to pump depletion. (R/pramatra/proof.txt:17-18)
- PPT minimum eigenvalue: 0.7739 lossless, 0.7965 at 10 % loss, 0.8869 at 50 % loss (pump 0.003). At pump 0.010 the values are 0.4310, 0.4879 and 0.7155. A value below 1 means entangled. (proof.txt:17-18)
- Directional coupler (h=0.032 µm, Lc=8.0 µm, 1310 nm SOI): cross = 0.44275 / 0.49603 / 0.55212 across 3 λ; |S|² ≤ 0.9999, which is passive. (R/pramatra/fdtd_v2.txt:12)
- 810 nm SiN: n_eff = 1.83370, cladding 1.453; L50 = 2.982 µm, L100 = 11.687 µm, κ = 0.09022 rad/µm. (fdtd_v2.txt:18-21)
- Phase shifter / MZI checked against Born cos²(φ/2) at 4 DAC words: max error 0.00093. At DAC 0x4000 (π/2), T_cross = 0.49907. (R/pramatra/shor_full_e2e_fdtd.txt:20-24)
- Thermo-optic heaters: SOI untrenched P_π = 13.4 mW; SiN untrenched 87.9 mW, trenched 63.3 mW; SiN 810 nm trenched 39.2 mW. Settle-99 % time 19.5–46.2 µs. (R/pramatra/multichip_system_sim.txt:2-6)
- TLS: the emission-efficiency parameter is 0.0385, fitted to a Purcell factor of 177 (Q = 1e5, V = 0.55 µm³) taken from a cited measurement. (julia/MetaFD/src/tlsqpu.jl:27)
- Brown–Maclay / Green's function: no PRAMATRA-specific numbers turned up in this pass. The nearest material is the "truncated Green-function stencil" in the NESL kernels (CLAUDE.md), which is not QPU physics. **CLAIM-CHECK:** do not narrate this as part of PRAMATRA without a source.
- LiNbO₃ SHG check: |E2f|/|Ef| = 3.1010e-04. (R/ocs/summary.txt)
**Visuals**
- Bloch-sphere animation of the H·Z(α) teleport step.
- Coupler power transfer versus length, using `R/pramatra/couplers.json` and `R/pramatra/corners.json` (JSON runs[]: Lc, h, width, gap, lams[], cross[], total[], reflected[]).
- MZI cos² curve with the 4 FDTD points from shor_full_e2e_fdtd.txt:21-24.

## 3. Entanglement
- GHZ tile at 1.310 µm: announces with probability 0.031469 (ideal 1/32 = 0.031250) and fidelity 0.99999. At 1.308 µm and 1.312 µm the fidelity is 0.99929 and 0.99907. (R/oneway/design.txt:2-6)
- Link tile success 0.50073 (ideal 0.5); gate fidelity on success 0.99999 at 1.310 µm. (design.txt:3)
- Mermin / CHSH against V: V=1.000 gives 4.0000 / 2.8284; V=0.995 gives 3.9551 / 2.8002; V=0.95 gives 3.5649 / 2.5535; V=0.9 gives 3.1591 / 2.2942. At V=0.8, CHSH = 1.8215, below the bound of 2. Mermin bounds are 2 and 2.828. (R/pramatra/proof.txt:1-10)
- The announcement probability is 0.03159 (ideal 1/32). (proof.txt:11)
- Statistics: for 5σ above 2√2 at V=0.995 you need 382 six-photon inputs, using six detectors at 93.4 %. CHSH needs 80 announced states per setting, which is 15261 inputs. The **detection loophole stays open**. (proof.txt:12-13)
- One combined field solution of the GHZ and read tiles gives Mermin 3.9998, with largest |<XXX>| = 0.0163. (proof.txt:14)
- Grice boosted fusion succeeds with p = 0.750000 and uses 218 exact Fock patterns plus 2k ancilla photons per link. (M/ch01_scope.tex table)
- PNR: 148 of the 218 Grice patterns put ≥2 photons on one detector. Click-only SNSPDs therefore drop success from 75 % to <28 %. (`/api/pramatra/audit` hard_truths rank 3)
**Visuals**
- Mermin and CHSH versus V, plotted from proof.txt:1-10 (parse with regex), with the classical bound lines drawn in.
- GHZ tile |Hz| field from `R/pramatra/field_ghz.bin`. Format: 2×Int32 dims, then UInt8 |Hz| scaled ×255. The reader is in scripts/102_pramatra_page.jl:411, the writer in scripts/103_tiles2.jl:61.

## 4. The PIC ASIC
- Die: 5.0 × 5.0 mm, with a 20-channel 127 µm V-groove array. The macros are independently addressable, with no serial chain between them. (gen_pramatra_asic.jl:8-16; M/ch05_asic_gds.tex:7-20)
- Macro 1 (W01-04): a non-blocking 4×4 3-stage Beneš WINC OCS with 6 WINC MZIs, 12 heaters of 240 µm and 2 crossings at 90°.
- Macro 2 (W05-08): a passive, path-matched 4-mode link tile, FDTD-calibrated.
- Macro 3 (W09-16): a Grice 8-mode 75 % boosted Type-II CZ fusion tile, U8 = (H4even ⊕ H4odd)·P8.
- Macro 4 (W17-18): a push-pull read / feed-forward MZI. The soi1310 die uses a 1.5 mm GSG EO section; the sin810 die uses a 240 µm thermal heater.
- Macro 5 (W19): a propagation-loss racetrack, R = 45 µm. **Length discrepancy:** 26.3 mm in gen_pramatra_asic.jl:15, 27.27 mm in M/ch05_asic_gds.tex:13.
- Zone D (W00): hexagonal Sinai-billiard QRNG, a = 30 µm, disc r = 22.8 µm. Zone E: the PCM strip.
- Sign-off: 0 KLayout DRC violations across 27 rules, 0 LVS violations, R_min ≥ 29/34 µm, 7/7 planted faults caught. **CLAIM-CHECK:** the rules are an *assumed* MPW deck (pramatra_asic/rules.drc), not a foundry deck (M/ch15_limits_repro.tex:9). The site also uses the word "foundry-ready" (gen_pramatra_asic.jl:4).
- Reprogrammable GDSII `pramatra_reprog_pg2_q4_x_pg2_q4.gds`: 53918 bytes, 832 polygons. Extraction gives 304 waveguide polys (median width 0.840 µm), 44 coupler zones, 64 bilayer crossings and 20 heaters of 240 µm. (shor_full_e2e_fdtd.txt:11-12)
- Output files: `pramatra_asic/out/pramatra_4x4_{sin810,1310}.{gds,json}` and `pramatra_asic_layout.png`.
- WINC switch: 0.032 dB per stage, 0.128 dB over 4 stages, 2.19 dB at 136 ports. (M/ch04_tiles_switching.tex:102)
- Materials and PDKs: FD-SOI, GF Fotonix and SiN JSON PDKs plus a 3D trapezoidal FDE (commit 63bb8e3; M/ch03_fdtd.tex:57). TFLN is used for the OCS MZI and LiNbO₃ for EO.
**Visuals**
- Draw the die from `pramatra_asic/out/pramatra_4x4_sin810.json` (manifest) or the GDS. There is a reader at `pramatra_asic/gdsii.jl`; a static image is `R/pramatra/pramatra_asic_layout.png`.
- Zoom macro by macro, using the zone and port list above.

## 5. FDTD analysis of the PIC
- The compact 4th-order solver shows order p = 4.000 (Yee: 1.998). Its error is 91× to 824× smaller than Yee's between N = 16 and 48 (N=48: 5.445e-06 vs 4.485e-03). (R/pramatra/fdtd4_complex_vv.txt:2-6)
- 9-layer Bragg cavity compared with TMM: at h = 0.006 µm, dλ = 0.043 nm (Yee: 0.295 nm). The sharp-interface order is 2.87 (Yee 2.21). (fdtd4_complex_vv.txt:8-11)
- Micro-ring (R = 1.9 µm): FSR 25.6 nm against 25.9 nm theory, Q = 217–260; at h = 0.026 µm the drift is 0.00 nm (Yee: +5.32 nm). (lines 13-15)
- PhC nanobeam: compared against an independent 2D FDFD solver, λ = 1.3747 µm. (lines 17-20)
- Link-tile trim across 3 grids (h = 0.032, 0.020, 0.016 µm): link infidelity 1.16e-06, 5.17e-07 and 7.34e-07 at 1.310 µm; trim +0.9928, +0.9610 and +1.1052 rad. (R/pramatra/fdtd_v2.txt:2-10)
- Passive zero-trim 1310 nm link tile: F = 0.999746 (untrimmed v1: 0.30), runtime 481.5 s. The 810 nm SiN tile gives 0.999690. (fdtd_v2.txt:16,22)
- Read tile phase error, worst case: +0.0101 rad at −3π/4. (design.txt read-tile lines) After the fix this becomes +0.00227 rad. (fdtd_v2.txt:13)
- Pessimistic stress test (7 corners, grid 153×1305, 542.8 s): cross state, pessimistic stacked corner IL 0.035 dB, XT −21.5 dB. With trim, bar state IL 0.055 dB, XT −19.7 dB. (R/pramatra/review_fdtd_pessimistic_gfnq.txt:5-13)
- Coupler corners mapped to Grice PTM error: nominal 1.335e-06; realistic 9.164e-05; 3σ 1.236e-04; pessimistic (dw = −20 nm, LER 4 nm) 1.484e-04. (same file, lines 17-20)
- OCS sensitivity: R_min 6.7 µm gives T = 0.7811; R_min 27 µm gives T = 0.9988. LER of 4 nm gives XT −18.1 dB. (R/ocs/summary.txt; R/ocs/sensitivity.csv)
- Statistical audit, 2000 shots per circuit: TVD from 0.0000 to 0.0238. **CLAIM-CHECK:** the run was noiseless, single-λ and V = 1 (R/pramatra/fdtd_stat_audit.txt:1).
- Live FDTD of the GDSII coupler: κ = 0.49957 nominal, 0.49376 at 3σ. (shor_full_e2e_fdtd.txt:17-18)
- Palomar WINC MZI (grid 215×2769): cross IL 0.0265–0.0442 dB over CWDM4. The 1×4 selector tree has IL 0.025–0.032 dB. (R/pramatra/palomar_ocs_llm_fdtd.txt:2-12)
**Visuals**
- `R/pramatra/field_link_{1..4}.bin`: 2×Int32 dims (74, 757), then UInt8 |Hz|; transpose when rows < cols, as in 102_pramatra_page.jl:411. `R/qpu22/field_cnot.bin` uses the same format.
- Log-log convergence of compact-4 against Yee, from fdtd4_complex_vv.txt:2-5.
- Corner radar or bars from review_fdtd_pessimistic_gfnq.txt:7-13 (T_crs, T_bar, IL, XT, RL).
- `R/ocs/sensitivity.csv` (sweep, param, value, T_cross, XT_dB, RL_dB).

## 6. Design and optimisation
- The canonical trim optimises all 8 link outcomes. The earlier 4-outcome trim caused a −π/2 branch jump. (M/ch01_scope.tex table)
- Passive path matching: L50 = 8.584 µm, L100 = 19.403 µm, bump amplitude 1.2142 µm, so the heater runs at zero power. (fdtd_v2.txt:15)
- The thermal settle-99 % times listed above set the reconfiguration speed. Air trenches reduce 10 µm crosstalk from −19.2 dB to −74.4 dB (SOI). (multichip_system_sim.txt:2-3)
- Corner sensitivities: dθ/dw = +0.0011 rad/nm; dθ/dn = −1.704 rad per unit Δn. (multichip_system_sim.txt:8)
- 16-chiplet yield Monte Carlo (500 ensembles): without active timing lock, yield is 0.0–0.2 % (configs A–D). With a <0.4 ps fibre timing lock (E), yield is 94.6 %. (multichip_system_sim.txt:9-13)
- Loss budget, link / read photon, by architecture (R/pramatra/qpu44.txt:2-9):
  - grid_today: 11.84 / 13.84 %
  - pgocs_target: 9.25 / 10.87 %
  - pgocs_sin: 6.55 / 8.26 %
  - proto_810nm: 65.53 / 71.33 %
- **Discrepancy:** the live API `/api/pramatra/arch` reports grid_today as 11.9 / 13.91 %, because it adds 0.07 % crossings. The site text quotes "6.55%–11.82%" (W/index.html:417).
- Split-T (300 K SiN + 2 K SNSPD): demonstrated end to end 23.45 %; aspirational 9.75 % (19.6 % e2e) and 3.25 % (13.8 % e2e). (M/ch06_hardware_bom.tex:54-56)
**Visuals**
- Stacked bar of loss per architecture from `/api/pramatra/arch` (JSON architectures[].breakdown[] with part and pct).
- Yield bars for configs A–E.

## 7. Compiler and transpiler
- Pipeline: OpenQASM 2.0 front end (`qc_q…`), a 6-pass photonic transpiler (`src/qpuopt.jl`), a SABRE lookahead 4×4 router, then native lowering, minimum-width scheduling and 16-bit DAC words. (M/ch08_compiler_transpiler.tex:7-76)
- Shor-15: two-qubit gates 44 → 5, links 125 → 14, clock cycles 925 → 133; the largest change in any readout probability is 1.7e-16. (R/pramatra/shor.txt:2-3)
- Shor-21: two-qubit gates 48 → 20. (fdtd_stat_audit.txt:2)
- Routing: on Shor-21 the greedy router needed 8 SWAPs and SABRE needs 3. The on-chip Beneš/Palomar OCS reaches 0 SWAPs at 0.128 dB. (M/ch01_scope.tex table)
- MINSPM comparison: all 18 named circuits AGREE, up to bv100 (101 q) and adder32 (66 q, 1475 links). (R/pramatra/minspm_verify.txt:3-20)
- Fuzzing: 60 of 60 random circuits agree; 37 of 37 planted bugs were detected. (minspm_verify.txt:22-23)
- Full corpus: 348 files, 284 AGREE, 0 DIFFER, 64 skipped (QASM 3: 15, refused: 17, too entangled: 10, too long: 22). Up to 500 qubits and 20806 links; worst deviation 2.64e-13 (std) and 1.37e-12 (boosted). (R/pramatra/qasm_full_regression.txt:8-18)
- `.qpue` causality check plus replay passed on 177 circuits; the 4×4 router was verified on 96 circuits; the FDTD-DAC allowed-readout rate is 98.93 % over 250 circuits. (qasm_full_regression.txt:19-21)
**Visuals**
- Gate-count funnel (44→5, 125→14, 925→133).
- Corpus regression scatter from `R/pramatra/qasm_full_regression.csv` (corpus, name, qubits, status, peak_lanes, links, tries_std, tries_boosted, dev_std, dev_boosted, replay_ok, fdtd_allowed, route44_swaps, route44_dev, note, seconds).
- Example QASM files: `julia/examples/pramatra/{bell,shor15,shor21}.qasm` and `R/pramatra/shor15_transpiled.qasm`.

## 8. Control theory and clock
- The FSM runs at 1 GHz, 1 cycle = 1 ns. Assumed latencies: detector 4 cycles, phase settling 3, switch 1. (R/qpuclock/clock.txt:1)
- shor15 runtime with 1 tile of each kind is 1438 cycles; with 32 it is 1033. The detector delay dominates: 389 cycles at 1, 15896 at 64. (clock.txt:4)
- `.qpue` format: 32-byte header (magic "QPUEVT01", UInt32 record size 40, UInt32 lanes, UInt64 events, UInt32 MHz) plus padded JSON metadata. Each 40-byte record holds cycle u64, phase f64, node u32, node2 u32, step u32, lane u16, lane2 u16, tile u16, try u16, dac u16. (M/ch09_runtime_microcode.tex:62-80)
- DAC word = round((θ mod 2π)/2π · 65536) mod 65536. The step size is 2π/65536. (same)
- Blind Shor `.qpue` sizes: N=15 has 63194 events (2527880 B); N=35 has 396516 events (15860760 B). (shor_full_e2e_fdtd.txt:27-36)
- Guarded leaves: GHZ-3 leaves guard against photon loss (M/ch07_protocol.tex:35). Each guarded 50 % link (k=6, m=3) costs 38 photons and 24 cycles at 41.7 MHz. A Grice-boosted link (k=5, m=3) costs 40 photons and 20 cycles. A direct link costs 5 photons and 12 cycles, and one lost photon kills the run. (`/api/pramatra/audit` efficiency)
- Delay loops are 10–40 ns of fibre, or a 10 ns SiN spiral costing 1.71 % loss. (qpu44.txt:6)
- 7-stage bitstream: FlowAlgebra → … → stage 07 PNR REM + continued fractions. (M/ch16_flow_gfnq_reprog_asic.tex:165; shor_full_e2e_fdtd.txt:28)
**Visuals**
- Gantt chart of lane events from `R/qpuclock/bv100.tsv` or `qpe5_iterative.tsv` (same TSV columns as Section 1).
- Byte-layout animation of one 40-byte record, parsed live from `R/pramatra/shor15_blind_e2e.qpue`.
- Cycles versus tile count and detector delay, from `R/qpuclock/algorithms.csv` / `clock.txt`.

## 9. QASM IDE / web studio
- Site title: "PRAMATRA 4×4 Photonic QPU — Architecture, QASM IDE & Live PIC Animator".
- Sections: (1) how the 4×4 PIC-ASIC works; (2) entanglement (Grice + TLS); (3) gates and clocked control; (4) Palomar scale-out and QLDPC; a critical review; the interactive studio (16Q native and 64Q, i.e. 4×(4×4)); a stage-by-stage compile pipeline; (5) torus vs Dhillon–Karmarkar PG(2,q); (6) FlowAlgebra → 7-stage bitstream → reprogrammable ASIC. (curl / h2 list)
- What a user can do: edit and run QASM, watch every compile stage and the animation on the chip, load examples, run the 64Q scale-out demo, watch live Steane [[7,1,3]] (13 lanes) and surface d=5 QEC recovery, open the error/loss audit, inspect the 7-stage bitstream, export project JSON, and build or reprogram real binary GDSII. (W/index.html:38-46; API routes)
- JS: `app.js`, `animator.js`, `scaleout_anim.js`, `flow_asic_ui.js`. The older page is `web/pramatra/index.html`.
- Studio server tests: `julia/MetaFD/test/t_pramatra_web.jl`.
**Visuals**
- Screen captures of http://localhost:8795/, or re-create the IDE flow with POST `/api/pramatra/compile` JSON output.

## 10. Shor's algorithm
- Compiled demonstrator (shor15.qasm, N=15, a=7). Kept-run rates (shor.txt:4-12): ideal 777/800 (97.1 %); 1 % loss 442 (55.2 %); 3 % 158 (19.8 %); 5 % 35 (4.4 %); 10 % 0. v2 boosted at 1 % loss keeps 453/800 (56.6 %) and uses 698 photons in total against 1242 for v1.
- The readout only ever shows y ∈ {0,2,4,6}, as expected, and recovers r = 4, giving 15 = 3×5.
- **CLAIM-CHECK:** Shor-15 and Shor-21 compile modular exponentiation over the known cyclic subgroup (Smolin 2013), so the circuit already encodes the answer. (M/ch15_limits_repro.tex:11)
- The Shor-15 readout pattern cannot reveal sign errors. This is the caller's point; no source line in this pass states it directly, but the y-distribution is insensitive to it.
- "Blind" Beauregard circuits (shor_full_e2e_fdtd.txt:5-8, 27-36):

  | N | a | qubits | t | QASM ops | kept | r | hit rate | result | runtime |
  |---|---|---|---|---|---|---|---|---|---|
  | 15 | 7 | 11 | 3 | 2039 | 32/32 | 4 | 78.1 % | 15 = 3×5 | 70.3 s |
  | 21 | 2 | 13 | 4 | 6249 | 32/32 | 6 | 59.4 % | 21 = 3×7 | 459.1 s |
  | 33 | 5 | 15 | 5 | 11989 | 16/16 | 10 | 68.8 % | 33 = 3×11 | 2522.6 s |
  | 35 | 2 | 15 | 5 | 11854 | 16/16 | 12 | 68.8 % | 35 = 5×7 | 2890.3 s |

- **CLAIM-CHECK:** these use only 16–32 shots, and the "kept" counts are under the FDTD tile model without the loss sweep. The phrase "zero factor knowledge" is the script's own wording.
- v1 at V=0.995 fails Shor-21 (TVD = 0.423). Deterministic emitters recover 21 = 7×3. (M/ch01_scope.tex table)
- PRAMATRA plan ops: 13681 (N=15) and 86009 (N=33). (shor_full_e2e_fdtd.txt:5-7)
**Visuals**
- Histogram of y for each loss level, from shor.txt:4-13.
- A continued-fraction animation for r = 4, 6, 10, 12.
- Kept fraction against loss (1/3/5/10 %).

## 11. Debug and verification
- Rules: tests run before every commit (`tools/test_all.sh`), goldens change only on purpose, and each new area gets a mutation file. (CLAUDE.md; julia/MetaFD/test/TESTING.md)
- PRAMATRA test files: t_oneway, t_qpu22, t_qpu44, t_qpu_bch, t_qpuclock, t_qpuopt, t_qpupro, t_qpuqec, t_scaleout256 ("78/78", M/ch15_limits_repro.tex:59), t_tlsqpu, t_cvqpu and t_pramatra_web, each with a matching `mutations_*.jl`.
- Bugs found and fixed:
  - chip2d monitors placed 0.48 µm from the source produced gain |S|² = 1.0012.
  - Linearised chip_dn gave a +0.0101 rad phase error.
  - The 4-outcome trim caused a branch jump.
  - The v1 untrimmed tile had F = 0.30.
  - The greedy router left only 3 of 1200 runs surviving on QPE-1/3.
  - `append!` blow-up made the [[144,12,12]] decoder run out of memory; it was replaced by UInt64 bitvectors (<1 MB, 40 ms).
  (M/ch01_scope.tex:38-54)
- pic2d modal-weight bug fixed (commit 8d7662b). The "Research-studio" optical multiplier bug, where the output was flat, was fixed with a residual of 0.0012 (R/ocs/summary.txt).
- MINSPM failures archived: `R/oneway/minspm_error_{275,287,391,398}.qasm`.
- Fuzzing: `R/oneway/fuzz.txt`; 37/37 planted bugs caught (minspm_verify.txt:23).
- **CLAIM-CHECK:** "verified" in commit titles means agreement in simulation, or against MINSPM, which is a simulator.
**Visuals**
- Table of each bug with its before → after numbers.
- Mutation-kill matrix built from the test/mutations_*.jl names.

## 12. QEC
- v1 loss threshold: at 2 % loss, a larger d still helps (0.0573 / 0.0397 / 0.0183 for d = 3/5/7). At 3 % loss it hurts (0.1447 / 0.1797 / 0.2150). (R/pramatra/qec.txt:3-5)
- v1 sign errors at 1 % loss: at merge 5e-4 a larger d already hurts (0.1080 / 0.1600 / 0.1970). (qec.txt:13)
- Flagging (scaleout.txt:2-9), merge 0.0025, d = 7:
  - v1, flag 0 → flag 0.95: 0.4930 → 0.1330
  - v2, flag 0 → flag 0.95: 0.0350 → 0.0010
- Bitvector BP+OSD-2 produced a "15× sign-error threshold jump". (M/ch12_qec_scaleout.tex:14)
- Circuit-level threshold sweep (scaleout_256_qec.txt:13-20): at p_2q = 0.006, surface d = 5/7/11 fail at 0.0100 / 0.0100 / 0.0050. At p_2q = 0.010 they fail at 0.0650 / 0.0575 / 0.0725, so there is no improvement with d at that point.
- Photon loss per photon (R/qpuqec/summary.txt), surface d=13: 0.001 at 0.004 loss, 0.592 at 0.008 loss. [[144,12,12]]: 0.007 at 0.005, 0.996 at 0.008.
- Photons per logical qubit per round: surface d=13 needs 13974; BB [[144,12,12]] needs 1380.
- BCH catalog: GF(2^m) for m = 3..7 (R/pramatra/bch_scaleout.txt:3-17). Steane on 13 lanes fails 0.0130 at m = 1e-4 and 0.0520 at V = 0.995 (line 22).
- Decoder: two tiers. Tier-1 BP+peeling runs in 4.0–4.8 ns; tier-2 OSD-2 takes 653–20410 ns. Modelled 7 nm ASIC: 0.54–2.63 mm², 6.5–105.7 mW. (R/pramatra/gates45_fiber_rtdec.txt:7-14)
- **CLAIM-CHECK:** the decoder ASIC is an analytical model; no RTL or synthesis was found.
- A CPU-only decoder falls behind: ρ_CPU = 1577.6 for d = 11, and 100× FPGA gives ρ = 15.78, which "NEEDS PARALLEL PIPELINE". (multichip_system_sim.txt:18)
**Visuals**
- Failure versus loss curves for each code, from `R/qpuqec/loss.csv` (code, n, k, d, photons_per_logical_round, then failure at 0.002–0.01).
- Threshold crossing plot from scaleout_256_qec.txt:15-20.
- Lattice animation of the Steane [[7,1,3]] code on 13 lanes.

## 13. OCS
- TFLN 2×2 MZI at 1550 nm: cross IL 0.005 dB, XT −61.5 dB; bar IL 0.014 dB, XT −57.2 dB. (R/ocs/summary.txt)
- Palomar 136×136 fabric, PG(2,5)×5: IL min / mean / p99 / max = 2.22 / 2.62 / 2.77 / 2.79 dB, against a 2.0 dB MEMS reference; worst XT −47.8 dB. (palomar_ocs_llm_fdtd.txt:21-22)
- PG(2,9) link, 400G-FR4 PAM4: switch IL 0.515 dB, margin +4.87 dB, post-FEC BER 0. (palomar_ocs_llm_fdtd.txt:15-16)
- LLM pool on 91 engines: 9100/9100 tokens, 0 collisions, 42563 tok/s; weight memory 390.2 GB → 81.9 GB, a 4.76× reduction. **CLAIM-CHECK:** this is a traffic simulation, not a hardware run.
- BF16 OCS: the 112,560-gate GDSII is built by `ocs/gen_bf16_ocs_gds.jl`; SECDED(22,16) traces are in `R/ocs/trace_bf16_photon*.csv`.
- Torus vs Dhillon–Karmarkar is covered in website section 5. PG(2,4) uses CRT torus Z3×Z7; PG(2,9) uses Z7×Z13. (review_fdtd_pessimistic_gfnq.txt:32-36)
- Heralded OCS queue for d = 11: mean 28.3 ns. The distilled queue averages 117.8 ns, and 87 % of waits exceed 100 ns. (multichip_system_sim.txt:16-17)
**Visuals**
- PG(2,q) incidence graph (Fano plane first), using numbers from `/api/pramatra/pgnq`.
- `R/ocs/optical_multiplier.csv`, `R/ocs/amp_phase*.png`.
- WINC MZI spectra from palomar_ocs_llm_fdtd.txt:3-6.

## 14. Scale-out
- PG(n,q) scale-out table (review_fdtd_pessimistic_gfnq.txt:32-45):

  | geometry | chiplets | physical sites | logical qubits (d=12) | IL real (dB) | IL pessimistic (dB) |
  |---|---|---|---|---|---|
  | PG(2,2) | 7 | 112 | 0 | 0.78 | — |
  | PG(2,5) | 31 | 496 | 12 | 0.95 | — |
  | PG(2,9) | 91 | 1456 | 60 | 1.15 | — |
  | PG(3,16) | 4369 | 69904 | 2904 | 4.09 | 8.87 |

  **CLAIM-CHECK:** "EXACT" in that table refers to the incidence algebra, not to hardware.
- Seams: direct fibre with 5.4 % seam loss makes things worse with d (d = 3/5/7: 0.0280 / 0.0530 / 0.0830). Heralded seams give 0.0280 / 0.0240 / 0.0110. (scaleout.txt:20-22)
- Direct seams destroy QLDPC codes, with 99.6 % failure. Distillation helps only once V ≥ 0.9998. (audit rank 4)
- 256-qubit codes (scaleout_256_qec.txt:6-12):
  - Surface d=11: 121 qubits, 241 lanes, 16 chips, 28 % seams
  - BB [[144,12,12]]: 288 lanes, 18 chips, 58.6 % seams
  - Regime-3 failures (V = 0.995 today): d=5 0.0025, [[72,12,6]] 0.0050
- Physical-to-logical: one 4×4 chip holds 1 distance-3 logical qubit (Steane). 256 distance-12 logical qubits plus T-factories need 5,824–8,736 sites, i.e. 364–546 chiplets. (audit rank 5)
- Fibre reservoir (gate 4): the [[144,12,12]] configuration with 6 tracks and 8 pool slots underflows 0.92 % of the time, with p99 wait 50 ns. (gates45_fiber_rtdec.txt:6)
- 64Q demo: 4×(4×4) in the studio (W/index.html:44).
**Visuals**
- Grow the grid 4×4 → 4×(4×4) → PG(2,5) with 31 chiplets → 256 qubits, using `/api/pramatra/scaleout` and `/api/pramatra/pgnq` JSON.
- Seam-type comparison bars from scaleout.txt:19-23.
- The image `R/pramatra/pramatra_scaleout256_verify.png`.

## 15. Hardware BOM and assembly (Phase-1A <$20k, 810 nm, room temperature). Source: M/ch06_hardware_bom.tex:68-85
Assembly order:
1. Optical table: a 600×900 mm breadboard, 3-axis V-groove stage and Peltier TEC with PID control ($500).
2. Pump laser: 405 nm VHG CW diode, 40–100 mW, <1 MHz linewidth, with TEC ($1,400).
3. Pair source: Type-II ppKTP, 10 mm, 405 → 810 nm, with oven, dichroics, 3 nm bandpass filters and PM collimators ($1,550).
4. PIC: 5×5 mm passive SiN + TiN MPW die (Ligentec / Cornerstone) carrying the Beneš OCS, link tile, Grice tile and PCM, with V-groove attach.
5. Fibre: PM780-HP delay coils (10–40 ns), FC/APC connectors, paddles and a 2×2 fibre beam splitter ($500).
6. Off-chip fast EO: an 810 nm LN phase modulator with RF driver ($1,400).
7. Phase-shifter DACs: 2× TI DAC81416, 32 channels at 16 bits ($700).
8. Detectors: 4 Si-SPADs, 62 % QE, <60 ps jitter, <200 cps dark count; no cryostat ($7,400).
9. FPGA plus TDC: Kintex-7 / Zynq with a carry-chain TDC below 80 ps, running the PRAMATRA FSM and `.qpue` playback ($1,100).

- Phase-1A total is $19,350; the 2-photon demonstrator keeps a $650 margin.
- Phase-1B adds $95k, bringing the total to $114,350:
  - a mode-locked 80 MHz, ~150 fs pump with SHG, giving purity >95 %
  - a 2nd ppKTP source and a <50 fs HOM delay stage ($3,500)
  - 12 more SPADs ($26,400)
  - pseudo-PNR splitters and TDC ($10,100)
- Fault-tolerance path, as sources describe it rather than as BOM entries:
  - 1310 nm with remote 2 K PNR-SNSPDs (wg-SNSPD 2.0 % loss), Er:TFLN TLS emitters, a 1 GHz FPGA, a 7 nm decoder ASIC, and the Palomar OCS (M/ch15:12; M/ch14)
  - a 4-phase roadmap for 2027–2030+ (M/ch14_palomar_noncryo.tex:58)
**Visuals**
- An exploded build animation in the order above, using the $ values as labels.
- A photon-path overlay: pump → ppKTP → filter → fibre → V-groove → chip macros → fibre delay → EOM → SPAD → TDC/FPGA → DAC feedback to the heaters.

## 16. Limits and open problems (blunt)
- Nothing is fabricated. All results are simulations, and the DRC deck is assumed. (M/ch15:9)
- Loss gap:
  - The best design loses 6.55 % per link photon, against a ≤1.0 % target (website audit rank 1: "6.5×").
  - Monograph targets are <2.5 % for guarded leaves and <10.4 % for FBQC, while the demonstrated end-to-end figure is 23.45 % (M/ch15:12).
  - The caller's figure of "well below 2 %" sits between these two sources. **Discrepancy:** sources say ≤1.0 % (web) or <2.5 % (monograph); quote one with its source.
- Sign errors: the audit gives the linear-optical GHZ-3 assembly as "25×" over threshold (rank 2), with 5–13 HOM merges per link. It needs m ≲ 3–6e-4 (M/ch15:8) or deterministic emitters. The caller's "8–25×" range has no source line; only 25× was found.
- The Phase-1A link loss of 65.5 % means it can only demonstrate 2 photons. Independent-source 4-photon interference needs Phase-1B. (M/ch15:12)
- Grice 75 % requires true PNR detectors; click detectors give <28 %. (audit rank 3)
- Shor:
  - The compiled demonstrators use the known answer.
  - The statistical audit is noiseless.
  - Kept fraction falls to 4.4 % at 5 % loss and to 0 at 10 %. (shor.txt)
  - Blind runs use 16–32 shots.
- Full 3D FDTD of the 8-mode shuffle, the trident taper and the GHz RF EO is still required before sign-off. (M/ch15:7)
- The Sinai QRNG needs Cu mirrors and active photodiodes, which a passive MPW does not offer. (M/ch15:9)
- GB-BCH distances are only randomized upper bounds. (M/ch15:9)
- Yield without an active timing lock is ≤0.2 %. (multichip_system_sim.txt:9-12)
- A CPU decoder falls behind; even 100× FPGA needs pipelining. (multichip_system_sim.txt:18)
- Bell tests leave the detection loophole open. (proof.txt:13)
- **CLAIM-CHECK, wording to avoid:** "fault-tolerant", "production" and "foundry-ready" ASIC, "verified closure of all five gates" (M/ch14:112), "advantage". The evidence for all of these is simulation below threshold-relevant scale.
**Visuals**
- A "gap chart": current value against target for loss, V and the merge sign error, using the numbers above and `/api/pramatra/audit` (keys: efficiency, hard_truths, loss_sweep, phys_vs_log, sign_seam).
