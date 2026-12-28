# PRAMATRA QPU — Reprogrammable PIC ASIC Architecture, Quantum FlowAlgebra (APL), & Galois-Field Scale-Out Book Specification

This engineering design guide documents the end-to-end architecture connecting **JuliaXLS Quantum FlowAlgebra (APL notation)**, **error-aware higher-dimensional Galois-field `PG(n, q)` / `PG(2, q₁) × PG(2, q₂)` scale-out**, **Project JSON (`pramatra-project/1`)**, **backend foundry-layered binary GDSII v6.0 PIC ASIC synthesis**, and the **7-stage host-loadable QPU Bitstream (`pramatra-bitstream/1`)**. It mirrors Chapter 16 of the PRAMATRA LaTeX Monograph (`LaTeX/monograph/ch16_flow_gfnq_reprog_asic.tex`) and serves as the blueprint for the companion book *How to Design a Quantum Processing Unit Using Photonic Integrated Circuit ASICs*.

---

## 1. Architectural Separation: Fixed Silicon Mask vs. Reprogrammable Host Bitstream

Tape-out of a 300 mm foundry PIC ASIC (GlobalFoundries Fotonix 45SPCLO + 3D-bonded FDX Fusion 7 nm FD-SOI) is a fixed capital investment. PRAMATRA enforces a strict hardware/software boundary:

- **Fixed Physical GDSII Mask (0 QRNG, fabricated once):**
  - **Zone A:** Modular `4×4` photonic QPU chiplet tiles (bilayer `SiN1/SiN2` overpass crossings, Grice 75% boosted fusion cores, fast TFLN electro-optic read phase shifters).
  - **Zone B:** Reprogrammable Tori / `PG(n, q)` strict-sense non-blocking WINC-MZI OCS switch hubs with deep oxide air-isolation trenches (`-69.1 dB` lateral thermal crosstalk).
  - **Zone C:** Reprogrammable photonic register & co-wound dual-rail `Si₃N₄` spiral delay bank + async fiber-buffered Bell-reservoir I/O ports.
  - **Zone D:** West/East 3-prong trident V-groove edge coupler arrays (`0.254 dB/facet` at 1310 nm).
  - **Zone E:** Integrated BIST optical loopback racetrack & closed-loop MZI tap calibration monitor.
- **Reprogrammable Host-Loaded Planes (0 Mask Changes When Switching Algorithms):**
  1. **Tori / `PG(n, q)` OCS MZI Phase LUTs** (`16-bit` DAC phase words + closed-loop static LER trim offsets).
  2. **Photonic Register & Pod Allocation Map** (binding logical counting, work, Fourier, and T-factory registers onto Pods/Chiplets).
  3. **PRAMATRA Control Sequence (`pramatra-bitstream/1`)** — 7-stage host-loaded bitstream executed by the 1 GHz FPGA sequencer and GF 7 nm FD-SOI 2-tier real-time QEC decoder.

Verified by `julia/MetaFD/scripts/127_shor_pg_flow_asic.jl`: fabricating `pramatra_reprog_pg2_q4_x_pg2_q4.gds` (`53,928` bytes, `832` polygons, `DRC = 0`, `LVS = 0`, `QRNG = false`) for `SHOR-15` and reprogramming it to `AQFT-8`, `QFT-8`, and `GROVER-4` preserves the exact binary GDSII SHA-256 (`0` mask layers changed).

---

## 2. Quantum FlowAlgebra (Borrowed from `JuliaXLS.FlowAlgebra`)

Implemented in `julia/MetaFD/src/qpu_flow_algebra.jl`, Quantum FlowAlgebra adopts Iverson's APL orthogonality and JuliaXLS's stream-combinator algebra:

| Operator | APL Symbol | Quantum Photonic Meaning on PRAMATRA |
|---|---|---|
| Compose | `\|>` | Sequential stage pipeline lowering to MBQC `J(α)` + heralded `CZ` links |
| Tensor | `⊗` | Parallel registers isolated onto disjoint `PG(2, q₁)` Pods |
| Lane Lift | `lanes(U, n)` | Broadcast 1q gate across `n` lanes in 1 parallel photonic clock tick |
| Reduce / Scan | `⌿(op)` / `⍀(op)` | Cluster chain reduction or Sklansky/tree prefix entangling network |
| Power | `⍣(f, k; arch=:folded)` | Time-folded reuse of ONE modular-adder or Grover Pod `k` times |
| Take Truncation | `↑(k)` | **AQFT phase-stencil pruning** — cuts up to `99.3%` of CPhase rotations at RSA-2048 |
| Transpose | `⍉()` | **Zero-gate bit-reversal** absorbed into classical readout/OCS port indexing |
| Outer Product | `∘ₒ(CPhase)` | Full $O(n^2)$ Fourier interaction matrix routed in 1 optical hop via `PG(n, q)` |
| Base Decode | `⊥(continued_frac)` | Classical continued-fraction period recovery + `gcd` prime factor extraction |

---

## 3. FDTD Accuracy, `PG(n, q)` Optical Radix Wall, & Shor `PG(2, q₁) × PG(2, q₂)` Feasibility

- **4th-Order Compact FDTD Stress Test (`scripts/126_fdtd_pessimistic_gfnq_review.jl`):**
  - Bare 50:50 directional coupler stays at `κ = 0.4955` (`Grice PTM p_err = 1.484 × 10⁻⁴`) even at stacked pessimistic corners (`-20 nm` over-etch, `4 nm RMS` LER, `+55 °C`).
  - Random sidewall LER creates `~0.184 rad` differential MZI arm phase (`XT = -20.7 dB`), proving closed-loop optical-tap nulling (Stage `02_CALIBRATION`) is mandatory.
- **Higher-Dimensional `PG(n, q)` Rules:**
  - `PG(3, q)` Hyperplane hubs (`q = 2..5`, `15..156` chiplets) add $\Lambda = q+1$ (`3..6`) parallel redundant hubs per pair and always fold onto a CRT multi-dimensional torus.
  - Monolithic hyperplane hubs hit an optical radix wall ($K \sim N^{(n-1)/n}$) for $q \ge 8$ or $n \ge 4$ (`PG(3, 16)`: `K = 273`, `8.87 dB`).
  - Scale-out beyond `~200` chiplets uses **1-Flat Line-Hub `PG(3, q)`** or **2-Tier Hierarchical `PG(2, q₁) × PG(2, q₂)`** with heralded Bell repeaters between Pod and Spine (`0.92–1.76 dB/tier` flat loss).
- **Shor's Algorithm Feasibility (`scripts/127_shor_pg_flow_asic.jl`, Bicycle QLDPC $p_{\text{th}} = 0.62\,\%$):**
  - **Exact AQFT Cyclotomic Dictionary (`koranne2026aqft`, Lean 4 verified in `minspm_qae/docs/aqft_paper_v5_source`):**
    - Prop. 4: $\mathrm{AQFT}_{n,b}$ has **exactly $2^b$ distinct entries** in $\mathcal{G}_b = \{2\pi k / 2^b\}$ (`dict256` exact codebook for $b \le 8$; ancilla-free exact Clifford+$T$ at $b = 2$; Clifford-cyclotomic over $\mathbb{Z}[\frac{1}{2}, \zeta_{2^b}]$ for $b \ge 4$).
    - Prop. 5: Quantizing $\mathrm{QFT}_n$ to PRAMATRA's **16-bit DAC phase grid ($M = 2^{16}$)** equals $\mathrm{AQFT}_{n,16}$ **identically with zero extra rounding error** for every $b \le 16$!
    - Certified TVD rule: $b^*(n, \varepsilon) = \min(n, \lceil\log_2(2\pi n/\varepsilon)\rceil)$ gives **`b* = 19` ($\mathcal{G}_{19}$)** for RSA-2048 (`99.12%` CPhase pruned, certified `TVD <= 0.0489`).
  - **Shor-15 / Shor-21 (Realistic `3σ`, `p = 0.0025`):** `d* = 15`, `476 / 438` physical qubits (`PG(2,2) × PG(2,2)`, `0.78 dB/tier`, `5–7 ms`) — **FEASIBLE**.
  - **RSA-128 (Realistic `3σ`):** `389` logical qubits → `d* = 35`, `274,951` physical qubits (`17,185` chiplets, `PG(2,7) × PG(2,17)`, `1.00/1.45 dB`, `3.3 s`) — **FEASIBLE**.
  - **RSA-2048 (Target FT `0.0010` / Realistic `3σ` `0.0025`):** `6,192` logical qubits, `2.62 × 10⁹` Toffolis, AQFT `↑(15)` saves `99.3%` CPhase gates → **`d* = 29` (`1.30M` phys Q, `PG(2,16)×PG(2,17)`, `44 min`)** / **`d* = 59` (`3.55M` phys Q, `PG(2,17)×PG(2,27)`, `1.56 hr`)** — **FEASIBLE** (`12.4×` denser than Surface Code's `44.1M`).
  - **Pessimistic (`p = 0.0055` / `0.0110`):** Near-threshold blow-up (`d* > 400`) or strictly above threshold — **INFEASIBLE** without closed-loop trim + `V ≥ 0.995` + `PNR ≤ 1%`.

---

## 4. The 7-Stage Industrial Host-Loadable QPU Bitstream (`pramatra-bitstream/1`)

1. **`01_SELF_TEST`** — Zone-E PCM loopback optical loss & reflection check, MZI continuity sweep, SNSPD QE/dark-count baseline, dead-hub masking into $\Lambda$-redundancy sparing.
2. **`02_CALIBRATION`** — Closed-loop per-MZI optical-tap LER phase nulling (`-20.7 dB → ≤ -45 dB`), 100 Hz thermal-mass spiral PI lock (`3.1 mrad RMS`), `< 0.4 ps` inter-chiplet HOM timing alignment.
3. **`03_ERROR_CONTROL_MITIGATION`** — Dynamical Pauli-frame phase-twirling schedule (`> 30×` coherent-drift suppression), PNR pulse-height threshold calibration, guarded-leaf erasure & ZNE tagging.
4. **`04_CHECKPOINT`** — CRC-32 snapshot of stabilizer syndromes, Pauli-frame vectors `(x_q, φ_q)`, OCS phase LUT checksum, and async Bell-reservoir watermarks for fault rollback.
5. **`05_REUSABLE_COMPONENT_SPLICING`** — Loads pre-verified FlowAlgebra macros (`AQFT_TRUNC`, `MOD_MUL_GIDNEY`, `TFACT_15_1`, `GROVER_ORACLE`) and splices them across heralded Pod/Spine OCS seams with zero re-synthesis.
6. **`06_EXECUTION`** — Streams compiled 40-byte `.qpue` control microcode + continuous 100 ns QEC rounds decoded in real time by the GF 7 nm FD-SOI 2-tier BP+OSD-2 ASIC (`ρ_ASIC < 0.15`).
7. **`07_READOUT_ERROR_CORRECTION`** — Applies PNR confusion-matrix inversion $M_{\text{det}}^{-1}$, final boundary BP+OSD-2 decode, zero-gate `⍉()` bit-reversal, and classical post-processing (`⊥(continued_frac)`).

---

## 5. Planned Companion Book Outline (*Designing QPUs Using PIC ASICs*)

- **Part I — Photonic Qubit Physics & Compact 4th-Order Maxwell Solvers** (Monograph Ch. 1–4)
- **Part II — Foundry PDK Sign-Off, GDSII Tape-Out, & Sub-$20k Lab Prototyping** (Monograph Ch. 5–6)
- **Part III — Compilers, Transpilers, FlowAlgebra (APL), & 1 GHz FPGA Micro-Architecture** (Monograph Ch. 7–9, 16)
- **Part IV — Verification Oracles, Shor Factoring, & Statistical Adherence** (Monograph Ch. 10–11)
- **Part V — QLDPC / Quantum BCH Codes, `PG(n, q)` Optical Fabrics, & Reprogrammable Scale-Out PIC ASICs** (Monograph Ch. 12–16)
