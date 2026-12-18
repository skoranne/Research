# Transmons and Josephson junctions

## Goal and specification

Design a fixed-frequency transmon qubit with a λ/4 coplanar-waveguide (CPW) readout resonator, and a flux-tunable
(asymmetric SQUID) variant of it. Everything is done on the [Transmons & JJ](#/sqc) page. The page solves the
circuit Hamiltonian exactly in the charge basis and checks it against the Mathieu solution. It gets the pad
capacitance from a 3D electrostatic finite-element run (AWS Palace), not from a formula.

| target | value |
|---|---|
| qubit frequency f01 | ≈ 5 GHz |
| anharmonicity α/2π | −200 … −300 MHz |
| EJ/EC | ≈ 50 (transmon regime) |
| charge dispersion of f01 | < 10 kHz peak to peak in ng |
| readout resonator | λ/4 CPW, ≈ 7 GHz, on high-resistivity Si |
| coupling g/2π | 60 MHz |
| junction | Al/AlOx/Al, Jc = 0.2 µA/µm² (20 A/cm²) |
| tunable variant | asymmetric SQUID, d = 0.2, f_max = 5.5 GHz |

All frequencies are given as f = E/h in GHz.

## Physics and approximations

- **Junction.** The critical current comes from the Ambegaokar–Baratoff relation Ic·Rn = (πΔ/2e)·tanh(Δ/2kT). The
  gap is the BCS weak-coupling value Δ0 = 1.764 kTc, with Tc = 1.2 K for Al. Δ(T) uses the interpolation
  Δ0·tanh(1.74√(Tc/T − 1)). From Ic: EJ = ħIc/2e (1 nA ↔ 0.4966835 GHz) and LJ = ħ/(2e Ic). The junction area is
  Ic/Jc. The junction capacitance CJ uses an *assumed* 50 fF/µm², a typical value for AlOx; it is not a measured
  number. A SQUID gives EJ(Φ) = EJΣ·√(cos²(πΦ/Φ0) + d² sin²(πΦ/Φ0)) with asymmetry d = (EJ2 − EJ1)/EJΣ.
- **Transmon Hamiltonian.** H = 4EC(n̂ − ng)² − EJ cos φ̂ with EC = e²/2CΣ, solved as a tridiagonal matrix in the
  charge basis |n⟩, n = −N…N. Three independent checks:
  - The exact Mathieu characteristic values: E_m = EC·a_ν(−EJ/2EC), with ν = −2ng (Koch et al. 2007, eq. 2.3).
    The studio evaluates a_ν with its own continued fraction, and the tests compare against scipy at 1e-9.
  - A fourth-order finite-difference solver on a phase grid, with the offset charge as a twisted boundary
    condition, and Richardson extrapolation over M = 128 and 256.
  - The Koch asymptotics: f01 ≈ √(8EJEC) − EC, α ≈ −EC, and the charge dispersion
    ε_m ≈ (−1)^m EC·2^{4m+5}/m!·√(2/π)·(EJ/2EC)^{m/2+3/4}·e^{−√(8EJ/EC)}.
- **Readout.** The CPW is treated by conformal mapping (Simons 2001): zero-thickness metal, infinitely wide grounds,
  and optionally a finite substrate. Near f0 the λ/4 resonator is the parallel LC Cr = C′ℓ/2, Lr = 8L′ℓ/π². The
  zero-point voltage at the open end is V⁰rms = √(ħωr/2Cr), and the coupling is g = 2βeV⁰rms⟨0|n|1⟩/h with
  β = Cg/CΣ. The dispersive shift χ = χ01 − χ12/2 is Koch eq. 3.8; the page also diagonalises the multilevel
  Jaynes–Cummings model exactly (6 transmon levels × 7 photons, RWA). Purcell T1 = (Δ/g)²/κ (single mode, no
  filter), with κ = 2|χ| by default, which gives the best measurement SNR.
- **Pads.** The double-pad (floating) transmon is described by the 3×3 Maxwell capacitance matrix of pad 1, pad 2
  and the readout coupler. CΣ = CJ + C12 + CaCb/(Ca + Cb) with the coupler AC-grounded, and β comes from a solve
  with both pads floating. The page has a quick coplanar-strip estimate (it ignores the ground pocket and is ~30 %
  high here). The real numbers come from the **sqc_palace** job: a Palace *Electrostatic* run on a gmsh mesh with
  zero-thickness PEC sheets.
- **Two qubits and gates.** Direct capacitive coupling J = (Cc/2√(C1C2))·√(f1f2); a resonator bus gives
  J = (g1g2/2)(1/Δ1 + 1/Δ2). Static ZZ = 2J²(α1 + α2)/((Δ + α1)(Δ − α2)), checked against exact diagonalisation
  of two coupled Duffing oscillators. Gate times: CZ 1/(2√2 J) via |11⟩↔|02⟩, iSWAP 1/(4J), and CR 1/(4Ω_ZX) with
  Ω_ZX = (JΩ/Δ)·α/(α + Δ). Gate error is coherence-limited only: 1 − F = d/(d+1)·Σ_q (t/2)(1/T1 + 1/Tφ)
  (Abad et al. 2022).
- **Not modelled.** TLS and dielectric loss, quasiparticles, kinetic inductance, radiation and package modes, flux
  noise beyond 1/f amplitude scaling, leakage and control errors in gates, and crosstalk. Coherence times (T1, T2)
  are *inputs* taken from the literature (see the design table), not results.

## Step by step in the studio

1. **Open [Transmons & JJ](#/sqc).** The left panel holds the spec: f01 5 GHz, EJ/EC 52, Jc 0.2 µA/µm², Al Tc
   1.2 K, CJ/area 50 fF/µm²; readout f_r 7 GHz, g 60 MHz, CPW w = 10 µm, s = 6 µm on Si (ε = 11.45, infinite
   substrate); T1 = T2 = 100 µs; SQUID d = 0.2 and f_max = 5.5 GHz. Press **Design**. EJ/EC = 52 rather than 50,
   because at 50 the f01 dispersion is 10.46 kHz, just above the 10 kHz spec. The stat cards show
   f01 = 5 GHz, α/2π = −296.07 MHz, f01 charge dispersion 7.268 kHz, CΣ = 74.921 fF, junction 0.1353 µm²,
   χ/2π = −0.32629 MHz, Purcell T1 = 270.99 µs and a λ/4 length of 4.2913 mm. The design table below them lists
   the whole chain. Press **Send design to the tabs** to load these values into every tab.

   ![Design tab: the full chain from the spec](img/06_sqc_design.png)

2. **Junction tab** ([open](#/sqc?tab=junction)). With EJ = 13.444 GHz at 20 mK: Δ0 = 182.41 µeV,
   Ic·Rn = 286.53 µV, Ic = 27.068 nA, Rn = 10.586 kΩ, LJ = 12.159 nH, and area 0.13534 µm² (a 368 nm square) at
   Jc = 0.2 µA/µm². With the assumed 50 fF/µm², CJ = 6.77 fF. The plot shows Ic·Rn(T), which is flat below
   ~0.3 Tc; the SQUID panel shows EJ(Φ) for d = 0.2.

   ![Junction tab](img/06_sqc_junction.png)

3. **Transmon tab** ([open](#/sqc?tab=transmon)). EJ = 13.444 GHz, EC = 0.25854 GHz, ng = 0. The exact spectrum
   gives f01 = 5 GHz, f12 = 4.7039 GHz and α = −296.07 MHz. The Koch asymptotics give 5.0147 GHz and −258.54 MHz:
   α ≈ −EC is 13 % too small at EJ/EC = 52, which is why the page sizes EJ by the exact solve. ⟨0|n|1⟩ = 1.0992,
   against the asymptotic (EJ/8EC)^{1/4}/√2 = 1.1291. Charge dispersion: ε0 = 0.1008 kHz and ε1 = −7.168 kHz
   (Koch: 0.1054 and −8.601 kHz), so the f01 dispersion is 7.268 kHz. Agreement with the other solvers: Mathieu
   1.1e-14 GHz, phase grid 1.4e-8 GHz (fourth order, M = 128, 256 + Richardson). ⟨cos φ⟩0 = 0.90187 matches
   Hellmann–Feynman. In the truncation study the error is 4.7e-10 GHz at N = 9 and 1.7e-12 GHz at N = 10; the page
   uses N = 23. The plots show the bands E_m(ng), the dispersion vs EJ/EC against Koch, the wavefunctions in the
   cos φ well and α/EC vs EJ/EC. The exact dispersion is plotted only up to EJ/EC ≈ 120, where it falls below
   double-precision resolution.

   ![Transmon tab](img/06_sqc_transmon.png)

4. **SQUID tuning** ([open](#/sqc?tab=tunable)). EJΣ = 16.106 GHz gives f_max = 5.5 GHz and
   f_min = 2.301 GHz (d = 0.2). The two junctions are EJ1/EJ2 = 6.443/9.664 GHz, i.e. 0.0649 and 0.0973 µm² at the
   same Jc. At a Φ0/4 bias, f01 = 4.627 GHz and the slope is 7.13 GHz/Φ0. With 1/f flux noise of A_Φ = 2 µΦ0 this
   gives a flux-noise Tφ of only 2.54 µs, so the tunable qubit should be parked at a sweet spot (Φ = 0 or Φ0/2) and
   moved only for gates.

   ![SQUID tuning](img/06_sqc_tunable.png)

5. **Readout** ([open](#/sqc?tab=readout)). CPW 10/6 µm on Si: εeff = 6.225 and Z0 = 50.902 Ω. The λ/4 length is
   4.2913 mm (meandered in practice), Cr = 350.81 fF and V⁰rms = 2.5711 µV. g/2π = 60 MHz needs β = 0.043902,
   i.e. Cg = 3.2892 fF. Δ/2π = −2 GHz gives χ/2π = −0.32629 MHz (Koch 3.8), against −0.32529 MHz from the exact
   multilevel JC model. The two-level g²/Δ = −1.8 MHz is far off, because the transmon's χ12 nearly cancels χ01.
   κ/2π = 2|χ| = 0.65258 MHz (Q_ext = 10727) gives Purcell T1 = 270.99 µs and n_crit = 277.78. The page warns that
   Purcell T1 < 1 ms: a Purcell filter is needed for a T1-limited qubit.

   ![Readout](img/06_sqc_readout.png)

6. **Pads & Palace** ([open](#/sqc?tab=pads)). The geometry is two 100 × 456 µm pads 30 µm apart in a ground
   pocket with a 30 µm gap, and a 30 × 87 µm readout coupler 30 µm from pad 2. The coplanar estimate
   (**Analytic estimate**) gives CΣ = 98.525 fF. Press **Run Palace (job)** (solver sqc_palace on node spark). The
   job meshes the layout with gmsh, runs the Palace electrostatic solve and returns the 3×3 Maxwell matrix. The
   run in the screenshot (job 20261218-000151-a145ff, h_min 2 µm, order 3, 199 s) gives CΣ = 75.189 fF and
   β = 0.04399. The analytic/Palace ratio of 1.3104 shows that the coplanar estimate is only good for a first
   guess. Wp = 456 µm was found by scanning Wp with Palace until CΣ hit the design value. **Load Palace result**
   reads a finished job's matrix back into the page.

   ![Pads & Palace with the Palace job loaded](img/06_sqc_pads.png)

7. **Two qubits** ([open](#/sqc?tab=coupling)). Two copies at 5.0 and 5.2 GHz (α = −296 MHz, CΣ = 74.9 fF) with
   a direct Cc = 0.3 fF give J/2π = 10.209 MHz. Gate times: t_CZ = 34.63 ns and t_iSWAP = 24.49 ns. The static ZZ
   is 2.59 MHz perturbatively and 2.532 MHz exactly. That is far too large for idling, so a fixed direct coupling
   needs a tunable coupler (Yan et al. 2018). Through the readout-bus resonator (g = 60 MHz, 7 GHz) instead,
   J/2π = −1.9 MHz and ZZ = 89.6 kHz (exact 89.63 kHz).

   ![Two qubits](img/06_sqc_coupling.png)

8. **QASM → transmon** ([open](#/sqc?tab=qasm)). The tab parses an OpenQASM 2.0 circuit with the Quantum computer
   page's parser and lowers it to transmon natives: virtual Z, π/π/2 pulses and a native two-qubit gate. It then
   schedules the circuit ASAP and multiplies the coherence-limited gate and idle fidelities and the readout
   fidelity. For the 3-qubit GHZ example with J = 10 MHz, T1 = T2 = 100 µs (Tφ = 200 µs), 25 ns single-qubit pulses
   and 1 % readout error per qubit:

   | native | 2q gate | duration | fidelity | gates only |
   |---|---|---|---|---|
   | CZ | 35.355 ns | 195.71 ns | 0.9671 | 0.99783 |
   | iSWAP | 25 ns (4 needed) | 375 ns | 0.9642 | 0.99568 |
   | CR (Ω = 50 MHz, Δ = 200 MHz) | 32.432 ns | 239.86 ns | 0.9664 | 0.9973 |

   Readout (0.9703) dominates. Among the gates, CZ wins because each CNOT costs one native CZ plus two Hadamards,
   while iSWAP needs two native gates per CNOT.

   ![QASM → transmon](img/06_sqc_qasm.png)

## Design table

| quantity | value | source |
|---|---|---|
| f01 / f12 | 5 GHz / 4.7039 GHz | exact charge basis |
| α/2π | −296.07 MHz | exact |
| EJ, EC, EJ/EC | 13.444 GHz, 0.25854 GHz, 52 | |
| f01 charge dispersion | 7.268 kHz | exact (spec < 10 kHz) |
| CΣ (target) / pads | 74.921 fF / 68.154 fF + CJ | e²/2EC |
| CΣ Palace (extrapolated) | 74.94 fF → EC 0.25848 GHz, f01 4.9995 GHz | 4 Palace runs, see Verification |
| Ic, Rn, LJ | 27.068 nA, 10.586 kΩ, 12.159 nH | AB, Tc = 1.2 K |
| junction area | 0.13534 µm² (368 nm square) | Jc = 0.2 µA/µm² |
| pads | 2 × 100 × 456 µm, gap 30 µm, pocket gap 30 µm | Palace-sized |
| readout coupler | 30 × 87 µm, 30 µm from pad 2 | β (Palace) = 0.04374 |
| resonator | λ/4, 7 GHz, 4.2913 mm, Z0 50.902 Ω | conformal mapping |
| g/2π | 60 MHz (59.78 MHz with the Palace β) | |
| χ/2π | −0.32629 MHz (exact −0.32529) | Koch 3.8 |
| κ/2π, Purcell T1 | 0.65258 MHz, 270.99 µs | no filter |
| T1 (intrinsic, assumed) / with Purcell | 100 µs / 73.04 µs | literature range |
| tunable variant | EJΣ 16.106 GHz, d 0.2, 5.5 → 2.301 GHz | areas 0.0649 / 0.0973 µm² |

**Coherence numbers used.** T1 = T2 = 100 µs is a mid-range value for current Al-on-Si transmons; reviews quote
50–100 µs (Krantz et al. 2019; Kjaergaard et al. 2020). The best tantalum-based devices reach T1 of 0.3–0.5 ms
(Place et al. 2021; Wang et al. 2022). The 1/f flux-noise amplitude of a few µΦ0 is from Yoshihara et al. (2006)
and Bylander et al. (2011). The unfiltered Purcell limit of 271 µs makes the total T1 73.04 µs. With a bandpass
Purcell filter (Reed et al. 2010; Sete et al. 2015) this limit moves beyond 1 ms.

## Verification

- **Mathieu.** In the test suite, the charge-basis levels agree with scipy's Mathieu characteristic values for
  q = 0.5 … 50 to 1e-9 GHz (EC = 1 GHz). At arbitrary ng they also agree with the studio's own continued fraction
  to 1e-9. The design point agrees with Mathieu to 1.1e-14 GHz.
- **Phase grid.** The fourth-order phase-grid solver has an error ratio of 15.96 under halving of h (theory 16).
  After Richardson extrapolation it agrees with the charge basis to 1.4e-8 GHz at the design point. ⟨cos φ⟩
  from the grid equals −∂E0/∂EJ; this is the check that would catch a sin φ potential, which leaves the spectrum
  unchanged.
- **Koch asymptotics.** f01 → √(8EJEC) − EC and α → −EC as EJ/EC grows. The exact/Koch dispersion ratio tends to 1
  (tested at EJ/EC = 12.5, 25, 50, 100).
- **Readout.** χ (Koch 3.8) agrees with the exact multilevel JC result to 0.31 % at the design point. CPW: K(k) by
  the arithmetic–geometric mean agrees with Hilberg's closed form; Z0 = η0/4 at k = 1/√2 for ε = 1; the 10/6 µm
  line on Si has Z0 = 50.902 Ω, close to the 50 Ω this w/s ratio is normally chosen for.
- **Palace CPW.** C′ of the 10/6 µm line on 500 µm Si (h_min 1.5 µm, order 3): 165.68 pF/m, against
  163.49 pF/m from conformal mapping. Refining the mesh gives 168.04 (h 1.5, p2), 165.95 (h 0.75, p2), 165.68
  (h 1.5, p3) and 164.69 pF/m (h 0.75, p3). The FEM capacitance converges from above, as it should for an energy
  bound.
- **Palace transmon.** Convergence of the final geometry:

  | h_min | order | tetrahedra | CΣ (fF) | β | time |
  |---|---|---|---|---|---|
  | 4 µm | 2 | 198382 | 75.976 | 0.04472 | 53 s |
  | 4 µm | 3 | 198382 | 75.439 | 0.04423 | 82 s |
  | 2 µm | 2 | 456420 | 75.453 | 0.04422 | 104 s |
  | 2 µm | 3 | 456420 | 75.189 | 0.04399 | 201 s |
  | extrapolated (order 3) | | | 74.94 | 0.04374 | |

  The extrapolation is linear in h_min, as expected for the edge singularity of zero-thickness metal. The
  extrapolated CΣ is 0.02 % above the 74.921 fF target. The studio job of step 6 reproduces the dev run to all
  digits. The coplanar analytic estimate is 31 % high, because it ignores the ground pocket's screening; it is
  used only as a starting guess.

## Limitations and next steps

- **Losses are inputs, not outputs.** TLS in the substrate and interfaces (Müller et al. 2019), non-equilibrium
  quasiparticles (Serniak et al. 2018), radiation and package modes all set T1 and T2 in real devices. None of them
  is computed here. A participation-ratio analysis with Palace eigenmode runs would be the next step.
- **Kinetic inductance** of thin Al shifts the resonator down by a few per cent, and it is not included. Expect to
  trim the resonator length.
- **The junction capacitance per area (50 fF/µm²) and Jc** are assumptions. The aging and spread of Jc (several per
  cent) typically move f01 by 100–200 MHz, which is why the tunable variant exists.
- **Purcell.** 271 µs without a filter. Either add a Purcell filter or increase |Δ|/g.
- **Gates** are coherence-limited estimates only: no leakage, control error, ZZ during gates, crosstalk or
  routing. CR uses the perturbative Ω_ZX, which is only qualitative at Ω/Δ = 0.25 near the straddling regime.
  Direct fixed coupling has a 2.5 MHz static ZZ and needs a tunable coupler.
- **Charge dispersion** at EJ/EC ≳ 120 is below double precision and is not plotted.

## References

- J. Koch et al., "Charge-insensitive qubit design derived from the Cooper pair box", Phys. Rev. A 76, 042319 (2007).
- V. Ambegaokar and A. Baratoff, Phys. Rev. Lett. 10, 486 (1963).
- M. Abramowitz and I. Stegun, Handbook of Mathematical Functions, ch. 20 (Mathieu functions), NBS 1964.
- R. N. Simons, Coplanar Waveguide Circuits, Components, and Systems, Wiley (2001), ch. 2.
- M. Göppl et al., "Coplanar waveguide resonators for circuit QED", J. Appl. Phys. 104, 113904 (2008).
- A. A. Houck et al., "Controlling the spontaneous emission of a superconducting transmon qubit", Phys. Rev. Lett. 101, 080502 (2008).
- J. Krupka et al., "Measurements of permittivity, dielectric loss tangent, and resistivity of float-zone silicon at microwave frequencies", IEEE Trans. Microw. Theory Tech. 54, 3995 (2006) (Si, ε ≈ 11.45 at cryogenic temperature).
- P. Krantz et al., "A quantum engineer's guide to superconducting qubits", Appl. Phys. Rev. 6, 021318 (2019).
- M. Kjaergaard et al., "Superconducting qubits: current state of play", Annu. Rev. Condens. Matter Phys. 11, 369 (2020).
- A. P. M. Place et al., Nat. Commun. 12, 1779 (2021); C. Wang et al., npj Quantum Inf. 8, 3 (2022).
- F. Yoshihara et al., Phys. Rev. Lett. 97, 167001 (2006); J. Bylander et al., Nat. Phys. 7, 565 (2011).
- M. D. Reed et al., Appl. Phys. Lett. 96, 203110 (2010); E. A. Sete et al., Phys. Rev. A 92, 012325 (2015).
- F. Yan et al., "Tunable coupling scheme for implementing high-fidelity two-qubit gates", Phys. Rev. Applied 10, 054062 (2018).
- C. Rigetti and M. Devoret, Phys. Rev. B 81, 134507 (2010) (cross-resonance).
- T. Abad et al., "Universal fidelity reduction of quantum operations from weak dissipation", Phys. Rev. Lett. 129, 150504 (2022).
- C. Müller, J. H. Cole and J. Lisenfeld, Rep. Prog. Phys. 82, 124501 (2019) (TLS); K. Serniak et al., Phys. Rev. Lett. 121, 157701 (2018) (quasiparticles).
- AWS Palace, https://awslabs.github.io/palace/ (electrostatic capacitance matrix).
