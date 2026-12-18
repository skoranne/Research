# Squeezed light and SPDC from a LiNbO3 quasi-BIC metasurface

## Goal and specification

Design a thin-film source of degenerate photon pairs at 1.55 µm and of quadrature-squeezed light, then find out how
far it can go as a resource for continuous-variable (CV) quantum computing. The device is the *SPDC-best* quasi-BIC
dimer metasurface of the studio's LiNbO3 design study (`results/ln_design`): a 0.3 µm X-cut LN film on SiO2, fully
etched into a dimerised grating of period Λ = 0.91246 µm, fill 0.7 and asymmetry α = 0.10. A 0.775 µm pump at normal
incidence from air (polarised along y, the c-axis) produces pairs at 1.55 µm. Both photons are collected in air.

Specification questions this chapter answers:

1. pair rate per mW of pump, and the gain over an unpatterned film of the same thickness;
2. spectral purity (Schmidt number K) of the pairs;
3. the squeezing in dB against pump intensity and detection efficiency, and the thermal and damage limits;
4. whether the emitted state is consistent with the energy conditions of QED (Hadamard state, quantum energy inequality);
5. what squeezing level the source can offer the CV/GKP route on the Quantum computer page.

## Physics and approximations

- **Pair rate by quantum–classical correspondence.** The SPDC rate into a pair of plane-wave channels equals a
  constant K times the SHG efficiency of the reverse process (reciprocity). The studio computes the SHG overlap with
  its anisotropic RCWA (`src/spdc.jl`), so the pair rate is exact for the periodic, infinitely wide structure at
  the given Fourier truncation (M = 20 here, 41 orders). Units: pairs/(s·sr·nm·mW), per signal-photon bandwidth,
  in the normal direction.
- **Squeezing.** For a single-mode degenerate parametric process the squeezing parameter is r = √(η P_pump)
  = √(η_I I_pump). Here η = P_SH/P_FF² is the SHG efficiency of the same mode pair, and η_I = η A is its
  plane-wave form in cm²/W. The ideal squeezing is 20 r / ln 10 dB. With detection efficiency η_det the measured
  variance is V∓ = η_det e^{∓2r} + 1 − η_det, which caps the observed squeezing at −10 log10(1 − η_det).
- **Not modelled.** Finite beam and array size (the waist is only used to turn power into intensity), pump
  depletion, pump-induced heating except through the thermal table (`results/ln_phonon`), photorefraction, and the
  loss of the resonance to fabrication disorder. The design study is **lossless**: with a realistic material-loss
  cap Q_m = 2000 the useful η_I drops 128-fold (see step 6).

## Step by step in the studio

1. **Load the design.** Press *Load and open SPDC & squeezing* on the card. It is the Structure page's preset
   *SPDC-best dimer* with the exact period of the design study (0.9124561 µm; the preset's rounded 0.91246 µm moves
   the line by a fraction of its width and the page's reference check then reads 0.997) and with the loss cap
   removed (`loss_Q: null`), as in the design study.

   ```studio-structure spdc
   {"schema": "metafd-structure/1", "name": "LN dimer α=0.10 (SPDC best, guide)",
    "source": {"lambda_um": 1.55, "pol": "y", "theta_deg": 0, "phi_deg": 0, "side": "top", "intensity_W_cm2": 1e6, "kind": "cw"},
    "superstrate": "air", "substrate": "SiO2",
    "layers": [{"name": "LN film", "material": "LiNbO3", "thickness_um": 0.3, "patterned": true, "nonlinear": true}],
    "pattern": {"type": "dimer_grating", "period_um": [0.9124561076800916, 0.9124561076800916], "etch_um": 0.3, "fill": 0.7, "alpha": 0.10,
                "shape": "circle", "w_um": 0.4, "d_um": 0.4, "rot_deg": 0},
    "sheets": [], "crystal": {"c_axis": "y", "d33_pm_V": 25.2, "d31_pm_V": 4.4, "d22_pm_V": 2.1}, "loss_Q": null}
   ```

2. **Pair-rate spectrum.** On the [SPDC & squeezing](#/spdc) page set *Fourier orders M* = 20, keep λs from 1.5 to
   1.6 µm and 41 points, and press **Spectrum (normal)**. The page zooms on the line by itself. You should see:

   | card | value |
   |---|---|
   | degenerate rate (peak density) | **1.86 × 10⁷** pairs/s/sr/nm/mW at 1.55 µm |
   | ratio to reference | **1.0000** (green badge: equals `results/ln_design/spdc_map.txt`) |
   | η_SHG,0 / I | 3.59 × 10⁻⁹ cm²/W (y-pol, normal, by reciprocity) |
   | ∫ dλ (normal) | 3.86 × 10⁶ pairs/s/sr/mW |
   | vs unpatterned film | **2.27 × 10⁸ ×** (film: 0.0822 pairs/s/sr/nm/mW) |
   | mode Q | **5610** (line Q 8720) |

   The pair-rate line is narrower than the resonance. At a fixed pump both signal and idler sit on the same
   Lorentzian resonance, so the line is a Lorentzian squared and its FWHM is √(√2 − 1) = 0.64 times the mode FWHM. The
   page therefore shows the mode Q (5610, within 0.7 % of the design study's 5650) next to the narrower line's
   λ/FWHM (8720).

   ![SPDC & squeezing page: pair-rate spectrum of the SPDC-best dimer](img/04_spdc_rate.png)

3. **Collected pairs.** The rate density above is per steradian. The design study's full (λ, kx, ky)
   integration (`results/ln_design/spdc_map.txt`, quoted in the note at the top of the *Pair rate* tab) gives
   **3.6 × 10³ pairs/s per mW** of pump collected into NA 0.3. Half of that is already inside NA 0.025 and 90 % inside NA 0.081
   (same file), because the quasi-BIC emits in a narrow cone.
4. **Spectral purity.** Set *JSA span* = 2 nm, *grid n* = 25, *pump FWHM* = 0.1 nm, and press **JSA + Schmidt K**.
   The result is K = **1.17** (heralded purity 1/K = **0.855**; the largest Schmidt weight is 0.923). The resonance
   (about 0.27 nm wide) sets the JSA width, so a pump narrower than the resonance gives nearly separable pairs. With
   *pump FWHM* = 0 (CW) K is limited only by the grid and is not meaningful.
5. **Squeezing budget.** Under *Squeezing* keep the preset *α=0.10 dimer, lossless* (η_I = 3.58983 × 10⁻⁹ cm²/W,
   Q = 5650), beam waist 30 µm, pump 1 W, detection η = 0.9, damage 1 GW/cm², pulse 0, and press
   **Squeezing budget**.

   ![Squeezing tab: budget, pump needed for 1/3/10 dB, and squeezing against pump intensity](img/04_spdc_squeeze.png)

   | quantity | value |
   |---|---|
   | pump intensity at 1 W, w = 30 µm | 3.54 × 10⁴ W/cm² |
   | r | 0.0113 |
   | ideal / observed squeezing | 0.098 dB / 0.088 dB |
   | photon lifetime Q/ω, bandwidth | 4.65 ps, 0.274 nm (minimum useful pulse ≈ 3τ = 13.9 ps) |
   | 1 dB (ideal) | 3.69 × 10⁶ W/cm² = 104 W CW in the 30 µm waist (133 W with η_det = 0.9) |
   | 3 dB (ideal) | 3.32 × 10⁷ W/cm² = 940 W (1285 W with η_det = 0.9) |
   | 10 dB | 3.69 × 10⁸ W/cm² ideal; **not reachable** observed with η_det = 0.9 (ceiling 10.0 dB) and above damage |

6. **Thermal and damage limits** (tables on the same tab, from `results/ln_phonon`; SPDC design, w = 30 µm):

   | case | limit | squeezing at the limit (ideal) |
   |---|---|---|
   | CW, 300 K, surface/defect absorption A = 10⁻³ | P_max = 15.0 W | 0.38 dB |
   | CW, 300 K, intrinsic LN absorption only | P_max = 132 W | 1.13 dB |
   | CW, 4 K, intrinsic LN absorption only | P_max = 490 W | 2.17 dB |
   | CW, 300 K, all non-radiative loss (A = 0.5) | P_max = 30 mW | 0.017 dB |
   | pulsed 13.9 ps, damage-limited (1 GW/cm²) | E_max (thermal) = 2.51 × 10⁻⁵ J, not reached | 16.5 dB ideal, **9.2 dB observed** |

   So CW operation gives at most about 1–2 dB. Only pulsed pumping near the damage threshold reaches useful levels.
   All of this assumes the lossless η_I. Choosing the *η_I preset* *α=0.10 dimer, loss cap Qm=2000* (η_I = 2.8 × 10⁻¹¹
   cm²/W, 128 times smaller) raises the CW power for 1 dB to 1.34 × 10⁴ W. Material loss is the first thing to
   control in a real device.
7. **Hadamard state and the quantum energy inequality.** Under *QEI view* keep r = 0.5, λ = 1.55 µm, mode volume
   3.724 µm³ (= λ³), single-mode squeezed vacuum, and press **Check QEI**. The normal-ordered energy density
   ⟨:T00:⟩ goes negative at some times (pointwise minimum **−0.0109 J/m³**). This is allowed for squeezed light. The
   Gaussian-sampled average stays far inside the Fewster–Pfenning bound: the worst sampled value is **−0.0090** of
   the bound, and the badge reads *QEI holds*. In the vacuum region the Hadamard parametrix equals the Minkowski one,
   so this normal-ordered value is the renormalised one.
8. **Energy conditions of the structure itself.** Open [Invariants check](#/invariants) with the same structure. Keep
   ±2 orders and heights 0.05, 0.1, 0.2 µm, and press **Compute z scan** (about 1 min). All checks pass: tangential
   T(k,k) ≥ 0, 3ρ̄ ≥ P̄ and the QEI. The cell-averaged vacuum energy density above the metasurface is ρ̄ = 2.92 J/m³ at
   z = 50 nm and falls off with a log-log slope of −3.47 (≤ −2 required).
9. **Calibrate against an exact case.** On [Vacuum QED](#/vacuum) pick the canonical case *PEC | gap | PEC* with
   gap a = 0.1 µm and press **Compute profile**. The page reproduces Brown–Maclay exactly: ρ = −4.33 J/m³ and
   P = −13.00 Pa, with relative error below 10⁻⁹.
10. **Feed the Quantum computer page.** On [Quantum computer](#/qc) load the example *ghz3* and press **Compile**.
    The *Modalities & resources* tab has the block *CV: squeezed-light cluster + GKP*. It uses this source (η_I,
    w = 30 µm, 1 W, η_det = 0.9) and the thermal table:

    | quantity | value |
    |---|---|
    | cluster nodes / squeezed modes (time-domain 2D cluster) | 21 / 84 |
    | squeezing at the page's inputs (1 W) | 0.098 dB |
    | best CW, thermal-limited | 0.73 dB |
    | reachable (ideal, pulsed, damage-limited) | 16.5 dB |
    | observed ceiling (η_det = 0.9) | 10.0 dB |
    | GKP + CV cluster fault tolerance, 10.5 dB (Fukui et al. 2018) | reachable ideal, **not** observed |
    | CV cluster without GKP, 20.5 dB (Menicucci 2014) | not reachable |

    The 10 dB GKP thresholds are flagged *reachable* in the observed column only because the ceiling for η_det = 0.9
    is exactly 10.0 dB, which is reached only in the limit of infinite squeezing. The pulsed observed value above is
    9.2 dB. In practice the CV route needs η_det ≥ 0.95. For the discrete-variable route the same tab turns the pair
    rate (3.6 × 10³ pairs/s/mW, 10 mW per source) into one successful GHZ-3 event every 4.66 × 10⁴ s, which shows
    why multiplexing is needed.

## Design table

| parameter | value | source |
|---|---|---|
| LN film, etch, fill, α, Λ | 0.3 µm, 0.3 µm (full), 0.7, 0.10, 0.9124561 µm | `results/ln_design/shg_design.txt` |
| resonance λ, Q (lossless) | 1.550 µm, 5650 | design study; page mode Q 5610 |
| degenerate pair-rate density | 1.86 × 10⁷ pairs/s/sr/nm/mW | page, equals `spdc_map.txt` to 10⁻⁴ |
| pairs into NA 0.3 | 3.6 × 10³ pairs/s/mW | `results/ln_design/spdc_map.txt` |
| gain over the 0.3 µm film | 2.27 × 10⁸ (normal, degenerate) | page |
| Schmidt K (0.1 nm pump) | 1.17 | page (25 × 25 grid) |
| η_I (lossless / Q_m = 2000) | 3.59 × 10⁻⁹ / 2.8 × 10⁻¹¹ cm²/W | `results/ln_design/joint.txt`, page presets |
| squeezing, 1 W CW, w = 30 µm | 0.098 dB | page |
| squeezing, thermal-limited CW (300 K) | 0.38–1.13 dB | page, `results/ln_phonon` |
| squeezing, pulsed at damage | 16.5 dB ideal, 9.2 dB observed (η_det = 0.9) | page |

## Verification

- **Against the design study.** The page's degenerate rate equals `results/ln_design/spdc_map.txt` to a ratio of
  1.0000, and its η_SHG,0/I equals `joint.txt` (3.58983 × 10⁻⁹ cm²/W). The studio's test `t_spdc.jl` pins both.
- **Squeezing convention, independently.** `t_spdc.jl` integrates the coupled-mode equations with RK4 and checks that the
  maximum quadrature gain is e^r with r = √(η P), that the other quadrature is squeezed by e^{−r}, and that
  Manley–Rowe holds (a half-strength coupling, the usual factor-of-2 mistake, breaks it). This fixes the factor in
  r = √(η_I I).
- **QEI bound.** The bound −3ħ/(32π²c³τ0⁴) for a Gaussian sampling function is checked against direct quadrature
  of ∫|(√g)''|² to 10⁻⁵, and the closed form of ⟨:T00:⟩ agrees with quadrature to 2 × 10⁻¹⁴ (card *closed form vs
  quadrature*).
- **Vacuum stress.** Brown–Maclay and Boyer (PEC | PMC = −7/8) limits are reproduced to 10⁻⁶ or better.
- **Mode Q.** The page's mode Q from the pair-rate line (5610) agrees with the design study's Q = 5650 (from the
  SHG line) to 0.7 %, which checks the Lorentzian-squared conversion.

## Limitations and next steps

- **Lossless design.** The numbers assume no material or scattering loss. Q_m = 2000 cuts η_I by 128. Measure the
  loss of a fabricated sample and set *loss Q* on the Structure page before trusting a squeezing estimate.
- **Plane-wave model.** A 30 µm waist radius spans only about 66 periods across the beam. Finite-array leakage lowers Q, and the
  angular acceptance (half of the pairs within NA 0.025) must match the pump's divergence.
- **Single-mode squeezing.** r = √(η_I I) treats the resonance as one mode pumped at its centre. A pulsed pump must
  be longer than about 3 photon lifetimes (13.9 ps), and the squeezing bandwidth is the 0.27 nm resonance.
- **Detection.** With η_det = 0.9 no pump power gives more than 10 dB observed. CV fault tolerance needs better
  detectors as well as more squeezing.
- **Next steps.** Scan α and the loss Q on the [DOE & optimize](#/doe) page with the objective *pair-rate density*,
  and see [chapter 5](05_nonlinear_metasurfaces.md) for the SHG side of the same resonance.

## References

- A. Fedotova et al., "Second-harmonic generation in resonant nonlinear metasurfaces based on lithium niobate",
  *Nano Lett.* 20, 8608 (2020); T. Santiago-Cruz et al., "Photon pairs from resonant metasurfaces", *Nano Lett.* 21,
  4423 (2021).
- M. Liscidini, J. E. Sipe, "Stimulated emission tomography", *Phys. Rev. Lett.* 111, 193602 (2013)
  (quantum–classical correspondence between SPDC and SFG/SHG).
- L. A. Wu, H. J. Kimble, J. L. Hall, H. Wu, "Generation of squeezed states by parametric down conversion",
  *Phys. Rev. Lett.* 57, 2520 (1986).
- L. H. Ford, T. A. Roman, *Phys. Rev. D* 55, 2082 (1997); C. J. Fewster, S. P. Eveson, *Phys. Rev. D* 58, 084010
  (1998); C. J. Fewster, M. J. Pfenning, *J. Math. Phys.* 47, 082303 (2006) (quantum energy inequalities).
- L. S. Brown, G. J. Maclay, *Phys. Rev.* 184, 1272 (1969); T. H. Boyer, *Phys. Rev. A* 9, 2078 (1974).
- K. Fukui, A. Tomita, A. Okamoto, K. Fujii, *Phys. Rev. X* 8, 021054 (2018); N. C. Menicucci, *Phys. Rev. Lett.* 112,
  120504 (2014); J. E. Bourassa et al., *PRX Quantum* 2, 010315 (2021).
- D. E. Zelmon, D. L. Small, D. Jundt, *J. Opt. Soc. Am. B* 14, 3319 (1997) (LN index); LN d33 = 25.2 pm/V as
  used throughout the studio's design study.
