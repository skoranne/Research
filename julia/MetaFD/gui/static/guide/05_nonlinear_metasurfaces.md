# Nonlinear metasurfaces: a quasi-BIC LiNbO3 dimer for SHG, checked by several solvers

## Goal and specification

Design a thin-film LiNbO3 metasurface that converts 1.55 µm light to its second harmonic at 0.775 µm much more
efficiently than the unpatterned film, and show that independent solvers agree on its efficiency. The device is the
studio's *recommended* design: a 0.3 µm X-cut LN film on SiO2, fully etched into a dimerised grating (two bars per
period of widths fΛ/2 and f(1 − α)Λ/2, f = 0.7, α = 0.15, Λ = 0.91659 µm). The small asymmetry α turns a symmetry-protected
 bound state in the continuum into a *quasi-BIC* that radiates weakly, with a radiative Q that grows like
1/α². The pump is a y-polarised plane wave (along the LN c-axis, so d33 = 25.2 pm/V is used) at normal incidence
from air.

Specification: SHG efficiency η = P_SH / (P_FF I_FF) at least 10⁵ times the film, with the resonance at 1.550 µm
± 1 nm, under a realistic loss cap (the material Q_m = 2000 that the Structure page sets as *loss Q*).

A second design is a 2D LN pillar array (the Structure preset *Square LN pillars*). Chapter 4 uses the same dimer
with α = 0.10 as a photon-pair source.

## Physics and approximations

- **η by reciprocity.** The Wave & SHG page and the `rcwa_jl` solver compute the FF field by anisotropic RCWA and
  the SH power in every propagating channel by the reciprocity overlap ∫ E_rev(2ω) · χ:E(ω)E(ω) dV. This is exact
  for the undepleted pump and agrees with the 1D χ2 FDTD to within 0.7 % on films of 0.3 to 1 µm (`results/ln_design/shg_validation.txt`).
- **Loss cap.** *loss Q* = 2000 gives LN an imaginary permittivity Re ε / Q. This stands in for absorption,
  roughness scattering and finite-array leakage. Without it the lossless Q (2260 for α = 0.15) and η would be
  unrealistically high.
- **The Q reported** is the mode Q from the width of the η(λ) line. Since η ∝ |L|⁴ for a Lorentzian field
  enhancement L, Q = λ / (FWHM_η / √(√2 − 1)).
- **Not modelled.** Finite beam and array size, pump depletion, fabrication sidewall angles (fully vertical bars),
  thermal and photorefractive effects. The 2D pillar results use a low Fourier truncation (see step 7).

## Step by step in the studio

1. **Load the structure.** Press *Load and open Structure* below. This is the preset *Recommended dimer quasi-BIC
   (α=0.15, Λ=0.91659)*. The [Structure](#/structure) page shows the two bars per period in 3D with the incoming FF
   (red) and outgoing SH arrows, and the x–z cross-section of the RCWA model.

   ```studio-structure structure
   {"schema": "metafd-structure/1", "name": "LN dimer quasi-BIC (recommended SHG / SPDC design)",
    "source": {"lambda_um": 1.55, "pol": "y", "theta_deg": 0, "phi_deg": 0, "side": "top", "intensity_W_cm2": 1e6, "kind": "cw"},
    "superstrate": "air", "substrate": "SiO2",
    "layers": [{"name": "LN film", "material": "LiNbO3", "thickness_um": 0.3, "patterned": true, "nonlinear": true}],
    "pattern": {"type": "dimer_grating", "period_um": [0.91659, 0.91659], "etch_um": 0.3, "fill": 0.7, "alpha": 0.15,
                "shape": "circle", "w_um": 0.4, "d_um": 0.4, "rot_deg": 0},
    "sheets": [], "crystal": {"c_axis": "y", "d33_pm_V": 25.2, "d31_pm_V": 4.4, "d22_pm_V": 2.1}, "loss_Q": 2000}
   ```

   ![Structure page: the dimer quasi-BIC with the incident FF and the outgoing SH](img/05_nl_structure.png)

2. **Fields and efficiency at 1.55 µm.** Open [Wave & SHG](#/wave) and press **Compute**. The page animates
   Re[E e^{−iωt}] of the FF and the radiated SH. The cards show:

   | card | value |
   |---|---|
   | R / T / A (FF) | 0.2318 / 0.2264 / 0.542 (absorbed by the loss cap) |
   | η_SHG / I | **1.103 × 10⁻¹⁰ cm²/W** (top 4.12 × 10⁻¹¹, bottom 6.91 × 10⁻¹¹) |
   | P_SH / P_FF at 1 MW/cm² | 1.10 × 10⁻⁴ (undepleted) |
   | enhancement | **2.39 × 10⁵ ×** over the unpatterned film (4.62 × 10⁻¹⁶ cm²/W) |

   ![Wave & SHG page: FF and SH fields of the dimer](img/05_nl_wave.png)

3. **Resolve the resonance.** Under *λ sweep* set *from* = 1.5 and *to* = 1.6 µm (empty means λ ± 30 nm), keep 61
   coarse points and press **Run λ sweep**. The sweep zooms on the η peak until the line holds at least 8 points. Result: λ_res =
   **1.5500 µm**, peak η = 1.103 × 10⁻¹⁰ cm²/W, FWHM of η 0.838 nm, mode **Q = 1191**. The loss cap
   Q_m = 2000 and the radiative Q 2260 combine to about (1/2260 + 1/2000)⁻¹ ≈ 1061; the fitted 1191 is close to that.
4. **Run independent solvers.** Open [Solvers & compare](#/solvers), tick `rcwa_jl` (node *local*, 21 points) and
   `fmmax` (node *spark*), and press **Run selected**. Both run as one comparison group. FMMAX is linear only, so it
   checks R and T; `rcwa_jl` adds the SHG. Then load two companion structures and run more solvers on them (step 5).
5. **Cross-check on structures where a third method applies.**
   - *The film* (Structure preset *Unpatterned LN film*; set *loss Q* empty): tick `tmm`, `metafd_nl1d` and `rcwa_jl`.
     The transfer matrix with the analytic χ2 film integral, the 1D χ2 FDTD (compact 4th order, Zelmon / Malitson
     Lorentz poles) and the RCWA are three independent methods.
   - *The suspended twin*: the χ2 FDTD `metafd_fdtd3d` needs a grid-aligned cell with LN and vacuum only. The
     twin below has the same dimer topology (w2c = 10: Λ = 0.95928 µm, t = 13Λ/40, bars 14Λ/40 and 10Λ/40, air on
     both sides, lossless). Run `metafd_fdtd3d` on spark (parameters λ = 1.55116 µm, Q estimate 479.4, 4 frames,
     force CPU) together with `rcwa_jl` locally.

   ```studio-structure solvers
   {"schema": "metafd-structure/1", "name": "suspended twin w2c=10",
    "source": {"lambda_um": 1.55, "pol": "y", "theta_deg": 0, "phi_deg": 0, "side": "top", "intensity_W_cm2": 1e6, "kind": "cw"},
    "superstrate": "air", "substrate": "air",
    "layers": [{"name": "LN", "material": "LiNbO3", "thickness_um": 0.311766, "patterned": true, "nonlinear": true}],
    "pattern": {"type": "dimer_grating", "period_um": [0.95928, 0.95928], "etch_um": 0.311766, "fill": 0.7, "alpha": 0.2857142857142857,
                "shape": "circle", "w_um": 0.4, "d_um": 0.4, "rot_deg": 0},
    "sheets": [], "crystal": {"c_axis": "y", "d33_pm_V": 25.2, "d31_pm_V": 4.4, "d22_pm_V": 2.1}, "loss_Q": null}
   ```

   ![Solvers & compare: the film group (tmm, rcwa_jl, metafd_nl1d) with R and T against λ and the metrics table with ratios to the transfer matrix](img/05_nl_solvers.png)

6. **Optimise α and Λ.** Load the recommended dimer again and open [DOE & optimize](#/doe). Tick *asymmetry α*
   (0.08 to 0.25) and *period Λ* (0.905 to 0.925 µm), choose *method* = Latin hypercube with 16 points, *mode* =
   resonance search with window ± 15 nm, objective η_SHG/I (maximise) with a λ constraint of 2 nm, and press
   **Start**. Each point is a full resonance search: the 16 points took 494 s on an 8-thread server under heavy load. The Pareto plot shows
   η against the bandwidth (FWHM of the η line, the inverse of Q): a narrow line gives a higher η only until the
   radiative Q reaches the loss Q.

   ![DOE & optimize: the finished run (right: best point, η against α and Λ, Pareto front of η against bandwidth, main effects, all evaluations). The form on the left shows the page's own settings, not the run's.](img/05_nl_doe.png)

7. **Second design: LN pillar array.** Load the Structure preset *Square LN pillars (t=0.6, Λ=0.92, w=0.828)*
   (card below) and run **Compute** and **Run λ sweep** (1.5 to 1.6 µm, 61 points) on the Wave & SHG page.

   ```studio-structure wave
   {"schema": "metafd-structure/1", "name": "LN square pillars",
    "source": {"lambda_um": 1.55, "pol": "y", "theta_deg": 0, "phi_deg": 0, "side": "top", "intensity_W_cm2": 1e6, "kind": "cw"},
    "superstrate": "air", "substrate": "SiO2",
    "layers": [{"name": "LN film", "material": "LiNbO3", "thickness_um": 0.6, "patterned": true, "nonlinear": true}],
    "pattern": {"type": "pillar_array", "period_um": [0.92, 0.92], "etch_um": 0.6, "fill": 0.7, "alpha": 0.15,
                "shape": "square", "w_um": 0.828, "d_um": 0.828, "rot_deg": 0},
    "sheets": [], "crystal": {"c_axis": "y", "d33_pm_V": 25.2, "d31_pm_V": 4.4, "d22_pm_V": 2.1}, "loss_Q": 2000}
   ```

   | quantity | pillars (M = 3, 49 orders) |
   |---|---|
   | η / I at 1.55 µm | 8.24 × 10⁻¹⁴ cm²/W (49 × the 0.6 µm film) |
   | resonance λ_res, mode Q | 1.5438 µm, 285 |
   | peak η / I | 1.94 × 10⁻¹² cm²/W |
   | enhancement at the resonance (set λ = 1.54378 µm on the Structure page, **Compute**) | **1158 ×** the 0.6 µm film (1.68 × 10⁻¹⁵ cm²/W) |
   | R / T / A at the resonance | 0.786 / 0.042 / 0.172 |

   The pillar array is a low-Q Mie-type resonance. Its peak η is **57 times lower** than the 0.3 µm dimer's at M = 3
   (92 times at M = 5), with
   twice the LN thickness: the quasi-BIC wins because its Q is set by α (and the loss cap), not by the radiation of
   an isolated pillar. A Fourier check shows how coarse M = 3 is: with *RCWA M* = 4 (81 orders) the same sweep gives
   λ_res = 1.5460 µm, peak η = 1.62 × 10⁻¹² cm²/W (−16 %) and Q = 288. With *RCWA M* = 5 (121 orders, 14 minutes here) it gives λ_res = 1.5467 µm, peak η = 1.19 × 10⁻¹² cm²/W (−39 % from M = 3) and Q = 286. So λ_res (within 3 nm) and Q (within 1 %) are settled, but the pillar's peak η is **not converged**: quote it only as "about 10⁻¹² cm²/W". The dimer (a 1D grating with M = 15) does not have this problem. The Structure preset *LN nanodisk
   array (t=0.6, Λ=0.85, d=0.55)* has **no** resonance between 1.5 and 1.6 µm (the sweep's peak sits at the band
   edge); at 1.55 µm its η is 1.73 × 10⁻¹⁵ cm²/W, only 1.03 × the film. A nanodisk design would first need its
   period or diameter tuned onto a resonance, for example with the DOE page in *tune Λ* mode.

## Results: the dimer and the DOE study

Dimer at 1.55 µm (Wave & SHG page and `rcwa_jl` job, M = 15, Q_m = 2000):

| quantity | value |
|---|---|
| η / I at 1.55 µm | 1.103 × 10⁻¹⁰ cm²/W (top 4.12 × 10⁻¹¹, bottom 6.91 × 10⁻¹¹) |
| enhancement over the 0.3 µm film | 2.39 × 10⁵ (specification: ≥ 10⁵, **met**) |
| λ_res, mode Q, FWHM of η | 1.5500 µm (specification ± 1 nm, **met**), 1191, 0.838 nm |
| conversion P_SH/P_FF at 1 MW/cm² | 1.10 × 10⁻⁴ |

The DOE study (Latin hypercube, 16 points, α ∈ [0.08, 0.25], Λ ∈ [0.905, 0.925] µm, resonance search ± 15 nm around
1.55 µm). The Pareto front of η against bandwidth (both maximised) is:

| α | Λ (µm) | λ_res (µm) | η / I (cm²/W) | Q | FWHM of η (nm) |
|---|---|---|---|---|---|
| 0.150 | 0.91254 | 1.5444 | 1.092 × 10⁻¹⁰ | 1191 | 0.834 |
| 0.164 | 0.92091 | 1.5541 | 1.070 × 10⁻¹⁰ | 1055 | 0.948 |
| 0.175 | 0.92350 | 1.5563 | 1.021 × 10⁻¹⁰ | 965 | 1.038 |
| 0.177 | 0.91861 | 1.5491 | 9.92 × 10⁻¹¹ | 941 | 1.060 |
| 0.207 | 0.91249 | 1.5365 | 7.81 × 10⁻¹¹ | 734 | 1.348 |
| 0.218 | 0.91704 | 1.5410 | 7.07 × 10⁻¹¹ | 668 | 1.485 |
| 0.220 | 0.91936 | 1.5439 | 6.95 × 10⁻¹¹ | 656 | 1.514 |

The row numbers (#) on the page are the order in which the points finished, which changes from run to run because
the points are evaluated in parallel; the 16 sample points themselves are fixed (seeded Latin hypercube), so the
table above is identified by α and Λ. Two more points (α = 0.245 and 0.235, Λ = 0.906 and 0.908 µm) are also listed as
non-dominated by the page, but they have no resonance in the window: their peak sits at the window edge (flag
*peak_at_edge*) with η ≈ 10⁻¹⁴ cm²/W and a meaningless "bandwidth". Ignore them (a third edge point, α = 0.188,
Λ = 0.90675 µm, is dominated). The six designs with α ≤ 0.14 are all dominated: their radiative Q exceeds the loss Q,
so they are under-coupled and both η and bandwidth drop. The largest η is at α ≈ 0.15, the critical-coupling point
Q_rad ≈ Q_m. This is the value the design study chose. The best *score* (η with the 2 nm λ constraint) is
α = 0.177, Λ = 0.91861 µm, the only point within 2 nm of 1.55 µm (λ_res = 1.5491 µm); **Apply best to structure**
writes it into the shared structure. To put the maximum-η design exactly on 1.55 µm, rerun with *mode* = *tune Λ to
put the peak at λt*.

## Verification: solver agreement

| structure | quantity | method 1 | method 2 | method 3 | agreement |
|---|---|---|---|---|---|
| 0.3 µm LN film on SiO2, 1.55 µm | η / I (cm²/W) | `tmm` 4.62486 × 10⁻¹⁶ | `rcwa_jl` 4.62486 × 10⁻¹⁶ | `metafd_nl1d` 4.62486 × 10⁻¹⁶ | < 10⁻⁶ |
| same | η top (reflected) | `tmm` 1.5393 × 10⁻¹⁷ | `rcwa_jl` 1.5393 × 10⁻¹⁷ | `metafd_nl1d` 1.5370 × 10⁻¹⁷ | FDTD −0.15 % |
| same | R | `tmm` 0.109967 | `rcwa_jl` 0.109967 | `metafd_nl1d` 0.110008 | FDTD +0.04 % |
| recommended dimer, λ0 | R / T | `rcwa_jl` 0.231847 / 0.226362 | `fmmax` 0.231867 / 0.226344 | | 2 × 10⁻⁵ |
| recommended dimer | peak η, λ_res, Q | `rcwa_jl` job 1.103 × 10⁻¹⁰, 1.5500 µm, 1192 | Wave page 1.103 × 10⁻¹⁰, 1.5500 µm, 1191 | design study 1.104 × 10⁻¹⁰ (`shg_design.txt`) | 0.1 % |
| suspended twin w2c = 10 | peak η (cm²/W) | `rcwa_jl` 7.572 × 10⁻¹¹ at 1.5499 µm, Q 476 | `metafd_fdtd3d` 7.556 × 10⁻¹¹ at 1.55116 µm (Q 479.4) | design-study FDTD 7.5513 × 10⁻¹¹ | −0.21 % |
| same | FDTD checks | steady state 0.9999 (1st vs 2nd half of the window) | R + T = 1.0044 (lossless) | 177 109 steps, 203 s on spark | |

The χ2 FDTD solves Maxwell's equations in the time domain with the full 3m χ2 tensor and Lorentz-pole dispersion.
It has nothing in common with the RCWA reciprocity route except the material data, so the 0.2 % agreement on a
Q ≈ 480 resonance is strong evidence that the RCWA efficiencies (and the 10⁵ enhancement) are right. The FDTD
resonance sits 1.3 nm to the red of the RCWA one, which is the O(h⁴) discretisation shift at 40 nodes per period;
comparing peak to peak removes it.

## Limitations and next steps

- **Loss model.** *loss Q* is a single number standing in for several mechanisms. The optimum α moves with it: the
  design study's table (`results/ln_design/shg_design.txt`) shows that with Q_m = 10⁴ the best of its α values is
  0.075 (η = 2.68 × 10⁻⁹ cm²/W), not 0.15, so a DOE with *loss Q* = 10⁴ should be rerun before fabricating a
  lower-loss device.
- **2D patterns.** The pillar and nanodisk arrays use RCWA M = 3 by default (orders −3..3 on each axis, 49 in total). This is
  enough to find resonances and Q, but the pillars' peak η still changes by 39 % from M = 3 to M = 5 (step 7). Use
  *RCWA M* on the Wave page, or a solver job, for production numbers.
- **The FDTD check uses a twin.** The suspended, grid-aligned twin is a different structure from the device on
  SiO2. It checks the method, not the device. A FDTD of the device itself needs substrate support in
  `metafd_fdtd3d`, which it does not have today.
- **χ3 (Kerr).** The studio's pages handle χ2 only. MetaFD's 1D and 3D FDTD support χ3, but no page exposes it, so
  a Kerr metasurface cannot be designed in the studio yet.
- **Next steps.** Add *tolerance δ* = 5 nm in the DOE evaluator to rank designs by fabrication tolerance, and use
  [chapter 4](04_squeezed_light_spdc.md) to turn the same resonance into a pair source.

## References

- K. Koshelev, S. Lepeshov, M. Liu, A. Bogdanov, Y. Kivshar, "Asymmetric metasurfaces with high-Q resonances
  governed by bound states in the continuum", *Phys. Rev. Lett.* 121, 193903 (2018).
- A. Fedotova et al., "Second-harmonic generation in resonant nonlinear metasurfaces based on lithium niobate",
  *Nano Lett.* 20, 8608 (2020).
- L. Carletti, K. Koshelev, C. De Angelis, Y. Kivshar, "Giant nonlinear response at the nanoscale driven by bound
  states in the continuum", *Phys. Rev. Lett.* 121, 033903 (2018).
- M. G. Moharam, E. B. Grann, D. A. Pommet, T. K. Gaylord, "Formulation for stable and efficient implementation of
  the rigorous coupled-wave analysis of binary gratings", *J. Opt. Soc. Am. A* 12, 1068 (1995); L. Li, "Use of
  Fourier series in the analysis of discontinuous periodic structures", *J. Opt. Soc. Am. A* 13, 1870 (1996).
- FMMAX: M. F. Schubert, A. M. Hammond, "Fourier modal method for inverse design of metasurface-enhanced micro-LEDs",
  *Opt. Express* 31, 42945 (2023).
- D. E. Zelmon, D. L. Small, D. Jundt, *J. Opt. Soc. Am. B* 14, 3319 (1997) (LN index); I. H. Malitson, *J. Opt.
  Soc. Am.* 55, 1205 (1965) (SiO2 index); d33 = 25.2 pm/V from I. Shoji, T. Kondo, A. Kitamoto, M. Shirane, R. Ito,
  "Absolute scale of second-order nonlinear-optical coefficients", *J. Opt. Soc. Am. B* 14, 2268 (1997); d31 = 4.4 and
  d22 = 2.1 pm/V as used by the design study (`src/spdc.jl`).
