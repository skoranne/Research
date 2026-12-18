# Cloaking device: a silver-shell cloak at 500 nm and a mantle cloak at 3 GHz

## Goal and specification

Make a sub-wavelength dielectric rod nearly invisible to a plane wave by cancelling its scattering.

| | Design A: plasmonic-shell cloak (visible) | Design B: mantle (metasurface) cloak (microwave) |
|---|---|---|
| Object | infinite rod, ε = 4 (lossless), diameter 100 nm = λ0/5 | infinite rod, ε = 3 (lossless), diameter 19.99 mm = λ0/5 |
| Wavelength | λ0 = 500 nm | f0 = 3 GHz (λ0 = 99.93 mm) |
| Polarisation | E along the rod axis (TM, Ez) | E along the rod axis (TM, Ez) |
| Cloak | a conformal silver shell (real, lossy Ag: Rakić model) | an ultrathin inductive sheet at radius 11.0 mm |
| Target | ≥ 10 dB less total scattering width σ_sca at λ0; report bandwidth, loss, ±5 % radius tolerance; full-wave check | ≥ 10 dB at f0; bandwidth; loss of the sheet |

Both targets are met (design table below). The chapter also shows what does *not* work (the other polarisation, gold
instead of silver, optimising for the whole band) and two reference problems: the Alù–Engheta sphere and the
reduced-parameter transformation-optics cloak.

## Physics and approximations

- **Scattering cancellation** (Alù & Engheta 2005). A small object scatters mainly through its lowest multipole. For a
  rod with E along its axis that is the n = 0 line dipole, whose strength is the area integral of the polarisation
  (ε − 1)E. A shell with ε_s < 1 polarises in anti-phase. With a core of radius a and a shell of outer radius b, the
  quasi-static condition (ε_c − 1)a² + (ε_s − 1)(b² − a²) = 0 gives γ² = (a/b)² = (ε_s − 1)/(ε_s − ε_c). Silver below
  its plasma frequency has ε_s < 0 and can play that role.
- **Mantle cloak** (Alù 2009). The shell is replaced by a sheet of surface impedance Z_s = jX_s (engineering
  convention e^{+jωt}; X_s > 0 inductive). The sheet current cancels the core's polarisation current. For the n = 0
  term the studio uses X_s = 2 η0 a_c / (k0 a² (ε − 1)) (sheet at radius a_c). This is the studio's own quasi-static
  derivation: Alù's paper could not be consulted for this guide, so the formula is checked numerically instead (it
  removes the n = 0 coefficient of a small rod to 10⁻⁴ in the core tests) and is used only as the optimiser's start. The sheet is ideal: local, isotropic, of zero thickness,
  with X ∝ ω (an inductive grid) unless you choose otherwise.
- **Exact solution.** Every number on the page comes from the exact multilayer series (Lorenz–Mie for the circular
  cylinder at normal incidence; Mie for the sphere). Nothing is discretised. The quasi-static formulas only give the
  starting point; the optimiser then minimises the exact σ_sca. The Bessel and Hankel functions are the studio's own
  implementation, checked against SpecialFunctions.jl for real and complex arguments (core test `test/t_cloak.jl`).
- **Units.** For the 2D rod σ is a scattering *width* (µm per unit length). The page also shows it normalised to the
  geometric width 2a. Reduction is 10 log10(σ_sca,bare / σ_sca,cloaked).
- **What is not modelled.** Finite rod length and end effects, oblique incidence, surface roughness, non-local
  (spatially dispersive) response of an 11 nm silver film, and the internal structure of a real metasurface. The
  silver permittivity is the Rakić et al. (1998) Lorentz–Drude fit to measured data, the same fit MEEP uses, so the
  full-wave check below sees the same material.

## Step by step in the studio

1. Open the [Cloaking](#/cloak) page (rail group *Devices*). Choose the worked example *Ag-shell cloak of an ε = 4 rod*
   or follow the link [Ag-shell example](#/cloak?preset=ag_tm). The form now reads: geometry *cylinder (2D)*,
   polarisation *TM: E ∥ axis*, cloak *scattering-cancellation shell*, length unit *nm*, λ0 = 500, band 400–700,
   ε_core = 4, core radius a = 50, shell material *Ag (Rakić LD)*, outer radius b = 61.5.
2. **Quasi-static start.** Open the *Checks & tolerance* tab. At 500 nm the page shows ε_Ag = −7.632 + 0.731i and the
   quasi-static γ = 0.8615, i.e. b = 58.04 nm. Press **Quasi-static value**: b is set to 58.04 nm and the reduction is
   only **7.78 dB**. At ka = 0.63 the rod is not quasi-static enough for the formula.
3. **Optimise.** Leave *optimise for* = *λ0 only* and press **Optimise shell radius**. A coarse scan of b from 1.001a to
   3a and a golden-section refinement of the exact σ_sca give **b = 61.45 nm** (an 11.45 nm Ag shell) and a reduction
   of **15.26 dB**. Rounded to b = 61.5 nm (the example's value) the reduction is still 15.26 dB.

   ![Cloaking page, design A: σ_sca of the bare and cloaked rod (left; σ_abs and σ_ext of the cloak dashed) and the reduction (right, 10 dB line green)](img/01_cloak_spectrum.png)

4. **Read the spectrum** (*Scattering spectrum* tab). σ_sca of the bare rod is 2.198 × 2a; with the shell it is
   0.0655 × 2a at 500 nm. The reduction is ≥ 10 dB from **475.3 to 536.4 nm (12.2 % of λ0)** and ≥ 3 dB from 429 to
   625 nm. Silver absorbs: σ_abs = 0.303 × 2a, 13.8 % of the bare scattering, so the *extinction* falls by only
   **7.76 dB**. A detector that sees the shadow (forward extinction), not the scattered light, sees a smaller effect.
5. **Which multipole is cancelled** (*Multipole orders* tab). The n = 0 line dipole falls from 0.2178 µm to 0.00257 µm
   (19.3 dB). The n = ±1 term *grows* from 0.00196 µm to 0.00398 µm and is now the largest residual: the cloak trades a
   large monopole for a small dipole.

   ![Cloaking page, design A: per-order contributions at λ0 (table) and the cloaked per-order spectra](img/01_cloak_orders.png)

6. **Near field** (*Near field* tab). The total |Ez| of the bare and cloaked rod share one colour scale, and so do the
   scattered fields (outside the object) in the second row. The plane wave passes the cloaked rod almost undisturbed;
   the scattered near field is a few times weaker than for the bare rod.

   ![Cloaking page, design A: total |Ez| (top) and scattered |Ez| (bottom), bare (left) and cloaked (right)](img/01_cloak_fields.png)

7. **Far field** (*Far field* tab). The bistatic width σ(φ) of the cloaked rod is 12.7–19.3 dB below the bare rod in every
   direction; it stays mirror-symmetric about the forward direction.

   ![Cloaking page, design A: bistatic scattering width σ(φ), bare and cloaked, and the polar plot of the cloaked rod in dB](img/01_cloak_far.png)
8. **Tolerance** (*Checks & tolerance* tab). The page recomputes the design with each radius 5 % off (table below).
   The worst case, a core 5 % too large, still gives 12.58 dB.
9. **Full-wave check.** Press **Verify with MEEP (job)** (MEEP px/µm = 400). The job `meep_cloak` runs on spark and
   the [Jobs](#/jobs) page shows its log and spectra. See *Verification* below.
10. **Design B.** Choose the example *Mantle cloak of an ε = 3 rod (3 GHz …)* or follow
    [mantle example](#/cloak?preset=mantle_mw&design=point). The length unit switches to mm. The quasi-static
    reactance is **X_s = 660.0 Ω**; **Optimise X_s** gives **X_s = 487.1 Ω** (inductive) and **18.95 dB** at 3 GHz.

    ![Cloaking page, design B: the mantle cloak at 3 GHz after Optimise X_s](img/01_cloak_mantle.png)

## Design table

| | Design A (Ag shell, 500 nm) | Design B (mantle, 3 GHz) |
|---|---|---|
| core | ε = 4, a = 50 nm (D = λ0/5) | ε = 3, a = 9.993 mm (D = λ0/5) |
| cloak | Ag shell, b = 61.5 nm (11.5 nm thick) | sheet at a_c = 11.0 mm, X_s = 487 Ω (inductive, X ∝ f) |
| quasi-static start | b = 58.04 nm (7.78 dB) | X_s = 660.0 Ω |
| σ_sca reduction at λ0 | **15.26 dB** | **18.95 dB** |
| σ_sca bare → cloaked | 2.198 → 0.0655 × 2a | 1.218 → 0.0155 × 2a |
| ≥ 10 dB band | 475.3–536.4 nm (12.2 %) | 2.688–3.299 GHz (20.7 % in λ) |
| absorption | σ_abs = 0.303 × 2a (13.8 % of bare σ_sca); σ_ext −7.76 dB | none for an ideal reactive sheet; R_s = 20 Ω: 18.39 dB, σ_ext −10.22 dB |
| core radius −5 % / +5 % | 14.41 / 12.58 dB | 17.47 / 16.04 dB |
| shell thickness −5 % / +5 % | 14.81 / 14.65 dB | — (gap ±5 %: 18.95 dB) |
| all radii −5 % / +5 % | 15.96 / 13.54 dB | 17.47 / 16.04 dB |

Things that do not work, with the same page:

- **The other polarisation.** With H along the axis (TE) the same silver shell makes the rod *more* visible
  (−4.03 dB): there the leading term is the n = ±1 dipole, and at ka = 0.63 a single plasmonic shell cannot cancel it
  without exciting the shell's own resonances. A TE cloak of this size needs another design (a thinner, ENZ-like shell
  or a multilayer).
- **Gold instead of silver** (same 11.5 nm shell): 4.15 dB. At 500 nm Au is barely metallic (Rakić ε ≈ −3 + 3i).
- **Optimising for the whole band** (*optimise for* = *whole band*) gives b = 57.21 nm: a mean reduction of 5.80 dB over
  400–700 nm but only 6.25 dB at 500 nm and no 10 dB band. One homogeneous shell cancels well only near one frequency.
- **Loss is the limit.** A hypothetical lossless shell with ε = −7.632 (Im ε = 0) reaches 17.26 dB with a 10 dB band
  over 51 % of λ0. Silver's Im ε = 0.73 costs 2 dB at λ0 and three quarters of the bandwidth.

## Verification

**Checks on every solve** (*Checks & tolerance* tab):

- Optical theorem: σ_ext from the forward amplitude, −(4/k) Re Σ c_n, equals the Poynting flux of the series fields
  through a circle around the rod (σ_sca + σ_abs) to better than 10⁻¹⁴ for the bare and cloaked rods of both designs.
  The scattered-field flux equals (4/k) Σ |c_n|² to the same level.
- Series convergence: adding 8 orders changes σ_sca by less than 10⁻¹⁴ of the bare σ_sca.
- Energy: for lossless cases (design B, the sphere, the TO cloak) |σ_abs| < 10⁻¹⁰ of the bare σ_sca.

**Analytic limits** (core tests): the single rod equals Bohren & Huffman's cylinder series (`src/gold.jl`); a
PEC rod gives c_n = −J_n/H_n and the small-radius logarithmic limit; small rods give c_0 = i(π/4)(ka)²(ε − 1) (E ∥ axis)
and c_1 = i(π/4)(ka)²(ε − 1)/(ε + 1) (H ∥ axis); a small sphere gives the Rayleigh cross section; the quasi-static
cancellation (shell and mantle) removes the leading coefficient of a small rod to 10⁻⁴.

**Published numbers** (Alù & Engheta 2005, test `t_cloak.jl`): their eq. (9) gives γ = 0.61 for an ε = 4 sphere
under an ε = −3 cover and γ = 0.825 (a_c = 1.21 a) for an ε = −3 sphere under an ε = 10 cover, as quoted; the
anomalous-scattering resonance of the latter falls at a_c ≈ 1.05 a, as quoted. In their full-wave Fig. 3 example
(a_c = λ0/100) the exact σ minimum is at γ = 0.611, "very close to" the quasi-static value, and it moves to smaller γ
for larger particles, as in their figure. For their Fig. 8–9 sphere (ε = 10, a = λ0/5, ε_c = 0.1) a cover permeability
μ_c = 0.025 cancels the magnetic dipole at a_c/a = 1.12, the value they quote. Through the page, the
[Alù–Engheta example](#/cloak?preset=ae_sphere&design=point) optimises a_c/a to 1.130 (7.39 dB; the residual is the
magnetic dipole, as the paper explains).

**Independent full-wave solver: MEEP.** The job `meep_cloak` (`gui/jobs/run_cloak_meep.py`) runs MEEP 1.36.0 in 2D on
spark: a broadband plane wave (Ez), an empty run for the incident field, then the bare and the cloaked rod, with
closed flux boxes for the scattered field (σ_sca) and the total field (σ_abs). Silver is MEEP's own Rakić model.
Results for design A:

| MEEP resolution | px across the Ag shell | σ_sca bare at 500 nm | reduction at 500 nm | ≥ 10 dB band | max error vs series, bare / cloaked σ_sca | wall time (3 runs) |
|---|---|---|---|---|---|---|
| 200 px/µm | 2.3 | 0.21966 µm | 15.16 dB | 474.7–534.3 nm | 0.06 % / 1.9 % | 22 s |
| 400 px/µm | 4.6 | 0.21975 µm | 15.27 dB | 475.4–536.7 nm | 0.02 % / 0.21 % | 3.2 min |
| 800 px/µm | 9.2 | 0.21979 µm | 15.26 dB | 475.2–536.4 nm | 0.005 % / 0.10 % | 20 min |
| exact series | — | 0.21979 µm | 15.26 dB | 475.3–536.4 nm | — | < 1 s |

The errors are the largest difference over the 61 MEEP frequencies in 400–700 nm, as a fraction of the largest σ_sca
of that curve. The MEEP σ_abs of the lossless bare rod (which must be 0) stays below 7 × 10⁻⁵ of its σ_sca, a measure
of the flux-box error. With 9 grid cells across the 11.5 nm silver shell MEEP reproduces the reduction at 500 nm to
0.004 dB and the 10 dB band edges to 0.1 nm; at 200 px/µm (2.3 cells across the shell) the reduction is 0.1 dB low.
**Design A is confirmed by an independent full-wave solver.** (The three runs above shared spark's CPU at the same
time; the wall times are indicative. MetaFD's own 2D FDTD could not be used: its TM solver has no dispersive metal and
its dispersive solver is TE only.)

## Reference problem: the reduced transformation-optics cloak

The [TO example](#/cloak?preset=to_cummer) is the cylindrical cloak of Schurig et al. (2006) and Cummer et al. (2006):
a PEC rod of diameter 0.2 m inside a cloak of diameter 0.4 m at 2 GHz, with the *reduced* parameters
μ_r = ((r − R1)/r)², μ_φ = 1, ε_z = (R2/(R2 − R1))² (E along the axis). The page solves it exactly: the medium depends
on r only, so each order obeys a radial ODE, (1/r)(r ψ'/μ_φ)' − n²ψ/(μ_r r²) + k0² ε_z ψ = 0, which the studio integrates
with RK4 from the Frobenius solution at the PEC and matches to J_n + c_n H_n outside. Check: with the *ideal* Pendry
parameters (μ_r = (r − R1)/r, μ_φ = r/(r − R1)) the same solver returns σ_sca more than 200 dB below the bare PEC rod
(invisible up to round-off), as it must.

Result: the lossless reduced cloak lowers σ_sca by **5.96 dB** at 2 GHz (it is not matched to free space, so it still
reflects), and with a loss tangent of 0.1 (Cummer's case 2) only **2.10 dB**, while the extinction gets *worse*
(−1.25 dB). This is why scattering-cancellation cloaks, which need no singular or extreme parameters, are the practical
choice for small objects.

**Why no FDTD of the TO cloak.** The reduced medium has μ_r → 0 at the inner surface (a local wave speed that diverges),
and the in-plane μ tensor rotates with φ. MetaFD's 2D FDTD (`src/fdtd2d.jl`, `src/fdtd2d_te.jl`) has neither
anisotropic nor magnetic media, and in MEEP the μ_r → 0 layer would need clamping and a much smaller Courant number.
The exact radial-ODE solution above is used instead; a meshed check would need a finite-element solver with
anisotropic μ (as in Cummer et al.). Likewise the mantle cloak (a zero-thickness impedance sheet) is not meshed.

## Limitations and next steps

- Ideal circular geometry, infinite length, normal incidence. A real rod needs a 3D model (finite length, ends).
- The 11.5 nm silver shell is at the limit of continuous-film deposition; a real film is rougher and lossier than the
  Rakić fit, and non-local effects in such thin films (not modelled) shift the plasmonic response by a few nm.
- One frequency: a single homogeneous shell cancels one multipole near one frequency (12 % bandwidth here). Broader
  bands need multilayer or dispersion-engineered shells, which the series solver supports (the API accepts any number
  of layers; the page exposes one).
- The mantle is an ideal impedance sheet. A real metasurface (meander lines, strips) has its own dispersion and
  angular response, which must be designed separately and then fed back as X_s(f).
- The sphere is solved by the exact series, but near-field maps and the MEEP check are for the cylinder only.

## References

- A. Alù and N. Engheta, "Achieving transparency with plasmonic and metamaterial coatings", *Phys. Rev. E* 72, 016623
  (2005).
- A. Alù, "Mantle cloak: invisibility induced by a surface", *Phys. Rev. B* 80, 245115 (2009). (cited for the concept; not consulted, see above)
- D. Schurig, J. J. Mock, B. J. Justice, S. A. Cummer, J. B. Pendry, A. F. Starr, D. R. Smith, "Metamaterial
  electromagnetic cloak at microwave frequencies", *Science* 314, 977 (2006).
- S. A. Cummer, B.-I. Popa, D. Schurig, D. R. Smith, J. B. Pendry, "Full-wave simulations of electromagnetic cloaking
  structures", *Phys. Rev. E* 74, 036621 (2006).
- J. B. Pendry, D. Schurig, D. R. Smith, "Controlling electromagnetic fields", *Science* 312, 1780 (2006).
- A. D. Rakić, A. B. Djurišić, J. M. Elazar, M. L. Majewski, "Optical properties of metallic films for vertical-cavity
  optoelectronic devices", *Appl. Opt.* 37, 5271 (1998) (Ag and Au Lorentz–Drude parameters; the same values as
  `meep/materials.py`).
- C. F. Bohren and D. R. Huffman, *Absorption and Scattering of Light by Small Particles* (Wiley, 1983), ch. 4 and 8.
- A. F. Oskooi et al., "MEEP: A flexible free-software package for electromagnetic simulations by the FDTD method",
  *Comput. Phys. Commun.* 181, 687 (2010).
