# 3. A MoS2-based EUV multilayer mirror (13.5 nm)

## Goal and specification

EUV lithography images at λ = 13.5 nm (91.8 eV) with all-reflective optics. Each mirror and the mask blank is a Bragg
multilayer of about 40 bilayers of Mo and Si, used near normal incidence (6° on the mask). The design goals are:

- the highest peak reflectance R at 13.5 nm and 6° (unpolarised);
- a bandwidth (FWHM) of about 0.5–0.6 nm, so that it matches the other mirrors of the column;
- a capping layer that survives cleaning and oxidation (Ru is the industry standard);
- tolerance to interface roughness, interdiffusion and layer-thickness errors.

The question for this chapter is whether **MoS2** improves such a mirror, either as the reflector layer, as a diffusion
barrier between Mo and Si, or as a cap. The reference is Mo/Si: about 74 % in theory and about 70 % for the best
fabricated mirrors.

## Physics and approximations

- **Optical constants.** The studio computes n = 1 − δ + iβ at any λ from the Henke atomic scattering factors f1, f2.
  These come from the CXRO tables, which are stored in `gui/data/euv/` with their source, date and terms. The relation is
  (δ, β) = (r_e λ²/2π) Σ_a n_a (f1, f2), where n_a is the atomic number density of each element and follows from the
  chemical formula and the density. This is the independent-atom approximation: there are no chemical shifts, no
  near-edge fine structure, and the density is an input. MoS2 uses 5.06 g/cm³, the crystalline (2H) value. Sputtered,
  amorphous MoSx is lighter, so the library also has `aMoS2` at a nominal 4.5 g/cm³. That value is an assumption, not a
  measurement.
- **Reflectance.** The stack is planar and the ambient is vacuum. Reflectance comes from the exact Parratt recursion for s
  and p. Two independent formulations recompute it on every run: 2×2 transfer matrices, and the Abelès characteristic
  matrix for sharp interfaces.
- **Roughness and interdiffusion.** Each interface reflection coefficient is multiplied by the Névot–Croce factor
  exp(−2 k_z,a k_z,b σ²) (Debye–Waller is an option). This is a specular-loss model: light scattered diffusely is not
  computed, and with σ > 0 the "absorbed" part 1 − R − T includes it. Chemical interdiffusion (MoSi2 formation) is
  modelled by explicit interlayers.
- **Fields.** |E|²(z) is computed through the stack, and the absorption of each layer from k0 Im ε ∫|E|² dz / cos θ.
- **Not modelled.** Thermal and EUV-induced changes, oxidation and contamination of the cap, stress, the real
  stoichiometry and density of deposited MoS2, and any chemistry between S and Si. The optics here cannot decide
  whether MoS2 survives as a barrier.

## Step by step in the studio

1. Open [EUV mirror](#/euv). The page loads the preset **Mo/Si ideal (Ru cap)**: 2 nm Ru on 40 × [Si 4.10 / Mo 2.86 nm]
   on SiO2, with λ0 = 13.5 nm, θ0 = 6° and unpolarised light. The cards across the top show R, the peak, the FWHM, the
   angular acceptance, d and Γ, R∞ and T. The check line under them should show three green *pass* badges (see step 9).

   ![R(λ) of the ideal Mo/Si mirror](img/03_euv_spectrum.png)

2. **Optimise.** Press **Optimise d, Γ**. The optimiser maximises R(λ0, θ0) over the period d and the absorber fraction
   Γ = d_Mo / d. It first evaluates a 25 × 25 grid around the refraction-corrected Bragg period, then refines with
   Nelder–Mead. For Mo/Si it finds d = 6.954 nm, Γ = 0.411 and R = 73.84 %. The plain Bragg-law period (7.017 nm) is
   0.9 % too long, because it ignores absorption and the standing-wave weighting. The preset is this optimum rounded to
   0.01 nm.
3. **Spectrum and angle.** The **R(λ)** tab shows the peak, R = 73.83 % at 13.508 nm, with FWHM = 0.630 nm. The dashed
   red line marks the modified Bragg law; it lies 0.1 nm short of the true peak. In the **R(θ)** tab, R stays above half
   its maximum from 0 to 12.6°. s and p coincide near normal incidence: Rs = 74.21 % and Rp = 73.43 % at 6°.

   ![R(θ) at 13.5 nm](img/03_euv_angle.png)
4. **Standing wave.** Open the **|E|² in the stack** tab. Below the plot, a colour strip shows the layers. The field has
   one node and one antinode per period. The nodes sit at the bottom (Mo-on-Si) interface of each Mo layer, the
   antinodes in the Si, and the intensity contrast is strong (min < 0.1 × max). That is why a thin Mo layer (Γ ≈ 0.4)
   absorbs little. With sharp interfaces the light is absorbed 13.9 % in Mo, 9.2 % in Si and 2.2 % in the Ru cap.

   ![standing wave](img/03_euv_field.png)

5. **How many periods.** The **R vs N** tab compares R(N) with R∞, the semi-infinite stack computed from the Bloch
   eigenvector of one period. For Mo/Si, R∞ = 74.56 % and N = 40 periods reach 99 % of it.
6. **Optical constants.** The **Optical constants** tab plots δ(λ) and β(λ) from 11 to 15 nm, and tabulates the library
   at 13.5 nm against CXRO's own calculator (the largest difference is 7e-4 relative). The key numbers are:

   | material | δ | β |
   |---|---|---|
   | Mo | 0.07620 | 0.00644 |
   | Si | 0.00100 | 0.00183 |
   | MoS2 (5.06) | 0.03725 | 0.00542 |
   | S | 0.01495 | 0.00359 |
   | B4C | 0.03623 | 0.00515 |
   | Ru | 0.11364 | 0.01707 |

   Sulfur hurts. Two S atoms per Mo halve the refractive contrast with Si (δ 0.037 instead of 0.076), while β drops by
   only 16 %. MoS2 is therefore a weaker but almost as lossy reflector. Optically it is nearly a twin of B4C.

   ![optical constants](img/03_euv_nk.png)

7. **MoS2 designs.** Load the presets one after another, or press **Compare presets** (the **Compare designs** tab):

   ![all designs side by side](img/03_euv_compare.png)

   - **MoS2/Si**: MoS2 replaces Mo. The optimum is d = 6.89 nm and Γ = 0.44 (the preset rounds the layers to 3.86 / 3.04 nm, d = 6.90 nm), giving R = 51.15 % with 40 periods. The narrow
     FWHM of 0.401 nm and N99 = 74 periods both follow from the weak contrast.
   - **MoS2/Si, N = 80**: R = 59.05 %, which is close to its R∞ (59.67 %). Even with twice the periods it stays 15
     points below Mo/Si.

     ![MoS2/Si needs ~75 periods to saturate](img/03_euv_mos2_si.png)

   - **Mo/MoS2/Si barriers**: 0.40 nm of MoS2 on the Mo-on-Si interface and 0.25 nm on the Si-on-Mo interface. These are
     the B4C thicknesses of Bajt et al. Re-optimised, R = 72.95 %, the same as Mo/B4C/Si (73.01 %) within 0.1 %.
   - **Mo/Si with a MoS2 cap**: 2 nm of MoS2 in place of Ru gives R = 73.06 %, against 73.82 % with Ru. A thinner cap
     costs less. The Sensitivity tab's cap scan finds the best Ru thickness, 1.8 nm (73.84 %).
   - **Mo/MoS2** (MoS2 as the spacer): R = 39.08 %. MoS2 absorbs too much to be a spacer.

8. **Sensitivity.** Press **Sensitivity**. The tab scans four things: σ on every interface, a systematic period error,
   Γ, and the cap thickness. It also runs a Monte Carlo of independent Gaussian thickness errors on every layer (200
   samples, fixed seed). For ideal Mo/Si the results are:
   - R = 72.71 % at σ = 0.3 nm, 71.80 % at 0.4 nm and 67.09 % at 0.7 nm;
   - R falls by 1 % (absolute) for a period error of ±0.5 %;
   - random errors of 0.1 nm rms give a mean R of 72.97 % (std 0.65 %);
   - random errors of 0.2 nm rms give a mean of 68.59 %, with a long tail, because the errors accumulate with depth.

   MoS2/Si is about twice as sensitive: its period tolerance for −1 % is ±0.2 %.

   ![sensitivity of ideal Mo/Si](img/03_euv_sens.png)

9. **Verify.** The **Verify** tab lists the three in-process checks for the current stack: Parratt against transfer
   matrices, Parratt against Abelès, and the energy balance R + T + ΣA − 1. All three are at round-off (below 1e-13). The tab also
   starts the full-wave job **euv_ml_fdtd** (described in *Verification*). The job number appears; when it finishes,
   the table lists R_s and R_p from the FDTD at each grid step, next to the TMM values.

## Results

All designs are at 13.5 nm, 6°, unpolarised, with a 2 nm cap (Ru unless stated), on SiO2, with sharp interfaces unless
stated. "R(σ = 0.3)" applies the same Névot–Croce σ to every interface, for a like-for-like comparison.

| design | N | d (nm) | Γ | R | FWHM (nm) | θ½ (°) | R∞ | N99 | R(σ = 0.3) |
|---|---|---|---|---|---|---|---|---|---|
| Mo/Si ideal | 40 | 6.960 | 0.411 | 73.82 % | 0.630 | 12.60 | 74.56 % | 40 | 72.71 % |
| Mo/Si + MoSi2 interlayers (1.0 / 0.5 nm), σ = 0.3 | 40 | 6.970 | 0.308 | 69.87 % | 0.573 | 12.53 | 71.08 % | 45 | 69.87 % |
| Mo/B4C/Si (0.4 / 0.25 nm) | 40 | 6.950 | 0.358 | 73.01 % | 0.622 | 12.26 | 73.89 % | 42 | 71.79 % |
| **Mo/MoS2/Si (0.4 / 0.25 nm)** | 40 | 6.960 | 0.358 | **72.95 %** | 0.623 | 12.59 | 73.75 % | 41 | 71.78 % |
| **Mo/Si, MoS2 cap** | 40 | 6.950 | 0.410 | **73.06 %** | 0.630 | 12.36 | 73.94 % | 42 | 71.93 % |
| **MoS2/Si** | 40 | 6.900 | 0.441 | **51.15 %** | 0.401 | 11.55 | 58.48 % | 74 | 49.31 % |
| **MoS2/Si** | 80 | 6.870 | 0.399 | **59.05 %** | 0.308 | 9.75 | 59.67 % | 81 | 57.53 % |
| Mo/MoS2 (MoS2 spacer) | 40 | 7.200 | 0.476 | 39.08 % | 0.398 | 11.58 | 41.55 % | 60 | 37.64 % |

**Comparison with published Mo/Si.** Ideal Mo/Si is 73.8 % with the Ru cap here; textbook values for ideal Mo/Si are
about 74–75 % (Louis et al. 2011). The interface model of this tool has to be calibrated against measured mirrors:

- Roughness alone, σ = 0.3–0.4 nm of Névot–Croce, costs only 1–2 % (72.7–71.8 %).
- The measured ~68.7 % of plain Mo/Si (Braun et al. 2002) and ~70 % of interface-engineered Mo/Si (Bajt et al. 2001)
  need either an effective σ ≈ 0.6 nm (69.04 %), or silicide interlayers plus σ = 0.3 nm. The latter is the realistic preset,
  at 69.87 %.

**Does MoS2 help?**

- *As the reflector layer: no.* Sulfur dilutes Mo. Per formula unit it adds 2 × 16 electrons of weak scatterers with
  non-negligible absorption, so δ falls by half while β barely changes. The result is 51 % at 40 periods and 59 % even at
  80 periods, against 74 % for Mo/Si.
- *As the spacer: no* (39 %).
- *As a diffusion barrier: optically neutral.* At the B4C thicknesses it reflects within 0.1 % of B4C, and with equal
  interface widths it beats the silicide-interlayer reality (71.8 % against 69.9 %). Any gain would have to come from
  chemistry: whether MoS2 actually blocks MoSi2 formation and does not release S into Si. This tool cannot predict that.
  It needs deposition experiments, or atomistic modelling followed by measured interface profiles.
- *As a cap:* 2 nm of MoS2 costs 0.8 % against 2 nm of Ru. A 2D MoS2 cap would be chosen for chemical stability,
  not for reflectance.

**Literature.** We found no published reflectance measurement of a MoS2-based EUV multilayer. The closest work is an XUV
reflectivity measurement of mono- and bilayer MoS2 between 25 and 90 eV, which stops below 13.5 nm (≈ 92 eV). So the
MoS2 numbers above are predictions, built from tabulated atomic data and an assumed density.

## Verification

- **Optical constants.** The studio's f1, f2 → δ, β agree with CXRO's own index-of-refraction calculator to ≤ 7e-4
  relative for Mo, Si, MoS2, Ru, B4C, C, MoSi2, SiO2 and S at 13.5 nm. They also reproduce the n values hard-coded in
  `src/euv_fdtd.jl` (Mo 0.9238 + 0.0064i, Si 0.9990 + 0.0018i).
- **Reflectance, three independent formulations.**
  - Parratt agrees with the transfer matrix to 1e-12 on 40 random rough stacks, both polarisations, both roughness
    models.
  - Parratt agrees with Abelès and with a separately written characteristic matrix to 1e-12.
  - The impedance recursion `tmm_gamma` of `src/euv_fdtd.jl` agrees with the studio's Parratt to 1e-15 on the final
    design.
- **Physics limits.**
  - The Fresnel single interface (s and p, 0–80°) is exact.
  - The Névot–Croce and Debye–Waller factors match their closed forms at 60°.
  - The σ → 0 limit is continuous, and the specular loss scales as σ².
  - Névot–Croce agrees with an **erf-graded interface sliced into 0.01 nm layers**, to |ΔR| ≤ 7e-5 for σ ≤ 0.4 nm.
  - R + T + ΣA = 1 to 1e-10, with A from the field integral.
  - |E_y| is continuous across interfaces.
  - The Bragg peak matches the refraction-corrected Bragg law to 2e-4 for a weak, lossless stack, including the
    second-order peak.
  - R(N = 500) equals the Bloch-eigenvector R∞ to 1e-9.
- **Full-wave FDTD.** The job `euv_ml_fdtd` runs the CW complex-field compact-4 FDTD of `src/euv_fdtd.jl` with every one
  of the 81 layers gridded. The layers are not aligned to the grid; laminate sub-cell smoothing is used. The substrate
  is semi-infinite, and s and p run in one batch. The run is on the final ideal Mo/Si design. The numbers are in the
  table below; the run is replayed by `gui/test/t_euv.jl` (full tier).

| grid h | cells in z | periods to converge | R_s FDTD | R_p FDTD | ΔR_s | ΔR_p | max \|Δr\| | wall (1 thread) |
|---|---|---|---|---|---|---|---|---|
| 0.50 nm | 613 | 377 | 73.885 % | 73.094 % | −0.329 % | −0.339 % | 4.96e-3 | 612 s |
| 0.25 nm | 1174 | 380 | 74.143 % | 73.358 % | −0.072 % | −0.074 % | 1.03e-3 | 1849 s |
| TMM (exact) | | | 74.215 % | 73.432 % | | | | |

  The FDTD converges to the TMM/Parratt value at the observed order 2.26, which is O(h²) and limited by the interfaces,
  as `scripts/61_euv_fdtd.jl` found for masks. Richardson extrapolation of the two grids leaves |Δr| = 2.8e-4. So the
  ideal-design reflectance (74.21 % s / 73.43 % p at 6°) is confirmed by a fully independent full-wave solve to 0.07 %
  absolute at h = 0.25 nm. The full test tier reruns h = 0.5 nm through the job pipeline, and the table is pinned in
  `gui/test/golden/euv_fdtd_validation.json`.

## Limitations and next steps

- The optical constants are tabulated atomic data. For MoS2 films, measure the density and stoichiometry (XRR, RBS) and
  the EUV optical constants (reflectometry at a synchrotron) before trusting differences below about 1 %.
- The roughness model is specular only. Diffuse scattering, and correlated versus uncorrelated roughness, need a DWBA
  model.
- The MoS2 barrier result is purely optical. Whether S–Si chemistry, MoS2 crystallinity in 0.3 nm films and thermal
  stability work out cannot be decided here.
- The FDTD check is for sharp interfaces only.
- The mask-level effects of a MoS2-based blank (shadowing, phase) can be studied with the full `src/euv_fdtd.jl` mask
  solver (`scripts/61_euv_fdtd.jl`). This page treats the blank only.

## References

- B. L. Henke, E. M. Gullikson, J. C. Davis, "X-ray interactions: photoabsorption, scattering, transmission, and
  reflection at E = 50–30000 eV, Z = 1–92", At. Data Nucl. Data Tables 54, 181 (1993). Tables from CXRO,
  https://henke.lbl.gov/optical_constants/ (downloaded 2026-12-18; see `gui/data/euv/README.md`).
- L. G. Parratt, "Surface studies of solids by total reflection of X-rays", Phys. Rev. 95, 359 (1954).
- L. Névot, P. Croce, "Caractérisation des surfaces par réflexion rasante de rayons X", Rev. Phys. Appl. 15, 761
  (1980).
- B. Vidal, P. Vincent, "Metallic multilayers for x rays using classical thin-film theory", Appl. Opt. 23, 1794 (1984).
- S. Bajt, J. B. Alameda, T. W. Barbee Jr., W. M. Clift, J. A. Folta, B. Kaufmann, E. A. Spiller, "Improved
  reflectance and stability of Mo/Si multilayers", Proc. SPIE 4506 (2001): 70 % at 13.5 nm with B4C barriers of
  0.4 / 0.25 nm.
- S. Braun et al., Proc. SPIE (2002): Mo/Si 68.7 % → Mo/B4C/Si/C 69.9 % near 13.5 nm.
- E. Louis, A. E. Yakshin, T. Tsarfati, F. Bijkerk, "Nanometer interface and materials control for multilayer
  EUV-optical applications", Prog. Surf. Sci. 86, 255 (2011).
- E. Spiller, *Soft X-Ray Optics*, SPIE Press (1994): Bragg law with refraction, standing waves in multilayers.
