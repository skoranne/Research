# Metalens: a nonlinear (SHG) LiNbO3 metalens and a linear one

## Goal and specification

Two cylindrical (1D) metalenses made of X-cut LiNbO3 ridges on SiO2, both with aperture D = 20 µm and focal
length f = 10 µm (NA ≈ 0.71). The light comes in from the substrate and is focused into air.

| | Lens A: nonlinear (SH) lens | Lens B: linear (FF) lens |
|---|---|---|
| Pump | 1.55 µm, y-polarised (along the ridges and the LN c-axis) | 1.55 µm, y-polarised |
| Focused light | the second harmonic, 0.775 µm, generated in the ridges | the fundamental, 1.55 µm |
| Targets | focus at f within 2 %, FWHM at the diffraction limit 0.886 λ/(2 NA), focusing efficiency > 50 % | the same |

Lens A is a *nonlinear metalens*. Every ridge generates SH with a phase that depends on its width, so a suitable
width pattern gives the SH a hyperbolic wavefront and the SH comes out already focused. Lens B is an ordinary
(linear) metalens made of the same material.

## Physics and approximations

- **Meta-atom library.** Each meta-atom is one ridge of width w in an infinite periodic array of pitch P and height H
  (the *local periodic approximation*). The studio solves it with in-process RCWA at normal incidence from the
  substrate. For the FF lens the library holds the zeroth-order transmission t(w). For the SH lens it holds the SH
  amplitude C(w) radiated into air by the χ2 polarisation P(2ω) = ε0 χ:EE, computed by reciprocity (the same route
  that agrees with the 1D χ2 FDTD to 0.1–0.6 %). The phase of C(w) is the phase the ridge gives the SH.
- **Layout.** At each meta-atom position x the page picks the width whose phase best matches the hyperbolic target
  φ(x) = 2π/λ (f − √(x² + f²)), with λ = 0.775 µm for the SH lens and 1.55 µm for the FF lens.
- **Focus.** The exit-plane field (the library value of each cell, zero outside the aperture) is propagated with the
  1D angular spectrum. The page reports the focal distance (the axial maximum, on a grid of 0.09 µm), the FWHM of the
  focal line, the diffraction limit 0.886 λ/(2 NA) of a cylindrical lens, and the focusing efficiency (power within
  ±1.5 FWHM divided by the power that leaves the aperture).
- **What is not modelled.** The prediction ignores coupling between neighbouring ridges of different width, and the
  lens is 1D (a line focus). The full-wave check below is the 2D FDTD of the real ridge array. That check is
  *linear*: for the SH lens it propagates a 0.775 µm wave through the ridges and so tests the focusing of the SH
  wavefront, not the χ2 generation itself. The absolute SH power is set by the library amplitude |C| and is very
  small (see *Limitations*).

## Step by step in the studio

1. **Load the starting structure.** Press *Load and open Metalens* on the card below. The card is the Structure
   page's preset *SH metalens (LN pillars, D=20, f=10)* with the lens settings of lens A filled in (pitch 0.4 µm,
   height 0.8 µm, ridges, SH). The [Metalens](#/metalens) page opens and starts **Design lens** by itself.

   ```studio-structure metalens
   {"schema": "metafd-structure/1", "name": "LN SH metalens (guide, lens A)",
    "source": {"lambda_um": 1.55, "pol": "y", "theta_deg": 0, "phi_deg": 0, "side": "top", "intensity_W_cm2": 1e6, "kind": "cw"},
    "superstrate": "air", "substrate": "SiO2",
    "layers": [{"name": "LN film", "material": "LiNbO3", "thickness_um": 0.8, "patterned": true, "nonlinear": true}],
    "pattern": {"type": "metalens", "period_um": [0.4, 0.4], "etch_um": 0.8, "fill": 0.7, "alpha": 0.15, "shape": "square", "w_um": 0.25, "d_um": 0.25, "rot_deg": 0,
                "lens": {"D_um": 20, "f_um": 10, "widths_um": [], "harmonic": "SH", "P_um": 0.4, "H_um": 0.8, "geometry": "ridges", "material": "LiNbO3"}},
    "sheets": [], "crystal": {"c_axis": "y", "d33_pm_V": 25.2, "d31_pm_V": 4.4, "d22_pm_V": 2.1}, "loss_Q": null}
   ```

2. **First try: the preset height.** To see why the height matters, set *height H* = 0.6 µm (the preset value) and
   press **Design lens**. The cards show *SH phase coverage* **1.61 π** and *phase error* **0.623 rad** rms. The
   ridges cannot reach every phase. The lens still focuses (focal distance 10.15 µm, +1.45 %; FWHM 0.484 µm), but the
   coverage is short of 2π.
3. **Raise the height to 0.8 µm** (*height H* = 0.8) and press **Design lens** again. Now the SH phase coverage is
   **2.14 π** and the rms phase error **0.249 rad**. The *Phase library* plot shows arg C(w) (red) rising through
   more than 2π across the width range, while arg t at the FF (blue) covers only 1.03 π. This is a property of the
   nonlinear lens: the SH sees twice the optical thickness.

   ![Metalens page, lens A: SH phase library (top), layout and achieved phase (middle), and the focal map (bottom)](img/02_metalens_sh.png)

4. **Read the focus.** Lens A gives:

   | quantity | value |
   |---|---|
   | meta-atoms | 50 ridges, pitch 0.4 µm, 18 distinct widths from 0.086 to 0.376 µm |
   | focal distance | **9.964 µm** (design 10 µm, −0.36 %) |
   | FWHM | **0.461 µm**; diffraction limit 0.486 µm (ratio 0.950) |
   | NA | 0.707 |
   | focusing efficiency | **66.3 %** of the power leaving the aperture |

   The FWHM is slightly *below* the diffraction limit. This is normal for a hard-edged aperture: power moves into
   side lobes, which the efficiency figure counts as lost.
5. **Store the lens.** Press **Apply to structure**. The 50 widths are written into `pattern.lens.widths_um` of the
   shared structure, which the full-wave job reads.
6. **Verify full-wave.** Press **Verify full-wave (job)**. The page starts the `metafd_lens2d` job and opens the
   [Jobs](#/jobs) page. For this lens the grid is 1560 × 1056 cells at 60 px/µm (1.6 Mcells). For this guide it
   ran on the local CPU (*node: local*; a Mac has no CUDA GPU): 22 minutes (1340 s for a bare-substrate reference run
   and the lens run of 4098 steps) on a heavily loaded laptop. A run on spark's GPU was not timed for this guide. The job log ends with
   `focal 9.833 µm (design 10.0), FWHM 0.464 µm (DL 0.486), efficiency 52.6 %, T 82.6 %`.
7. **Lens B (linear FF lens).** On the Metalens page set *phase imposed on* = *FF (linear lens)*, *pitch P* = 0.6 µm
   and *height H* = 1.5 µm, or press *Load and open Metalens* on the card below, which carries these settings. Press
   **Design lens**, then **Apply to structure** and **Verify full-wave (job)**. With a 0.6 µm pitch, D = 20 µm holds
   33 ridges, so the actual aperture is 19.8 µm.

   ```studio-structure metalens
   {"schema": "metafd-structure/1", "name": "LN FF metalens (guide, lens B)",
    "source": {"lambda_um": 1.55, "pol": "y", "theta_deg": 0, "phi_deg": 0, "side": "top", "intensity_W_cm2": 1e6, "kind": "cw"},
    "superstrate": "air", "substrate": "SiO2",
    "layers": [{"name": "LN film", "material": "LiNbO3", "thickness_um": 1.5, "patterned": true, "nonlinear": true}],
    "pattern": {"type": "metalens", "period_um": [0.6, 0.6], "etch_um": 1.5, "fill": 0.7, "alpha": 0.15, "shape": "square", "w_um": 0.25, "d_um": 0.25, "rot_deg": 0,
                "lens": {"D_um": 20, "f_um": 10, "widths_um": [], "harmonic": "FF", "P_um": 0.6, "H_um": 1.5, "geometry": "ridges", "material": "LiNbO3"}},
    "sheets": [], "crystal": {"c_axis": "y", "d33_pm_V": 25.2, "d31_pm_V": 4.4, "d22_pm_V": 2.1}, "loss_Q": null}
   ```

   ![Metalens page, lens B: FF phase library and focus](img/02_metalens_ff.png)

## Design table

| | Lens A (SH, 0.775 µm) | Lens B (FF, 1.55 µm) |
|---|---|---|
| pitch P, height H | 0.4 µm, 0.8 µm | 0.6 µm, 1.5 µm |
| ridges, aperture | 50, 20.0 µm | 33, 19.8 µm |
| width range used | 0.086–0.376 µm (narrowest gap 24 nm) | 0.049–0.564 µm (narrowest gap 36 nm) |
| phase coverage of the library | 2.14 π (SH) | 1.90 π (FF) |
| rms phase error | 0.249 rad | 0.087 rad |
| NA | 0.707 | 0.704 |
| predicted focal distance | 9.964 µm (−0.36 %) | 9.874 µm (−1.26 %) |
| predicted FWHM / diffraction limit | 0.461 / 0.486 µm (0.950) | 0.927 / 0.976 µm (0.950) |
| predicted focusing efficiency (of exit power) | 66.3 % | 77.3 % |

## Verification: full-wave 2D FDTD

The `metafd_lens2d` job is MetaFD's 2D compact 4th-order FDTD (Float64, 60 px/µm, about 78 cells per SH
wavelength in air) of the whole ridge array on SiO2, lit from the substrate by an aperture-limited CW wave. It
includes the coupling between neighbouring ridges that the prediction ignores.

| | lens A predicted (LPA + angular spectrum) | lens A full-wave FDTD |
|---|---|---|
| focal distance | 9.964 µm (−0.36 %) | **9.833 µm (−1.67 %)** |
| FWHM / diffraction limit 0.486 µm | 0.461 µm (0.950) | **0.464 µm (0.955)** |
| focusing efficiency | 66.3 % of the exit power | **52.6 % of the incident power**; T = 82.6 % |

Lens B, the same job at 1.55 µm (grid 1548 × 1098; 1266 s on the local CPU, 6118 steps in the lens run):

| | lens B predicted | lens B full-wave FDTD |
|---|---|---|
| focal distance | 9.874 µm (−1.26 %) | **9.300 µm (−7.0 %)** |
| FWHM / diffraction limit 0.976 µm | 0.927 µm (0.950) | **0.898 µm (0.921)** |
| focusing efficiency | 77.3 % of the exit power | **73.8 % of the incident power**; T = 90.0 % (82.0 % of the transmitted power) |

**Lens B does not meet the focal-distance specification in full wave.** It focuses 0.57 µm (7 %) short of the
design, although the prediction was within 2 %. Its spot is still at the diffraction limit and its efficiency is
high. The likely reason is the local periodic approximation: lens B uses 1.5 µm-tall ridges with gaps down to 36 nm
next to much narrower ridges, so a ridge's phase in the lens differs from its phase in the periodic library more
than for the 0.8 µm-tall ridges of lens A. The fix is a design step the studio does not automate: rescale the
design focal length (here about 10 × 10/9.3 ≈ 10.75 µm), or restrict the width range so neighbours are more alike,
and re-verify.

How to read the comparison:

- **Lens A: focus and spot size agree.** The FDTD focus is 0.13 µm (1.3 %) closer to the lens than predicted,
  within the 2 % target, and the focal spot is at the diffraction limit in both. Lens B misses the target (above). The shift is the expected LPA error: the
  narrow and wide ridges next to each other do not have exactly the phase of the periodic library.
- **The efficiencies are defined differently.** The page divides the power in ±1.5 FWHM by the power leaving the
  aperture; the FDTD job divides it by the incident power. Dividing the FDTD number by its transmission T gives
  52.6 / 0.826 = 63.7 % of the transmitted power, about 2.6 points below the 66.3 % prediction. This is an
  approximate comparison (the FDTD's transmitted power also includes light outside the aperture region).
- **Only a proxy of the SH wavefront is checked.** The job runs a *linear* 0.775 µm wave through the ridges, so the
  phase it tests is the transmission phase arg t(w) at 0.775 µm, not the SH generation phase arg C(w) the layout
  was built from. The two are close but not equal: over the 50 selected ridges they differ by 0.199 rad rms (0.381
  rad at worst) after removing a constant. (To see this, set the Structure page's λ to 0.775 µm and design an *FF*
  lens with the same P and H: its library covers 2.10 π, against 2.14 π for arg C.) So the FDTD confirms the ridge
  array focuses 0.775 µm light at the designed f, and the LPA error of that focusing; the χ2 generation itself and
  its phase are checked only at the level of the periodic library (see *Limitations*).

## Limitations and next steps

- **Fabrication.** The layouts use the full width range the library samples (6 % to 94 % of the pitch). The
  narrowest gaps, 24 nm (lens A) and 36 nm (lens B), and the 1.5 µm-tall ridges of lens B (aspect ratio about 30 in
  the narrowest gap) are beyond routine LN etching. A real design would limit the widths, for example by lowering
  *widths sampled* range in a modified library or by choosing a larger pitch, and would accept a larger phase error.
- **SH power.** The SH lens shapes the wavefront, not the conversion efficiency. The library's SH efficiency of the
  selected ridges (field `eta0_cm2_W` of the design response) is 2.4 × 10⁻¹⁵ to 5.9 × 10⁻¹⁵ cm²/W (SH into air, zeroth order), of the same order
  as an unpatterned film. At 1 GW/cm² that is a conversion of a few 10⁻⁶. A resonant meta-atom (chapter 5) is
  needed for useful SH power.
- **Local periodic approximation.** Neighbouring ridges of different widths couple. The FDTD check includes this
  coupling: it moves the focus by 1.3 % for lens A and by 7 % for lens B, so the angular-spectrum prediction alone is
  not enough for tall, densely packed ridges.
- **1D lens.** Both lenses are cylindrical. *square pillars (2D)* on the Metalens page gives a 2D meta-atom library,
  but the angular-spectrum focus and the FDTD job remain 1D / 2D.
- **χ2 generation in the full-wave check.** The `metafd_lens2d` job is linear. A full nonlinear check of lens A
  would need the χ2 FDTD (`metafd_fdtd3d`) on the whole aperture, which is not a supported job today.

## References

- M. Khorasaninejad, W. T. Chen, R. C. Devlin, J. Oh, A. Y. Zhu, F. Capasso, "Metalenses at visible wavelengths:
  diffraction-limited focusing and subwavelength resolution imaging", *Science* 352, 1190 (2016).
- C. Schlickriede, N. Waterman, B. Reineke, P. Georgi, G. Li, S. Zhang, T. Zentgraf, "Imaging through nonlinear
  metalens using second harmonic generation", *Adv. Mater.* 30, 1703843 (2018).
- D. E. Zelmon, D. L. Small, D. Jundt, "Infrared corrected Sellmeier coefficients for congruently grown lithium
  niobate and 5 mol.% magnesium oxide–doped lithium niobate", *J. Opt. Soc. Am. B* 14, 3319 (1997) (LN index used by
  the studio).
- I. H. Malitson, "Interspecimen comparison of the refractive index of fused silica", *J. Opt. Soc. Am.* 55, 1205
  (1965) (SiO2 index).
- The studio's validated 2D metalens study (TiO2-like pillars, MetaFD FDTD against MEEP): `julia/MetaFD/results/metalens/summary.txt`.
