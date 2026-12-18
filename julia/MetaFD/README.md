# MetaFD: compact 4th-order nonlinear dispersive Maxwell solvers on the GPU

MetaFD is a Julia 1.13 package built on CUDA.jl and KernelAbstractions. It is the redo of the
MS-thesis codes in `Research/Simulation` and of the papers `LaTeX/skoranne_nl_wave.tex` and
`LaTeX/skoranne_homogenization.tex`. The originals are left untouched.

The paper that comes with it is `LaTeX/compact4_nonlinear_maxwell.tex`. It contains the full
derivations, the energy proofs and all results tables.

## Layout
| file | content |
|---|---|
| `src/kink.jl` | Travelling-wave (kink) ODE in three forms: the original `.ode`, the paper's printed form, and the corrected form. It also gives equilibria and the closed forms for BP and LP. |
| `src/compact.jl` | Staggered operators `yee2`, `exp4`, `compact4` (α=1/22, a=12/11) and `compact6`; collocated Padé operators; modified wavenumber; stability factor ρ. Also the Thomas solver, made cyclic with Sherman–Morrison. |
| `src/materials.jl` | Lorentz, Drude, critical-point and Debye ADE poles; χ2 and χ3. SI units in `Units`. Laser lines (`LASERS`) and `LaserSource` (Gaussian, sech² or ramped CW, GW/cm² calibrated). LiNbO3 from the Zelmon Sellmeier (ne/no), with d33 and n2. |
| `src/nlmaxwell1d.jl` | 1D reference scheme: leapfrog, Crank–Nicolson ADEs, Newton constitutive solve, and an energy-conserving discrete-gradient Kerr law. Includes the discrete energy, CPML and soft sources. |
| `src/fdtd2d.jl` | 2D TM_z GPU FDTD. Compact operators use per-line tridiagonal kernels, with CPML, batched cells and Yoshida-4/6 composition. |
| `src/unitcell.jl`, `src/metalens.jl` | Batched pillar unit cells and the slab TMM; full metalens FDTD with focal metrics and the angular spectrum. |
| `src/fdtd2d_te.jl`, `src/gold.jl` | TE_z dispersive GPU FDTD with a scattered-field formulation and flux boxes. Interface laws: staircase, volume, series and Kottke. Au as Drude + 2 critical points fitted to Rakić; cylinder Mie series. |
| `src/fdtd3d.jl` | 3D GPU compact4 FDTD with ADEs, the LiNbO3 χ2 tensor (3m) and the vector energy-Kerr law. |
| `src/nlse.jl` | GPU split-step NLSE (SSFM and RK4IP via CUFFT), with GVD from the full Sellmeier, self-steepening and Raman. Coupled SHG equations with QPM. |
| `src/subgrid1d.jl` | 1D energy-conserving space–time subgridding (SBP-SAT), refinement ratio 2–4. |
| `legacy/*.jl` | Julia-1.x ports of the original scripts. The bugs fixed are listed in each file header. |
| `xpp/` | Corrected `kink_corrected.ode`; XPPAUT case files and their outputs. |
| `meep/` | Independent MEEP 1.36 references for the unit cell, the lens and the Au rod. |

`nlse.jl`, `gold.jl`, `fdtd2d_te.jl`, `fdtd3d.jl` and `subgrid1d.jl` are add-on files. A script
does `using MetaFD` and then `include`s them, the same way the scripts in `scripts/` do.

## Running
```
cd julia/MetaFD
julia --project=. -e 'using Pkg; Pkg.instantiate()'
./scripts/guard.sh 25 julia --project=. scripts/NN_name.jl   # guard: kill own process group if MemAvailable < 25 GB
```
Scripts, in order:
- `00_derivation` (Symbolics)
- `00b_kink_pde_check`
- `01_kink_ode` (BifurcationKit and XPPAUT comparison)
- `02_convergence`
- `03_unitcell_validation`
- `04_library_sweep res ntrain ntest`
- `05_surrogate`
- `06_metalens`
- `07_nonlinear_1d`
- `20_nlse cpu|gpu`
- `30_gold <stage>`
- `40_fdtd3d <section>`
- `50_subgrid`
- `90_export_tex` (writes the pgfplots tables into `LaTeX/data/`)

Each script writes its output to `results/<topic>/summary.txt` plus PNGs.

XPPAUT runs from the container on 10.0.0.102:
`apptainer run xppauto.sif case.ode -silent -outfile out.dat`.

## Main findings (details in `results/*/summary.txt` and in the paper)
- **Derivation.**
  - The paper's dimensional kink equation is exact for one Lorentz pole.
  - The two-pole merge (ω0² = ωa² + ωb²) is wrong. The PDE check error is 154% and does not converge; the exact reduction is 4-D.
  - The printed rescaled equation has 3 coefficient errors, and `aut_optics.ode` has 3 more.
  - The corrected planar system has a first integral, I = D²W² − 2∫D N0, so its equilibria are centres or saddles only. The spirals and Hopf points reported before were numerical artefacts.
  - Corrected-model bifurcation points: BP v = 0.654654, LP v = 0.661783. XPPAUT and Julia agree to 1e-7.
  - With laser forcing, the PDE phase-velocity shift needs the integration constant C (⟨D⟩ = 0). The C = 0 orbit family overestimates it by about 1.6×.
- **Operator.**
  - At 10 points per wavelength the phase error is 4.6e-4 for compact4, 7.1e-4 for exp4 (same order, 1.55× larger) and 1.6e-2 for Yee (36× larger); `results/convergence/summary.txt` (b), checked in `test/t_compact.jl`.
  - Its stability factor is ρ = 1.2, so the CFL limit is 1/(√d ρ). Measured 3D CFL equals theory to 3e-7.
  - Measured orders are 4.00 in 1D, 2D and 3D (with Yoshida composition in time) and 2 with plain leapfrog.
- **Energy.**
  - With the discrete-gradient Kerr law the discrete energy is conserved to 3e-15 (1D) and 1.6e-13 (3D). The pointwise Kerr law drifts by 3.5e-5 and 5e-4.
  - With damping or Debye the energy decays monotonically.
- **Laser sources.** The legacy `fdtd.jl` source had no carrier, used dz = 1 mm for λ = 1.55 µm, and put the nonlinearity in the H update. It is replaced by SI laser lines with calibrated intensity. The forward field inside an LN slab follows the Fabry–Perot (Airy) value t·E0/(1 − r²e^{2iφ}): for the 24 µm slab that is within 0.04% of the target, for an anti-resonant 8 µm slab it is 0.881× the target (`test/t_nl1d.jl`).
- **Nonlinear optics.**
  - Harmonic power laws are 0.500, 0.984 and 1.480 (theory 0.5, 1, 1.5).
  - For LN 1064 → 532 nm: Lc = 3.409 µm. The Maker-fringe amplitude is 1.055× the analytic value. QPM growth is 1.008× (2/π)K.
  - In 3D, Lc matches the scheme's discrete dispersion to 0.02%.
- **NLSE.**
  - Soliton invariance 5e-11 (RK4IP). Convergence orders 2 and 4. Higher-order soliton recurrence 2e-9.
  - Results match tanh², sinc² and (2/π)².
  - FDTD and NLSE spectra agree within 1.3% once self-steepening is included.
  - GPU speed-up over the CPU is 16× (Float64) and 90× (Float32).
- **Au.**
  - The Drude + 2CP fit to Rakić has 0.4% rms error.
  - Against Mie, the TE rod with Kottke interfaces is within 0.9% at 0.5 nm. Against MEEP on the same grid the difference is ≤ 1.2%.
  - Volume weighting of the pole strengths creates spurious plasmon resonances.
- **Metalens.**
  - The GPU unit-cell library is 400 LHS + 100 Sobol geometries × 21 wavelengths.
  - The MLP surrogate's hold-out error is |Δt| = 0.027 mean and 0.023 rad in phase.
  - D = 20 µm, f = 10 µm: focus at 9.94 µm, FWHM 0.366 µm (MEEP: 9.976 and 0.348).
  - D = 60 µm, f = 30 µm: focus at 29.94 µm, FWHM 0.347 µm vs a diffraction limit of 0.376 µm, 74% focusing efficiency.
  - The surrogate plus angular-spectrum prediction correlates 0.999 with the FDTD result.
