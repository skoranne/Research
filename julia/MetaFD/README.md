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
| `src/gallery.jl` | `KronosGallery` (add-on): studies of the Kronos gallery (kronosai.co/gallery) on the MetaFD solvers, each with the independent check the gallery study uses. So far the Bragg mirror: quarter-wave design, exact characteristic-matrix spectrum, 1D FDTD with cell-mean permittivity. |
| `src/vacuumqed.jl` | `VacuumQED`: planar Lifshitz/Green's-function engine at imaginary frequency. Isotropic and uniaxial layers (closed-form 4×4 Berreman modes), PEC/PMC, LiNbO3 (Zelmon UV + Barker–Loudon IR oscillators, passive; the old non-interlaced TO/LO product is kept as `LN_PH_LEGACY` / `phonons=:legacy`), Au, Si, SiO2. Vacuum-subtracted ⟨EE⟩, ⟨BB⟩, ⟨EB⟩, T_μν(z), Lifshitz pressure/energy/torque, Matsubara sums, `vacuum_invariants` audit gate, worldline QEI check. |
| `src/spdc.jl` | `SPDC`: anisotropic (diagonal ε) RCWA with internal fields (global-matrix solve, Li factorization from `rcwa.jl`), χ2 overlap of pump and reverse fields, absolute pair-rate density (pairs/s/sr/nm/mW), closed-form TE film overlap. |
| `src/vacuumcell.jl` | `VacuumCell` (add-on, ported from DMRG `hadamard-lifshitz` 9b3bdbe `src/casimir/`, converted to µm / `HBARC_J_UM4`): periodic RCWA unit-cell Green's function (Li inverse rule) with partition-of-unity Bloch integration for cell-averaged ρ̄(z), P̄(z); Hadamard point-split; isotropic/uniaxial/biaxial/rotated ε tensors; TGTG log-det energy with analytic pressure and torque; `check_material` (Kramers–Kronig on the imaginary axis and passivity). Use as `const VC = VacuumCell`. |
| `src/hetero_pic.jl` | `HeteroPIC` (add-on): heterogeneous-PIC toolkit for a SiN + TFLN + III-V platform. Sellmeier/Drude data (LN, SiO2, SiN, Si, InGaAs, Au from `gold.jl`), 1D slab and complex transfer-matrix modes, 2D semi-vectorial quasi-TE FD mode solver (shift-invert), anisotropic Laplace electrostatics (C, n_RF, Z0), EO overlap Γ and Vπ·L, MZI/extinction, travelling-wave EO response, side-view SiN→LN taper (lateral EIM, EME, compact-4 / Yee FDTD via `FDTD2D`, Landau–Zener), Gaussian fiber overlaps (Marcuse), waveguide SHG/cascade and Kerr/TPA/FCA CMT, plane-wave χ2 CMT with the non-SVEA term, 1D Pockels arm phase in `NLMaxwell1D`. |
| `src/ocs_design.jl`, `src/palomar_llm_sim.jl`, `src/tpu_bf16_ocs.jl` | `OCSDesign`, `PalomarLLMSim` & `TPUBF16OCS` (add-ons): BF16 optical-circuit-switch artifacts (JSON/XLS/GDSII/ECC trace), 400G-FR4 CWDM4 PAM4 (KP4-FEC) optical link budgets, live 91-engine `PG(2,9)` LLM pool & 136×136 Palomar collectives, and 112,560-gate exact pure-Julia 4×4 BF16 systolic Transformer Attention over Palomar OCS. |
| `src/cvqpu.jl` | `CVQPU` (add-on on `vacuumqed.jl`, `spdc.jl`, `pgocs.jl`, `ocs_cad.jl`): designer for a squeezed-light processor on a projective plane, JSON specification in, JSON design out. Vacuum stress in a cavity (Brown–Maclay image sum) and near a dielectric (Helfer–Lang); below-threshold OPO in a poled LiNbO3 waveguide cavity at any finesse; Gaussian states (vacuum covariance = identity); the orthogonal matrix (N − cJ)/√q of the plane as a rectangular mesh of 2 × 2 cells; source optimiser, homodyne programs, loss budget, verdict. Gaussian only: classically simulable. |
| `src/images.jl` | `Images` (add-on, no dependencies): vacuum stress tensor, free energy, ⟨E²⟩ and ⟨B²⟩ between perfect plates at any temperature by the image sum of Brown and Maclay (1969), dipole decay between plates, 1D Fabry–Perot by images; no allocation. |
| `src/pgcode.jl` | `PGCode` (add-on on `pgocs.jl`): CSS codes from PG(2,4) ([[22,2,6]]) and PG(2,2) (Steane), check circuits, circuit distance, table decoder, Pauli-frame error rates, and an in-place state vector (32 qubits in 34.4 GB on the GPU host). |
| `src/nanobeam.jl` | Nanobeam cavity on `fdtd3d.jl`: resonance, Q from the exact discrete energy, mode volume from the field and from the work of the source. |
| `src/tlsqpu.jl` | `TLSQPU` (add-on on `pgcode.jl`, `pgocs.jl`, `ocs_cad.jl`): erbium ions in LiNbO3 cavities linked by photons through the switch; every emitter number carries its source or is marked assumed. JSON in, JSON out. |
| `src/qpu22.jl` | `QPU22` (add-on, no solver): four dual-rail photon qubits in a 2 × 2 array on a planar chip with one column of five equal couplers for the three links; compiler from gates, states and measurement bases to phases, exact photon statistics (permanents) with unlike photons, loss and extra pairs, square graph state from the chain. Gates are post-selected. |
| `src/oneway.jl` | `OneWay` (add-on on `qpu22.jl`): photonic processor of many qubits run by measurements. Three tiles (announced three-photon states, links that may fail and are repeated, single-photon read), compiler from one-qubit gates and CZ, optional phase grid 2π/M that never rounds a nonzero phase to zero, simulation with the tile amplitudes of the FDTD runs (CPU loops, KernelAbstractions kernels on the GPU), photon bookkeeping. No error correction. |
| `src/qpuclock.jl`, `qpuclock_qasm.jl`, `qpuprograms.jl` | `QPUClock` (add-on on `oneway.jl`): the clocked controller. Runs a program with only the live lanes in memory, so hundreds of qubits are possible when few are entangled at a time; measurement in mid-program, `reset` and `if`. Every link try, phase setting, read and click becomes an event with its clock cycle, written as `.qpue` (binary) or TSV; `check_events` tests the timing, `replay` recomputes the readout from the events alone. The clock numbers are assumptions. Example algorithms with known answers. |
| `src/qpuqec.jl` | `QPUQEC` (add-on, no dependencies): CSS codes for a memory on the one-way processor under photon loss, with an exact erasure decoder: rotated surface, bivariate bicycle, codes of PG(2, 2^s) with a common qubit, and lifted Fano planes (generalized bicycle codes whose checks cover the plane's point-line graph). |
| `src/chip2d.jl` | 2D effective-index FDTD (on `fdtd2d_te.jl`, `pic2d.jl`) of a chip made of coupler columns and phase sections: complex amplitudes between all guides at several wavelengths from one pulse. `sep` and `margin` must be whole numbers of cells. |
| `src/chi2pairs.jl` | Pairs per mode from a χ2 guide, measured with a seeded nonlinear 1D FDTD run. |
| `src/pic_pdk.jl`, `src/fdtd_vv.jl` | Foundry JSON PDK (`pdk/*.json`) 3D trapezoidal FDE/FDTD/thermal bridge and 4th-order FDTD V&V suite (exact TMM, independent 2D sparse-LU FDFD, S-matrix reciprocity/passivity, 3D Gauss's law). |
| `phonon/` | LN phonon / thermal add-on (not part of the module). `LNPhonon.jl`: Christoffel with piezo stiffening, group velocities, Debye mode fractions, caustics, effective Cij fit, G4CMP config writer, Hankel multilayer heat conduction. `ph3/`: GB10-side phono3py / phono3py-gpu tools (`ph3tools.py` fc + κ with MACE-MP-0, `harmonic.py`, `make_nac.py`, `g4params.py` G4CMP isotope/decay constants, `collect.py`, run scripts). `g4cmp/`: Geant4/G4CMP LNOI phonon Monte Carlo (`lnoi_phonon.cc`, `CMakeLists.txt`, `run_mc.sh`, `CrystalMaps/{LiNbO3,SiO2_iso}`). |
| `legacy/*.jl` | Julia-1.x ports of the original scripts. The bugs fixed are listed in each file header. |
| `xpp/` | Corrected `kink_corrected.ode`; XPPAUT case files and their outputs. |
| `src/pic_cad.jl` | PIC component CAD (add-on on `pic2d.jl`): parametric layouts with mode source and port monitors, solved in the chip plane with the effective index of the silicon slab. Components: Y junction (13-width spline), 1 x 2 MMI (batch over box length), cosine-taper crossing, all-pass ring cold and heated, plus a steady heat-conduction solver (finite volumes, conjugate gradients) for the heater. These are the photonic studies of the Kronos gallery; `scripts/88_pic_cad.jl` runs them and compares with the published values. |
| `src/billiard.jl` | Hexagon (or any convex polygon) with a central disc as a ray billiard (add-on, ray side of `LaTeX/billiards_pic.tex`): exact collisions, Lyapunov exponent by the tangent map, orbits that miss the disc, bits and SP 800-22 tests, cycles in finite precision, prediction, metal-wall reflectance and cavity scales, equiprobable APSK. `../BilliardRef/` writes its reference from DynamicalBilliards.jl. |
| `src/billiard_wave.jl` | Light in the same cavity (add-on, include after `billiard.jl`): FDTD with walls that cut the grid, copper as surface impedance, matched ports, Kerr term, gain with saturation; exact levels, spacing statistics, ray bundles; five SP 800-90B estimators and the entropy left when the field is known. |
| `src/billiard_nist.jl` | The rest of NIST SP 800-22 (with `billiard.jl` all 15 tests, 188 p-values), checked on NIST's values for e and pi. |
| `src/billiard_pic.jl` | The chip around that cavity (add-on, include after `pic2d.jl`, `pic_trans.jl`, `billiard.jl`, `billiard_wave.jl`): splitters and 90-degree hybrid by mode propagation and by a fast fourth-order scalar FDTD, bends, crossings, receiver noise, min-entropy given the classical noise, copies of the cavity with displaced walls, III-V gain layer, health-test limits. Layout: `billiard_pic/`. |
| `src/billiard_lock.jl` | Laser lock and key reading of that chip (add-on, include after `billiard_pic.jl`): heater that holds the cavity at 130 C, reference ring and its error signal, change of the matrix by an uneven index (reciprocity), helper data on a grid with the min-entropy left, integer model of the lock loop in `billiard_pic/rtl/bk_lock.v`. |
| `src/billiard_quad.jl` | Four cavities behind one laser and ten receivers (add-on, include after `billiard_lock.jl`): seven phase settings that cancel the light of the other cavities, calibration of the heaters, phase fit from any starting point, heat in the silicon, key bits with shared shape errors, tables of the control chip in `billiard_pic/rtl`. |
| `src/billiard_pic3d.jl` | The same parts in three dimensions (add-on, include after `billiard_pic.jl`): full-vector fourth-order FDTD on CPU or GPU with averaged core edges, mirror plane at mid-film, vector modes on the grid, Drude copper; `bp3_wall_exact` matches the waves of the film stack to a copper wall at any angle. Checked against MEEP (`meep/billiard3d_meep.py`). |
| `meep/` | Independent MEEP 1.36 references for the unit cell, the lens, the Au rod and the gallery Bragg mirror (`bragg_meep.py`); `box_meep.py` measures MEEP's time-stepping rate on a periodic box. |
| `khronos/`, `palace/` | Independent Khronos.jl (FDTD) and PALACE (frequency-domain FEM) runs of the gallery Bragg mirror (script, spectra as CSV, and a feature inventory `FEATURES.md` of each solver as installed). |

`nlse.jl`, `gold.jl`, `fdtd2d_te.jl`, `fdtd3d.jl`, `subgrid1d.jl`, `vacuumqed.jl`, `spdc.jl`, `vacuumcell.jl`, `gallery.jl`, `pic_cad.jl`, `hetero_pic.jl`, `ocs_design.jl`, `pic_pdk.jl`, `fdtd_vv.jl`, `palomar_llm_sim.jl`, and `tpu_bf16_ocs.jl` are add-on files. A script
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
- `88_pic_cad <section> [h ...]` (PIC component CAD on the gallery's photonic studies: `yjunction`, `mmi`, `crossing`, `ring`, `summary`; writes `results/pic_cad/`)
- `85_kronos_gallery <section>` (Kronos gallery studies: `bragg`; writes `results/gallery/`; `meep/bragg_meep.py` is the independent MEEP run)
- `80_vacuum_spdc <section>` (vacuum QED claim tests and SPDC; sections in the script header; writes `results/vacuumqed/`, `results/spdc/`)
- `82_ln_phonon <section>` (LN phonons, κ, G4CMP parameters, MC post-processing, thermo-optic limits: `elastic ir kappa g4cmp thermal mc export summary`; heavy parts run on the GB10 via `phonon/ph3` and `phonon/g4cmp`; `82b_ln_thermo_rcwa` gives dλr/dn by RCWA; writes `results/ln_phonon/`)
- `81_ln_design <section>` (X-cut LNOI SHG/SPDC design: `shg_valid shg_design shg_fdtd spdc_map spdc_pyramid spdc_pillars joint tolerance audit summary`; writes `results/ln_design/`)
- `88_skywater_tfln <section>` (SkyWater SP90-class SiN + TFLN + III-V + SP-PKG analysis: `modes eo rf mzi transition lateral fiber nonlinear thermal iiiv summary all`; CPU, ~1.5 h for `all`, `transition` is the longest; writes `results/skywater_tfln/`)
- `92_ocs_capstone <section>` (C-band 1550 nm TFLN/SiN 2×2 OCS capstone + optical interference multiplier, corner/temp/LER FDTD sweep, SHG, GDSII/XLS/BF16 trace; writes `results/ocs/`)
- `95_cvqpu` (squeezed-light processor on the plane; example specification, design, figure and `summary.txt` in `results/cvqpu/`; `95_cvqpu.jl SPEC.json OUTDIR` designs another one)
- `96_billiard <section>` (Sinai-billiard random source, ray side: `horizon lyapunov uniform light memory precision predict sts apsk poster tex`; about 2 min in all; writes `results/billiard/` and the `LaTeX/billiards_*` inputs)
- `97_billiard_wave <section>` (the same source with waves: `exact raywave levels ports gain entropy kerr nist keyflip field tex`; run sections separately, `ports`, `raywave` and `kerr` take 5 to 15 min on a loaded machine; caches `results/billiard/cache_*.jld2` are not tracked; `tex` writes the `\bw...` numbers of the paper)
- `98_billiard_pic <section>` (the chip: `spec parts hybrid fine tolerance heater budget corners walls devices sense key lock layer rtl roms quad chip tex`, and `copies KIND FIRST LAST` for the 80 cavities behind `key`, `lockruns I` for the nine behind `lock`; `parts`, `hybrid`, `fine` and `devices` take 3 to 15 min, the others below 1; `walls` comes first, `budget` also needs the runs of `99_billiard_pic3d` and `billiard_pic/gen_billiard.py`, `corners` the cache of `97 ports`)
- `99_billiard_pic3d <section>` (the parts of the chip in three dimensions: `check wall bend crossing port split2 coupler split6 split10 hybrid`; GPU, 1 to 90 min per section on a shared GB10, under the GPU lock and `guard.sh 25`; `check` and `wall` also run on a CPU)
- `96_tls_qpu` (erbium-ion processor with error correction: sections `images`, `code`, `stats`, `design`, `figure` on the CPU, `cavity gpu`, `sv gpu` on the GPU host; `96_tls_qpu.jl SPEC.json OUT.json` is the design tool; results in `results/tls_qpu/`)
- `97_qpu22` (2 × 2 photonic processor; `couplers gpu`, `chip gates|cnot|cluster|grover gpu` on the GPU host, then `pairs`, `photons`, `figure` on any machine; results in `results/qpu22/`)
- `98_oneway` (programs in OpenQASM 2.0 on the one-way processor, checked against MINSPM's circuit simulator, `MINSPM_QCS` = path of its `qspm.jl`; `tiles gpu`, `design`, `qasm FILE`, `regress`, `fuzz`, `lanes N gpu`, `tex`; results in `results/oneway/`, paper `LaTeX/photonic_qpu.tex`)
- `99_qpuclock` (clocked one-way processor: `regress [NAME]` + `summary`, `algorithms`, `events FILE [M]`, `clock`, `tex`; MINSPM as above; results in `results/qpuclock/`; view the event files on the studio page "QPU timeline")
- `100_qpuqec` (codes under photon loss, `results/qpuqec/`), `101_pramatra` (behind `tools/pramatra.sh`), `102_pramatra_page` (web page)
- `120_gate1_*`–`125_*` (FD-SOI/GF Fotonix JSON PDKs, 5 scale-out gates, 4th-order FDTD V&V, Palomar OCS FDTD & live 91/136-engine LLM + 16-engine BF16 Attention verification)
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
  - D = 20 µm, f = 10 µm: focus at 9.93 µm, FWHM 0.367 µm, 74% focusing efficiency, 88% transmission (aperture-limited source; with the full-width source used by MEEP: 9.94 / 0.366, MEEP 9.976 / 0.348).
  - D = 60 µm, f = 30 µm: focus at 29.94 µm, FWHM 0.349 µm vs a diffraction limit of 0.376 µm, 74% focusing efficiency, 89% transmission.
  - The surrogate plus angular-spectrum prediction correlates 0.999 with the FDTD result.
- **Vacuum QED / SPDC (`80_vacuum_spdc`, verdict in `results/vacuumqed/verdict.txt`).**
  - Lifshitz engine reproduces Brown–Maclay to 7e-10, Boyer exactly, Lifshitz pressure from T_μν vs round-trip formula to 1e-15, Sopova–Ford sign change of ρ(a/2) at ω_p a ≈ 100.
  - T(k,k) ≥ 0, 3ρ ≥ P and ρ ≥ 0 outside a single half-space hold for all tested media (worst −9e-12, roundoff); ρ < 0 in PEC/high-ω_p gaps. Worldline QEI satisfied with ratio ≥ −7.6e-4.
  - SPDC rate matches the closed-form L² sinc² film result to 1e-10. The earlier separable estimate (~17× over the forward film) is superseded by the full 2D angular map in `results/ln_design/spdc_map.txt`: 3.6e3 pairs/s/mW (NA 0.3), 87× the forward film (peak spectral density ~1e5–1e8×, which is not the relevant number).
  - HADAMARD merge (`src/vacuumcell.jl`, from DMRG `hadamard-lifshitz` 9b3bdbe): every handoff number reproduced (η Au 0.436577/0.877758, Si 0.269823/0.303960, SiO2 0.046883/0.067615; Au-gap ρ(z) to ≤5e-5 vs VacuumQED; Si grating ρ̄ 90.43 J/m³, P̄ −3.352 Pa); point-split G−H → coincidence as O(τ²); X-cut LN torque with TO/LO phonons is 1.014× (100 nm) / 1.260× (1 µm) the handoff's 3-term-Sellmeier value. `check_material` flags non-interlaced TO/LO in VacuumQED's LN phonon model (≤2% effect on ε(iξ)).
- **LN phonons and thermal transport (`82_ln_phonon`, `results/ln_phonon/summary.txt`, chapter `LaTeX/ln_phonon.tex`).**
  - IR model: Barker–Loudon oscillators replace the non-interlaced TO/LO product (check_material now passes); torque changes ±0.5 %, pull-in pressures ≤ 2 %, critical gaps unchanged.
  - MACE-MP-0 + phono3py-gpu on the GB10: Si κ 42.6 W/mK (GPU = CPU to 5e-14; LBTE 3.0× faster on GPU, RTA no gain). Matbench subset (MgO, NaCl, LiF, KCl, GaAs) within 1–4 % of the MACE-MP-0 leaderboard values.
  - LiNbO3 (WTE, isotopes, 12³): κ_a 2.83, κ_c 3.64 W/mK at 300 K (exp. ≈ 4, ≈ 5), coherence 15 % → 35 % (300 → 600 K); TO modes 8–12 % soft.
  - G4CMP LN lattice (`phonon/g4cmp/CrystalMaps/LiNbO3/config.txt`): A = 3.2e-43 s³, B = 2.5e-54 s⁴, decayTT 0.83 (Si check: A ×1.3, B ×3 vs Tamura after velocity correction).
  - G4CMP MC of the LNOI chip: ~2 % of pump-deposited phonon energy reaches five 10 µm NbN pads; 1.3 % at 20 µm, 3e-4 at 200 µm; arrivals 16–450 ns; > 96 % above 2Δ.
  - Thermo-optic: dλr/dT = 0.028 nm/K at 300 K → one linewidth at ΔT = 24 K (Q 2260) / 9.8 K (Q 5650); with A = 1e-3 and w = 30 µm, P_max ≈ 37 W / 15 W CW at 300 K.
- **SkyWater SP90-class SiN + TFLN + III-V + SP-PKG (`88_skywater_tfln`, `src/hetero_pic.jl`, `results/skywater_tfln/summary.txt`).** SkyWater publishes no SP90 device numbers (only: 200 mm SiN, 400–2000+ nm, SP-NLO TFLN, SP-LAS III-V, SP-PKG tapered fiber with '< 0.5 dB'); all device numbers are for an assumed geometry (X-cut LN 600/300 nm rib 1.2 µm, Au, SiN 400 nm).
  - TFLN arm n_eff 1.8882 (±7e-5), Γ = 0.50 at g = 5 µm; push-pull Vπ·L 1.26 / 2.24 / 3.77 V·cm at g = 3 / 5 / 8 µm (re-solve; the Γ formula is 14 % higher because it uses n_e, not n_eff); Au loss 0.60 dB/cm at g = 3, negligible at g ≥ 5. Quasi-static n_RF 1.94, Z0 51 Ω → 1-cm EO f3dB ≈ 38 GHz (walk-off) / 29 GHz (+0.5 dB/cm/√GHz), an estimate.
  - MZI: crosstalk 4δ² (−28 dB at δ = 0.02); 5 nm arm-width mismatch gives 6.8π static phase per cm, so bias control is needed. 1D Pockels phase: compact-4 7e-4, Yee 2e-2 (ppw 15).
  - SiN→TFLN dual taper: compact-4 FDTD, EME and Landau–Zener agree to ≤ 1e-3 for L ≥ 20 µm (η 0.9775 at 20 µm, 0.9995 at 40 µm); Yee needs h = 0.02 to approach compact-4 at h = 0.04. Tolerances at L = 40: bond gap 0.2 µm → 0.975, lateral offset 0.4 / 0.6 µm → 0.977 / 0.835 (3D cross-section LZ).
  - Fiber: a confined 0.4-µm SiN tip reaches 3.1 dB to SMF-28 at best (7.9 dB at 1260 nm), but 0.45 dB to a 3-µm-MFD tapered fiber (±0.70 µm for +1 dB), consistent with SkyWater's '< 0.5 dB'. 2D FDTD matches the overlap model to 0.5 %.
  - Nonlinear: un-poled SHG needs 544 W for −30 dB; cascaded χ2 (−0.81 /(W m), with a non-SVEA factor 1.052 the 1D FDTD confirms to 4e-4) nearly cancels LN Kerr (+0.94), so P(0.1 rad) = 76 W per cm, fragile (each alone ~11–12 W). SiN Kerr: 9.7 W·cm for 0.1 rad. Si (reference only, not SP90): 0.1 dB TPA+FCA loss at 96 mW over 1 mm.
  - Thermal: dn_eff/dT 3.4e-5 /K, so 0.07 K arm imbalance = 0.1 rad at 1 cm. InGaAs PD on SiN: 90 % absorption in 49–160 µm for spacers of 0.05–0.2 µm. DC drift and photorefraction are literature notes only.
- **LN nonlinear-optics design (`81_ln_design`, `results/ln_design/`, write-up `LaTeX/ln_nonlinear_design.tex`).**
  - SHG reciprocity formula vs 1D χ2 FDTD: ratios 0.994–1.007. 2D compact4 χ2 FDTD on the suspended quasi-BIC twin (Q 452): peak η/I 7.551e-11 vs RCWA 7.560e-11 (0.999), λr +1.26 nm, Q 479.
  - SHG: dimer quasi-BIC (t = 0.3, full etch, f = 0.7). Lossless η/I ∝ Q² up to 2e-7 cm²/W. With a Q_loss = 2e3 cap the optimum is critical coupling, α = 0.15 (Q_rad 2260): 1.1e-10 cm²/W, 2.4e5× the same-thickness film.
  - SPDC: α = 0.1 quasi-BIC gives 3.6e3 pairs/s/mW into air (NA 0.3; 50% within NA 0.025), 87× the forward film. Mie pillars (Λ up to 1.4 µm) are ≤1.4× the forward film. A Santiago-Cruz-type pillar on a 0.1 µm residual layer gives 87× the backward film over the 50 nm band (paper: 77×), 39× the forward film. That pyramid scan was truncated at 7/18 shapes.
  - Exact SHG↔SPDC reciprocity per polarisation channel: K = c·1e-16/λF⁴ (K_yy/K_th = 1.000000).
  - Audit: all optical models pass `check_material`; ρ̄(100 nm) above the metasurface is 0.69 J/m³. Suspended grating bars over Si have pull-in spans L_c = 136 µm at g ≈ 70 nm and 279 µm at 140 nm.
