# AWS Palace as installed: feature inventory

Installed build: `Git changeset ID: v0.14.0-272-g76aa1a55` (a development build 272 commits after the 0.14.0 tag,
printed in every `palace.log`), apptainer image `/scratch1/skoranne/OSS_EDA_TOOLS/PALACE_SIF/PALACE.sif`
on the x86 node `10.0.0.102` (reached by ssh from `spark-bc08`). Inventory taken 2026-12-21.

Evidence labels used below:

- **schema**: the key is in the JSON schema shipped inside the image (`/opt/palace/bin/schema/config/*.json`).
  The schema says the installed binary accepts the key; it does not prove that the feature gives correct results.
- **run**: exercised by a Palace run whose config, log and output I read on 2026-12-21: the three Bragg-mirror runs of
  `palace/bragg_palace.py` (driven, 71 frequencies, order 2, 4 MPI ranks, isotropic materials; results in
  `palace/bragg_palace_o2_h*.csv`) and an earlier run of `gui/jobs/run_palace.py`
  (`/scratch1/skoranne/metafd_gui_palace/devp2/` on 10.0.0.102: driven, 3 frequencies, order 2, 8 MPI ranks, one
  anisotropic layer).
- **ldd**: shared libraries linked by `/opt/palace/bin/palace-x86_64.bin` and `libpalace.so` in the image.
- **docs**: Palace documentation / changelog (the checkout on spark is v0.16.0-76, newer than the image, so a
  docs-only statement is not verified for this build).
- **not verified**: neither run nor found in the image.

## Problem types

| Feature | Status | Evidence |
|---|---|---|
| Driven (frequency domain), explicit frequency list or linear / log ranges | yes | run (71 explicit points, `Samples` type `Point`); schema `Problem.Type` enum, `Solver.Driven.Samples` types `Point`, `Linear`, `Log` (ranges not run) |
| Driven, adaptive fast sweep (PROM) | accepted | schema `Solver.Driven.AdaptiveTol`, `AdaptiveMaxSamples`; not run (the runners set `AdaptiveTol` 0) |
| Eigenmode | accepted | schema `Problem.Type` enum, `Solver.Eigenmode`; ldd: SLEPc 3.23, ARPACK; not run here |
| Electrostatic, Magnetostatic | accepted | schema `Problem.Type` enum, `Boundaries.Terminal`, `Boundaries.SurfaceCurrent`; not run here |
| Transient (time domain) | accepted | schema `Problem.Type` enum, `Solver.Transient` (`Type`, `Excitation`, `MaxTime`, `TimeStep`); ldd: SUNDIALS CVODE/ARKODE; not run here |
| Adaptive mesh refinement | accepted | schema `Model.Refinement` (`Tol`, `MaxIts`, `Nonconformal`, `UniformLevels`, boxes, spheres); not run here |

## Boundary conditions

| Feature | Status | Evidence |
|---|---|---|
| PEC, PMC | yes | run (PEC and PMC walls of the TEM cell); schema `Boundaries.PEC`, `Boundaries.PMC` |
| Lumped port (R, L, C or Rs, Ls, Cs; multi-element) | yes | run (two ports with `R`, matched to eta0/n; R + T = 1 to within 1e-7 over the 71 Bragg wavelengths in all three runs, with R = abs(S11)^2, T = abs(S21)^2 R2/R1); schema `Boundaries.LumpedPort` |
| Surface impedance | accepted | schema `Boundaries.Impedance` (`Rs`, `Ls`, `Cs`); not run here |
| Absorbing (first or second order farfield ABC; no PML) | accepted | schema `Boundaries.Absorbing.Order`; no PML key anywhere in the schema; not run here |
| Finite-conductivity wall | accepted | schema `Boundaries.Conductivity` (`Conductivity`, `Thickness`); not run here |
| Wave port (numeric 2D mode solve) | accepted | schema `Boundaries.WavePort` (`Mode`, `Offset`), `WavePortPEC`; not run here |
| Periodic and Floquet (phase-shifted) periodic | accepted | schema `Boundaries.Periodic.BoundaryPairs`, `FloquetWaveVector`; docs: added in 0.14.0; not run here (the repo's runs use a PMC/PEC symmetry cell instead) |
| Plane-wave / total-field scattered-field source | no | no such key in the schema; excitation is by ports or surface currents only |

## Materials

| Feature | Status | Evidence |
|---|---|---|
| Isotropic constant permittivity, permeability | yes | run; schema `Domains.Materials.Permittivity`, `Permeability` |
| Anisotropic (three principal values + `MaterialAxes`) | yes | run (LiNbO3 layer, `Permittivity` 3-vector with identity `MaterialAxes`); schema accepts a 3-vector and a 3x3 `MaterialAxes`; rotated axes not verified |
| Loss tangent, conductivity, London depth | accepted | schema `LossTan`, `Conductivity`, `LondonDepth`; the runs set `LossTan` 0.0 only, a nonzero value is not verified |
| Dispersive (Drude / Lorentz / Debye, tabulated eps of frequency) | no | no such key in the schema; docs: "linear, frequency independent constitutive laws" (the conductivity term sigma/(i omega) is the only frequency dependence) |
| Nonlinear (chi2, chi3, Kerr) | no | no such key in the schema; docs as above |

## Outputs

| Feature | Status | Evidence |
|---|---|---|
| S-parameters (`port-S.csv`, dB and degrees), port V and I (`port-V.csv`, `port-I.csv`) | yes | run |
| Domain energies, point probes, surface flux, interface dielectric loss | accepted | `domain-E.csv` written by the runs; schema `Domains.Postprocessing` (`Energy`, `Probe`), `Boundaries.Postprocessing` (`SurfaceFlux`, `Dielectric`); probes and fluxes not run here |
| Field output for ParaView / GLVis | accepted | schema `Problem.OutputFormats` (`Paraview`, `GridFunction`), `Solver.Driven.Save`, `SaveStep`; not run here |
| Far field | accepted | schema `Boundaries.Postprocessing.FarField` (`NSample`, `ThetaPhis`); docs: released in 0.15.0; not run here |

## Build, platform, interface

| Feature | Status | Evidence |
|---|---|---|
| GPU | not in this build | ldd: no CUDA / HIP / MAGMA library; the run logs print `Device configuration: omp,cpu` and `libCEED backend: /cpu/self/xsmm/blocked`. The schema still lists `Solver.Device` = `GPU` (docs: needs a build with `PALACE_WITH_CUDA` or `PALACE_WITH_HIP`) |
| Parallelism | MPI (MPICH) and OpenMP | run with `-np 4` and `-np 8`; the log prints "Running with N MPI processes, 1 OpenMP thread"; launcher options `-np`, `-nt`; more than one OpenMP thread not verified |
| Sparse direct / AMG solvers | MUMPS 5.7.3, SuperLU_DIST 9, STRUMPACK 8, HYPRE 2.33 | ldd; only MUMPS used in a run |
| Architecture | x86_64 only | the image holds `palace-x86_64.bin`; on spark (aarch64) there are sources only, no built executable |
| Mesh formats | Gmsh `.msh` 2.2 verified; Nastran `.nas`/`.bdf`, COMSOL `.mphtxt`/`.mphbin` and MFEM-supported formats per docs | run (msh 2.2 tetrahedra written by gmsh on spark); the others docs only, not verified. Palace has no mesher: the mesh comes from gmsh |
| Config dry run, schema validation | present | launcher option `--dry-run`; `/opt/palace/bin/validate-config` (needs Julia; not run) |
| GUI | none | the image ships a command-line launcher and a JSON config only; docs point to ParaView / GLVis for viewing fields. In this repo the only front end is MetaFD Studio's `palace` runner |
