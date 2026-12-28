# Full-Wave Electromagnetic Solver Stack (FEM, FDM/FDTD, BIE/BEM)

Self-contained local installation of open-source full-wave EM solvers across all three numerical paradigms (**FEM**, **FDM/FDTD**, **BIE/BEM**) for cross-verifying `julia/MetaFD` and extending `MetaFD` + `~/GITHUB/pcp11/CurvilinearTSV` into a unified full-wave EM suite.

## Installed & Verified Solvers

| Paradigm | Solver | Version | Location / Invocation | Capabilities |
|---|---|---|---|---|
| **FDTD / FDM** | **MetaFD** (ours, Julia) | local | `julia -t auto --project=julia/MetaFD` | High-order `compact4`/`compact6`/`exp4`/`yee2`, 1D/2D/3D, CN-ADE (Lorentz/Drude/CP/Debye), $\chi^{(2)}/\chi^{(3)}$, 2D/3D Kottke subpixel tensor, exact discrete Hamiltonian & dissipation, CPU+CUDA portable |
| **FDTD / PWE** | **MIT MEEP + MPB + Harminv** | `1.36.0` / `1.12.0` | `em_solvers/envs/meep_bem/bin/python` | 1D/2D/3D FDTD, subpixel smoothing, plane-wave eigenmodes (MPB), harmonic inversion (Harminv) |
| **FDTD (src)** | **openEMS** | git shallow | `em_solvers/repos/openEMS-Project` | C++ EC-FDTD + CSXCAD reference source |
| **FEM ($H(\text{curl})$)** | **NGSolve + Netgen** | `6.2.2608` | `em_solvers/.venv/bin/python` | High-order Nédélec `HCurl` FEM, curved OCCT CAD/meshing, PML, eigenmode/driven/waveguide |
| **FEM ($H(\text{curl})$)** | **FEniCSx / DOLFINx** | `0.11.0` | `em_solvers/envs/fem_dolfinx/bin/python` | Parallel high-order `N1curl`/`N2curl` FEM + PETSc `3.25.6` + SLEPc `3.25.2` + MUMPS |
| **FEM ($H(\text{curl})$)** | **MFEM** (C++ core of Palace) | `4.7` | `em_solvers/envs/fem_dolfinx/{include,lib}` | Scalable C++ high-order $H(\text{curl})$ FEM + HYPRE `3.2.1` AMS preconditioner + OpenMPI |
| **FEM ($H(\text{curl})$)** | **Gridap.jl + GridapGmsh.jl** | native Julia | `julia --project=em_solvers/julia_em` | Native Julia `ReferenceFE(nedelec, ...)` FEM + Gmsh `.msh` import (directly composable with MetaFD) |
| **FEM ($H(\text{curl})$)** | **Gmsh + GetDP + scikit-fem** | `4.15`/`3.5`/`13.0` | `/usr/local/bin/{gmsh,getdp}`, `em_solvers/.venv` | Whitney edge-element FEM + CAD/meshing + lightweight SciPy FEM |
| **FEM (src)** | **AWS Palace** | git shallow | `em_solvers/repos/palace` (+ remote Apptainer) | Full-wave 3D RF/photonic FEM built on MFEM + HYPRE + libCEED |
| **BIE / BEM** | **BEAST.jl + CompScienceMeshes.jl** | native Julia | `julia --project=em_solvers/julia_em` | 3D full-wave Maxwell EFIE/MFIE/CFIE/PMCHWT, RWG/RT/Buffa–Christiansen Calderón preconditioning, TD-EFIE |
| **BIE / BEM** | **Inti.jl** | native Julia | `julia --project=em_solvers/julia_em` | High-order curvilinear Nyström BIE (Helmholtz/Maxwell/Laplace, curved Gmsh meshes, FMM/$\mathcal{H}$-matrix) |
| **BIE / BEM** | **Bempp-cl** | `0.4.2` | `em_solvers/envs/meep_bem/bin/python` | Python 3D full-wave Maxwell EFIE/MFIE/CFIE/PMCHWT + Calderón preconditioning (Numba-accelerated) |

## Verification Scripts

- `em_solvers/.venv/bin/python em_solvers/verify_ngsolve_fem.py` — 3D PEC cavity curl-curl $H(\text{curl})$ eigenproblem (`order = 1..3`) vs exact $\omega_{mnp} = \pi\sqrt{m^2+n^2+p^2}$. *(Note: on macOS 26, Netgen's exit handler can stall unless ending scripts with `os._exit(0)`.)*
- `julia -t auto --project=em_solvers/julia_em em_solvers/verify_julia_em.jl` — 3D PEC sphere Maxwell EFIE (`BEAST.jl`) vs exact 3D Bohren–Huffman Mie + 2D vector curl-curl `Nedelec` FEM (`Gridap.jl`) + `Inti.jl` load check.

## Roadmap: Unified Full-Wave EM Architecture (FEM + FDM/FDTD + BIE)

1. **Common Geometry & Material Layer (Julia + Gmsh)**:
   - Share `Material` (`eps_inf`, `Pole2`, `Debye`, `epsilon(m, ω)`) from `julia/MetaFD/src/materials.jl` and smooth curvilinear cross-sections (`Circle2D`, `Ellipse2D`, `Teardrop2D`, `FourierStar2D`, `Surfaces3D`) from `~/GITHUB/pcp11/CurvilinearTSV`.
   - Export/import curved `.msh` meshes via `Gmsh` so FDTD (`subpixel3d` / `pic_fill`), FEM (`GridapGmsh` / `NGSolve` / `MFEM` / `Palace`), and BIE (`BEAST.jl` / `Inti.jl` / `CurvilinearTSV`) solve the **exact same geometry**.
2. **FDM / FDTD / FDFD Pillar (`julia/MetaFD`)**:
   - Broadband transient + nonlinear ($\chi^{(2)}/\chi^{(3)}$) + dispersive CN-ADE: already in `FDTD2D`, `FDTD2DTE`, `FDTD3D`.
   - Next extension: **Frequency-Domain Finite-Difference (FDFD)** curl-curl solver reusing `STAGGERED` operators + Kottke permittivity tensor + stretched-coordinate PML for sharp high-Q single-frequency solves and eigenmodes.
3. **BIE Pillar (`~/GITHUB/pcp11/CurvilinearTSV` + `UnitCircleQuadrature` + `BEAST.jl` / `Inti.jl`)**:
   - Extend `CurvilinearTSV`'s Laplace SLP/DLP Kress-quadrature kernels to 2D/3D **Helmholtz & Maxwell PMCHWT / Müller** integral equations (combining `UnitCircleQuadrature`'s Calderón preconditioning with `CurvilinearTSV`'s GPU/cuTile assembly).
   - Cross-validate every new BIE kernel directly against `BEAST.jl` (Galerkin RWG/PMCHWT), `Inti.jl` (curvilinear Nyström), and `Bempp-cl`.
4. **FEM Pillar (`Gridap.jl` / `NGSolve` / `MFEM` / `Palace`)**:
   - Use `Gridap.jl` (`ReferenceFE(nedelec, ...)`) for native Julia FEM prototyping and `NGSolve` / `DOLFINx` / `MFEM` / `Palace` for large-scale 3D multi-port S-parameter, waveguide eigenmode, and cavity verification.
   - **FEM–BIE Hybrid Coupling**: Couple interior heterogeneous/anisotropic `Gridap.jl` / `MFEM` $H(\text{curl})$ FEM inside complex curvilinear TSV/PIC structures to exterior `BEAST.jl` / `CurvilinearTSV` Calderón-preconditioned BIE radiation boundary conditions (exact radiation BC with zero PML truncation error!).
