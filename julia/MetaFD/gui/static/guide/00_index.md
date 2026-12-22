# MetaFD Studio user guide

MetaFD Studio is a local web application for designing nanophotonic and quantum devices. Its centre is nonlinear (χ2)
lithium-niobate (LiNbO3, LN) metasurfaces and metalenses, and it has pages for cloaks, EUV multilayer mirrors,
superconducting qubits, vacuum QED, SPDC and squeezed light, and photonic quantum computing. Each page works on one
shared **structure document** (layers, pattern, source; see `gui/SCHEMA.md`). Light calculations run in the server
process: RCWA, angular spectrum and analytic models. Heavy solvers run as **jobs**, either on this machine or on the
`spark` GPU node.

This guide is a set of worked designs. Each chapter is a real design done with the studio. It gives the steps you take,
the numbers the studio returns, an independent check of those numbers, and the limits of the models. The regression
suite replays every chapter and checks every number quoted in it (`gui/test/t_guide_*.jl`), so a chapter cannot go out
of date without a test failing.

## Starting and stopping the studio

From the repository root:

```sh
./start_gui.sh            # start, or confirm it is running, and print http://127.0.0.1:8790/
./start_gui.sh --open     # same, and open the browser
./start_gui.sh status     # is it up?
./start_gui.sh stop       # stop it
./start_gui.sh restart    # stop and start again (after a code update)
./start_gui.sh log        # follow the server log
PORT=8791 ./start_gui.sh  # use another port
```

- On first use the script installs the studio's Julia packages. The first start then compiles for 1–2 minutes.
- The server is supervised. If it crashes it restarts by itself within seconds. The supervisor gives up after 5 fast
  failures in a row.
- **If the studio is not reachable, run `./start_gui.sh` again.** It is safe to run at any time: it does nothing if
  the server is already up.
- The server listens on 127.0.0.1 only. To use it from another machine, open an ssh tunnel:
  `ssh -L 8790:127.0.0.1:8790 <host>`.
- The log and PID file are in `julia/MetaFD/gui/runs/server.{log,pid}`.

## How the pages fit together

The left rail groups the pages. The **Structure** page edits the shared structure. Every other page reads that
structure, and the Metalens and DOE pages can write a design back into it. Chapters in this guide contain
**design cards**: the button *Load and open …* copies the chapter's structure into the studio and opens the page the
chapter continues on.

| Group | Page | What you do there |
|---|---|---|
| Design | [Structure](#/structure) | Edit the layer stack, pattern (grating, quasi-BIC dimer, pillars, nanodisks, metalens, 2D sheets), source and crystal cut. Has a 3D view, a cross-section of the RCWA model, presets, and save / load. |
| | [Materials](#/materials) | n and k against λ, the LiNbO3 χ2 tensor in the lab frame, and a passivity / Kramers–Kronig audit. |
| | [Metalens](#/metalens) | Meta-atom phase library at the fundamental (FF) or second harmonic (SH), lens layout, angular-spectrum focus, FWHM against the diffraction limit, and a full-wave FDTD job. |
| Simulate | [Wave & SHG](#/wave) | In-process RCWA fields at FF and SH, R/T/A, SHG efficiency η by reciprocity, enhancement over the film, and λ sweeps that resolve a quasi-BIC. |
| | [Solvers & compare](#/solvers) | Run several solvers on the same structure, locally or on spark, and compare spectra and metrics side by side. |
| | [NESL FDTD](#/neslfdtd) | The NESL/VCODE 3D Yee kernel on spark: a preflight for stability, resolution, memory and the NESL build; verified runs; measured rates (see chapter 7). |
| | [Gallery & comparison](#/gallery) | The 39 Kronos gallery studies against MetaFD, NESL/VCODE, MEEP, Khronos.jl and PALACE: completeness, functionality, accuracy, performance, ease of use, GUI. |
| | [Jobs](#/jobs) and [Compute nodes](#/compute) | Job list, logs and results; the local machine and the `spark` node. |
| Optimize | [DOE & optimize](#/doe) | Latin hypercube, Halton, grid and one-factor designs, Nelder–Mead and (1+λ)-ES optimisers, the Pareto front, and *Apply best to structure*. |
| Devices | [Cloaking](#/cloak), [EUV mirror](#/euv), [Transmons & JJ](#/sqc) | Device designers (see chapters 1, 3 and 6). |
| Quantum optics | [Vacuum QED](#/vacuum) | Point-split (Hadamard) vacuum stress between plates, Casimir pressure, torque and pull-in, with Brown–Maclay and Boyer checks. |
| | [Invariants check](#/invariants) | Energy conditions (tangential T(k,k) ≥ 0, 3ρ̄ ≥ P̄, QEI) in the vacuum above a unit cell, the permittivity audit, and checks of job output. |
| | [SPDC & squeezing](#/spdc) | Photon-pair rate, joint spectral amplitude and Schmidt number, quadrature squeezing against pump, detection efficiency and thermal limits, and the QEI on the emitted state. |
| Quantum computing | [Quantum computer](#/qc) | OpenQASM 2.0 → statevector, dual-rail photonic compilation, fusion and CV/GKP resource counts, Fock-space simulation, noise budget, chip view and MINSPM hand-off. |
| Help | [User guide](#/guide) | This guide. |

## Solvers

The [Solvers & compare](#/solvers) page runs these solvers. Metric names are the same across solvers (for example
`eta_shg_cm2_W`, `R`, `T`, `lambda_res_um`, `Q`, `focal_um`, `fwhm_um`), so results line up in one table.

| id | Runs on | Computes |
|---|---|---|
| `rcwa_jl` | local, spark | Anisotropic RCWA: R/T/A spectra and SHG η by reciprocity; λ_res and Q |
| `rcwa_gpu` | spark GPU | GPU RCWA reflection (normal-incidence TE gratings) |
| `fmmax` | spark | FMMAX anisotropic Fourier modal method, linear only |
| `meep` | spark | MEEP 2D FDTD: R/T and CW SHG (diagonal-χ2 approximation) |
| `palace` | spark → FEM node | AWS Palace finite elements: linear R/T (ε frozen at λ0, no χ2) |
| `metafd_fdtd3d` | spark GPU, local CPU | MetaFD compact 4th-order χ2 FDTD of a quasi-2D twin cell: η, R/T, field frames |
| `metafd_nl1d` | local, spark | MetaFD 1D χ2 FDTD of an unpatterned film stack |
| `metafd_lens2d` | spark GPU, local CPU | MetaFD 2D metalens FDTD: focal distance, FWHM, focusing efficiency |
| `tmm` | local, spark | Transfer matrix with analytic χ2 film SHG (milliseconds) |
| `nesl_vcode` | spark | The 1D χ2 kernel written in NESL, compiled to VCODE, checked against MetaFD |

Jobs on spark that use the GPU are serialised through a lock and run under a memory guard and a timeout, so a large
job cannot take the shared machine down.

## The worked designs

1. [Cloaking device](01_cloak.md): scattering-cancellation and mantle cloaks; scattering width against frequency, with a full-wave check.
2. [Metalens](02_metalens.md): a LiNbO3 metalens that focuses the second harmonic (1.55 µm → 0.775 µm), and a linear LiNbO3 lens at 1.55 µm, each checked with the 2D FDTD.
3. [EUV multilayer mirror](03_euv_mirror.md): Mo/Si and MoS2-based Bragg mirrors at 13.5 nm; reflectance against λ and angle, roughness and capping.
4. [Squeezed light and SPDC](04_squeezed_light_spdc.md): a quasi-BIC LiNbO3 metasurface as a photon-pair and squeezed-light source, with pair rates, Schmidt number, squeezing against pump, thermal limits, energy-condition checks and the CV/GKP link.
5. [Nonlinear metasurfaces](05_nonlinear_metasurfaces.md): the quasi-BIC dimer for SHG, checked with several independent solvers and optimised with a DOE Pareto study, plus LiNbO3 pillar and nanodisk arrays.
6. [Transmons and Josephson junctions](06_transmon.md): junction, transmon Hamiltonian, readout resonator and coupling, and electromagnetic extraction with Palace.
7. [Running the NESL / VCODE FDTD correctly](07_nesl_fdtd.md): what the preflight checks, the plane-wave dispersion test, and how to take a throughput number that can be quoted.

## How results are verified

The studio has a regression suite (`gui/TESTING.md`; run `julia -t auto --project=gui gui/test/runtests.jl` from
`julia/MetaFD`). In plain terms it checks results in these ways:

- **Analytic limits.** Cases with a known exact answer must come out right: Fresnel and thin-film optics, an ideal
  lens that focuses at f with a diffraction-limited spot, the Brown–Maclay Casimir energy between perfect mirrors,
  and textbook linear-optics gates.
- **Independent solvers agree.** Different methods must give the same answer on the same structure: RCWA against the
  transfer matrix and the 1D FDTD on a film, RCWA against FMMAX, RCWA against the 3D χ2 FDTD on a grating, MEEP and
  Palace against the transfer matrix. This is the strongest evidence that a displayed number is correct.
- **Conservation and symmetry.** For example R + T + A = 1, power conservation in the coupled-mode equations, and
  symmetric geometries giving symmetric fields.
- **Golden values.** The validated numbers of the design studies (`results/ln_design`, `results/vacuumqed`, …) are
  pinned, so a refactor cannot move them silently.
- **Checks must fire.** Broken inputs (a gain pole, a sign-flipped χ2, a non-unitary "unitary") must be flagged, and
  bad requests must give a clear error, never a crash.
- **Mutation testing.** Small deliberate bugs (a wrong sign, a missing factor of 2) are put into a copy of the code,
  and the suite must catch each one.
- **This guide.** Every chapter is replayed: its studio calls are re-run and every number quoted must match.

Every page also states its approximations, for example *local periodic approximation* on the metalens page or
*approximate SH picture* on the Wave page. The chapters repeat them, and they say plainly when a design does not
meet its specification.
