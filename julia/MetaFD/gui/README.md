# MetaFD Studio

A local web application for designing nonlinear (χ2) LiNbO3 metasurfaces and metalenses. It covers:

- comparing several numerical solvers on the same structure;
- vacuum QED invariants (Hadamard point-split / Lifshitz) and SPDC and squeezed light;
- photonic quantum-computer design from OpenQASM.

The architecture is the same as the JuliaXLS GUI: a small HTTP.jl server, plus a browser front end with no build step and no external assets (`static/`, three.js vendored).

```sh
./start_gui.sh            # from the repo root: start, or confirm it is running, and print http://127.0.0.1:8790/
./start_gui.sh --open     # same, and open the browser
./start_gui.sh status | stop | restart | log      # PORT=8791 ./start_gui.sh for another port
```

`start_gui.sh` installs the GUI's Julia packages on first use and starts `gui/run.sh` in the background. `run.sh`
supervises `gui/serve.jl` and restarts it within seconds if it crashes; it gives up after 5 fast failures in a row.
**If the studio is down, run `./start_gui.sh` again**: it is safe to run at any time. Log and PID file:
`gui/runs/server.{log,pid}`. The first start compiles for about 1–2 min.

The server binds to loopback, and every `/api` call needs the session token that is embedded in the served page.

## Pages (left rail)

| Group | Page | What it does | Server |
|---|---|---|---|
| Design | Structure | Edit the structure document (`SCHEMA.md`): source, layer stack, pattern (grating, dimer quasi-BIC, pillars, nanodisks, metalens, 2D sheets), crystal cut and d-coefficients. Shows a three.js 3D view with the incoming FF wave and outgoing SH arrows, and an x–z cross-section of the RCWA model. Has presets and save / load. | `design.jl` |
| | Materials | n and k against λ, the LiNbO3 χ2 tensor in the lab frame, and a passivity / Kramers–Kronig audit. | `materials_api.jl` |
| | Metalens | Phase library at FF and SH, hyperbolic phase layout, angular-spectrum focus, FWHM against the diffraction limit. Button for a full-wave FDTD check. | `metalens_api.jl` |
| Simulate | Wave & SHG | In-process RCWA: animated FF field and SH field / source maps, R/T/A, η_SHG by reciprocity, per-channel SH power, enhancement over the film, λ sweeps that resolve the quasi-BIC. | `wave.jl` |
| | Solvers & compare | Runs one or more solvers, locally or on spark, then overlays their spectra and lines up their metrics with ratios to a reference. | `solvers.jl`, `01_jobs.jl`, `jobs/run_*` |
| | NESL FDTD | The 3D Yee kernel of `nesl/src/yee3d.nesl` on vx-cpp (spark). A preflight checks every run before it starts: stability, resolution and accumulated dispersion error, memory against the node's free memory and guard, the GPU threshold, cache-resident sizes, single-precision rounding, the timing rule, and a registry of validated and defective NESL builds. An error disables Start and the server refuses the request too. Three kinds of run, each compared with a Julia reference: verify the build, plane-wave test (measured phase velocity against the Yee dispersion relation), throughput run. Measured rates against the published Kronos rates. | `yee3d_api.jl`, `jobs/run_nesl_yee3d.jl`, `jobs/lib/yee3d_ref.jl`, `data/nesl/yee3d.json` |
| | Gallery & comparison | The 39 Kronos gallery studies against MetaFD, the NESL/VCODE kernel, MEEP, Khronos.jl and PALACE, in six tabs: completeness, functionality, accuracy (Bragg mirror spectra of every solver against the exact result; the MetaFD FDTD can be run from the page), performance, ease of use, GUI. | `studies_api.jl`, `jobs/run_gallery_bragg.jl`, `data/gallery/kronos_gallery.json` |
| | Jobs, Compute nodes | Job list, logs and results. Nodes: local and `spark` over ssh; GPU jobs run under `flock` + `guard.sh` + `timeout`. | `01_jobs.jl` |
| Optimize | DOE & optimize | Grid, Latin hypercube, Halton and OFAT designs. Nelder–Mead and ES optimisers. Pareto front, main effects, tolerance. Apply the best design to the structure. | `doe.jl` |
| Quantum optics | Vacuum QED | Point-split (Hadamard) vacuum ⟨T_μν⟩ between plates, Casimir pressure, torque and pull-in, with Brown–Maclay and Boyer checks. | `vacuum_api.jl` |
| | Invariants check | Tangential T(k,k) ≥ 0, 3ρ̄ ≥ P̄ and the QEI in the vacuum region Ω of the unit cell. Permittivity-fit audit. Checks on solver job output. | `invariants_api.jl` |
| | SPDC & squeezing | Pair rates by quantum–classical correspondence, the JSA and Schmidt number, squeezing r = √(η P) against pump and thermal limits, and the QEI on the emitted squeezed (Hadamard) state. | `spdc_api.jl` |
| Quantum computing | Quantum computer | Load OpenQASM 2.0. Then: circuit diagram, exact statevector, compilation to dual-rail LNOI photonics (MZI / Clements, Ralph, Knill and auto CZ gadgets), fusion-based and CV/GKP resource counts, a Fock-space (permanent) simulation, a noise budget, the support-preserving phase rounding, and a chip view. MINSPM hand-off. | `qc_qasm.jl`, `qc_photonic.jl`, `qc_api.jl` |
| | QPU timeline | Run OpenQASM 2.0 on the clocked one-way processor and see its control signals cycle by cycle: link tiles, phase drives, lanes, readout bits. Save them, or load a `.qpue` (binary) or `.tsv` file; the server checks the timing and recomputes the readout from the signals alone. Readout histogram next to MINSPM's for the example programs. Clock numbers are assumptions. | `qpu_api.jl` |

## Solvers

| id | Runs on | Computes |
|---|---|---|
| `rcwa_jl` | local, spark | anisotropic RCWA R/T/A plus η_SHG by reciprocity; λ_res, Q |
| `rcwa_gpu` | spark GPU | GPU RCWA reflection (TE reduction) |
| `fmmax` | spark | FMMAX anisotropic RCWA, linear only |
| `meep` | spark (conda env `pymeep`) | 2D FDTD R/T and CW SHG; on the dimer the 2D staircase model is approximate |
| `palace` | 10.0.0.102 through spark | FEM linear R/T (ε frozen at λ0, no χ2) |
| `metafd_fdtd3d` | spark GPU, local CPU | compact-4 χ2 FDTD (quasi-2D twin): η, R/T, field frames |
| `metafd_nl1d` | local, spark | 1D χ2 FDTD of a film stack |
| `metafd_lens2d` | spark GPU, local CPU | 2D metalens FDTD focal metrics |
| `tmm` | local, spark | transfer matrix plus analytic χ2 film SHG |
| `nesl_vcode` | spark | NESL `nl_run` compiled to VCODE on vx-cpp, checked against MetaFD |
| `nesl_yee3d`, `nesl_yee3d_cpu` | spark (GPU under the lock / CPU) | NESL `yee_run` (3D Yee, periodic box) on vx-cpp: verification, plane-wave test, throughput; started from the NESL FDTD page only |
| `gallery_bragg` | local, spark | MetaFD 1D FDTD of the Kronos gallery Bragg mirror against the exact spectrum |
| `selftest` | local, spark | no physics; exercises the job pipeline |

## Files

- `serve.jl`: entry point.
- `server/core.jl`: routes, auth, JSON, static files.
- `server/*.jl`: modules, included in name order.
- `jobs/`: solver runners. `jobs/lib/` holds the shared structure → solver conversion and JSON helpers.
- `tools/qc_compile.jl`: the QC compiler without the server, as a CLI or a library (`metafd_qc_compile`). QUEST Studio calls it from a worker process. **Its contract is the summary JSON keys and the four output files**: tell QUEST before changing either. `test/t_tools.jl` checks that it matches the GUI route byte for byte.
- `jobs/minspm/{in,out}`: hand-off to the QUEST / MINSPM exact simulator. This directory is gitignored.
- `static/`: front end. `views/<id>.js` holds one module per page; `plot.js` holds SVG plots and heatmaps.
- `data/nesl/yee3d.json`: what the NESL FDTD preflight knows: the NESL builds (validated, unverified, defective) with their evidence, the node's guard and thresholds, the memory model, the published Kronos rates. **Edit it when a build is validated or found defective.**
- `data/gallery/kronos_gallery.json`: the gallery study list with one status and note per solver, the feature matrix, the ease-of-use and GUI rows. Accuracy and throughput are not stored there: they are read from the spectrum files (`results/gallery/`, `meep/`, `khronos/`, `palace/`) and from `nesl/results/yee3d_bench_*.csv`.
- `MS_COMPUTE_FILE`: path of the compute-node file, for a second instance with its own nodes (default `gui/compute.json`).
- `SCHEMA.md`: structure document, result.json schema and shared metric keys.
- `TESTING.md` and `test/`: the regression suite (see below).

## Testing

See `TESTING.md`. Summary:

```sh
julia -t auto --project=gui gui/test/runtests.jl                        # fast tier
MS_TEST_TIER=full julia -t auto --project=gui gui/test/runtests.jl      # + solver jobs, HTTP, browser
MS_TEST_TIER=remote julia -t auto --project=gui gui/test/runtests.jl    # + spark solvers
julia --project=gui gui/test/mutation.jl                                # does the suite catch known bugs?
```
