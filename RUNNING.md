# How to run everything in this repository

This is a practical guide: what to type, where results go, and how to check that nothing regressed.
For the architecture and conventions see `CLAUDE.md`. Each part also has its own README:

- `julia/MetaFD/README.md`: solvers and numerical findings
- `julia/MetaFD/gui/README.md`: Studio pages and solvers
- `julia/MetaFD/test/TESTING.md`: test strategy

Which tool is installed on which machine, how to set one up, and the rules of the shared GPU host: `ENVIRONMENT.md`.

Paths below are relative to the repo root unless they start with `julia/MetaFD`, in which case the commands
are run from `julia/MetaFD`.

## 0. One-time setup

```sh
cd julia/MetaFD
julia --project=. -e 'using Pkg; Pkg.instantiate()'          # core package (Julia 1.13)
julia --project=gui -e 'using Pkg; Pkg.instantiate()'        # Studio (start_gui.sh also does this on first start)
```

GPU scripts use CUDA.jl when `CUDA.functional()` is true and fall back to the CPU otherwise. On a Mac, everything
runs on the CPU.

## 1. MetaFD Studio (web GUI)

```sh
./start_gui.sh                 # start, or confirm it is running; prints http://127.0.0.1:8790/
./start_gui.sh --open          # same, and open the browser
./start_gui.sh status | log | stop | restart
PORT=8791 ./start_gui.sh       # second instance on another port
```

- The server is a Julia HTTP.jl process (`julia/MetaFD/gui/serve.jl`) bound to 127.0.0.1. It is supervised by
  `gui/run.sh`, which restarts it after a crash.
- **If it dies, run `./start_gui.sh` again.** It is safe to run at any time.
- The first start compiles for 1–2 min. Log and PID file: `julia/MetaFD/gui/runs/server.{log,pid}`.
- From another machine, use a tunnel: `ssh -L 8790:127.0.0.1:8790 <host>`.

Pages:

| Group | Pages |
|---|---|
| Design | Structure, Materials, Metalens |
| Simulate | Wave & SHG, Solvers & compare, Jobs, Compute nodes |
| Optimize | DOE & optimize |
| Devices | Cloak, EUV mirror, Transmon |
| Quantum optics | Vacuum QED, Invariants check, SPDC & squeezing |
| Quantum computing | QASM → photonic compiler |
| Help | User guide |

The user guide (Help → User guide, sources in `gui/static/guide/`) works through six designs step by step:

1. a cloaking device
2. a metalens
3. a MoS2 multilayer EUV mirror
4. squeezed light from SPDC
5. nonlinear metasurfaces
6. a transmon / Josephson-junction device

Solver jobs run locally or on spark over ssh. Spark GPU jobs always run under
`flock /tmp/metafd_gpu.lock` + `scripts/guard.sh 25` + `timeout`.

QC compiler without the GUI (the contract QUEST relies on; see `gui/README.md`):

```sh
cd julia/MetaFD
julia --project=gui gui/tools/qc_compile.jl gui/static/qasm/qaoa2.qasm --name qaoa2 --cz-kind auto --M 8 --out /tmp/qaoa2
```

## Run a QASM file on MINSPM and on the PRAMATRA processor

```sh
tools/pramatra.sh julia/examples/pramatra/bell.qasm                    # 1000 runs on both, readouts side by side
tools/pramatra.sh my.qasm --shots 200 --tiles fdtd --out signals       # tiles of the field simulation; control signals of one run
```

1. Write the program in OpenQASM 2.0, with `measure` at the end if you want a histogram from MINSPM as well (up to 24 qubits; wider programs, up to 1024 qubits, are compared through the probability of each readout).
2. Run the command. `RESULT readouts agree` and exit code 0 mean that both simulators agree; 1 means they differ, 2 wrong use. `tools/pramatra.sh --help` lists the options.
3. With `--out DIR`, load `DIR/NAME.qpue` or `.tsv` on the studio page "QPU timeline".

MINSPM is looked for in `~/GITHUB/minspm_qae-dict256`, then in the other checkouts; `MINSPM_QCS=/path/to/src/qspm.jl` overrides that. Registers above 512 qubits need the branch `qspm-dict256-fix`.
"Too entangled" means that more than about 26 qubits are strongly entangled at one moment: neither simulator can hold that state.

## 2. Regression tests (run before every commit)

```sh
tools/test_all.sh              # fast tier of both suites, about 8 + 8 min; non-zero exit on any failure
tools/test_all.sh full         # full tier: solver jobs, HTTP, the browser test, long convergence runs
tools/test_all.sh fast core    # only one suite: core | studio
```

| Suite | Location | Guards | Tiers |
|---|---|---|---|
| Core | `julia/MetaFD/test/` | accuracy of every solver in `src/` | `MF_TEST_TIER=fast\|full\|gpu` |
| Studio | `julia/MetaFD/gui/test/` | every route and page, the job pipeline, the QC compiler, the user guide | `MS_TEST_TIER=fast\|full\|remote` |

Run only one area:

```sh
cd julia/MetaFD
julia -t auto --project=. test/runtests.jl compact nl1d      # core: files t_compact.jl, t_nl1d.jl
julia -t auto --project=gui gui/test/runtests.jl spdc         # studio: t_spdc*.jl
```

Mutation testing checks that the suites catch real bugs. Each mutation plants a known bug in a copy of the code
and must make a test fail. The last full run caught all 130 (83 core + 47 studio).

```sh
julia --project=. test/mutation.jl            # core, several hours at full load
julia --project=gui gui/test/mutation.jl      # studio
```

Rules (details in `TESTING.md`):

- Goldens change only on purpose, with `MF_UPDATE_GOLDEN=1` / `MS_UPDATE_GOLDEN=1`, and the commit message says why.
- A failing test is never loosened to make it pass.
- New code comes with tests plus a mutation (`test/mutations_<area>.jl`) that those tests catch.
- Tests never write to `results/` or `gui/runs/`.

## 3. Validation scripts (the numbers in the papers)

Run from `julia/MetaFD`. Each script writes `results/<topic>/summary.txt` (or `<section>.txt`) plus PNGs. Most
take a section argument; the header comment of each script lists its sections.

| Script | Topic | Example |
|---|---|---|
| `00_*`–`50_*` | compact operators, 1D nonlinear Maxwell, NLSE, Au plasmonics, 3D FDTD, subgridding | `julia --project=. scripts/40_fdtd3d.jl conv cpu` |
| `60_rcwa_*`, `61_euv_fdtd` | RCWA backends and benchmarks; EUV photomask FDTD against FMMAX (`euv_bench/`) | `julia --project=. scripts/61_euv_fdtd.jl tmm cpu` |
| `70_forcefree` | learned flow-map integrators (Hénon–Heiles, kink, Duffing, SHG, Ikeda, NLSE, Lennard-Jones) | `julia -t 16 --project=. scripts/70_forcefree.jl hh` |
| `80_vacuum_spdc` | vacuum QED invariants, Casimir pressure/torque/pull-in, HADAMARD port, SPDC | `julia -t 8 --project=. scripts/80_vacuum_spdc.jl vq_claims` |
| `80b_grating_convergence` | Si-grating unit cell vs diffraction orders and quadrature | `julia -t 12 --project=. scripts/80b_grating_convergence.jl` |
| `81_ln_design` | X-cut LNOI SHG / SPDC design study | `julia --project=. scripts/81_ln_design.jl shg_design` |
| `82_ln_phonon`, `82b_ln_thermo_rcwa` | LN phonons, κ, G4CMP, thermo-optic limits | `julia --project=. scripts/82_ln_phonon.jl summary` |
| `85_kronos_gallery` | studies of the Kronos gallery (kronosai.co/gallery) with their independent checks; so far the Bragg mirror | `julia --project=. scripts/85_kronos_gallery.jl bragg` |
| `88_pic_cad` | PIC component CAD on the gallery's photonic studies (Y junction, MMI, crossing, heated ring), 2D effective-index FDTD plus heat conduction; writes `results/pic_cad/` | `julia -t auto --project=. scripts/88_pic_cad.jl yjunction` |
| `88_skywater_tfln` | SkyWater SP90-class SiN + TFLN platform: EO Vπ·L, RF walk-off bandwidth, MZI crosstalk, SiN→TFLN taper (2D compact-4 FDTD vs Yee vs EME; lateral offset by 3D cross-section LZ), fiber edge coupling (overlap vs 2D FDTD), χ2/Kerr/TPA power limits (1D compact-4 FDTD vs CMT), thermal, III-V PD (`src/hetero_pic.jl`; writes `results/skywater_tfln/`) | `julia -t 16 --project=. scripts/88_skywater_tfln.jl transition` (`all`: ~1.5 h on the Mac CPU) |
| `92_ocs_capstone` | C-band 1550 nm TFLN/SiN 2×2 OCS capstone + optical interference multiplier, corner/temp/LER FDTD sweep, SHG, GDSII/XLS/BF16 trace (`src/ocs_design.jl`, `ocs/ocs_tpu_attention*.json`; writes `results/ocs/`) | `julia -t 16 --project=. scripts/92_ocs_capstone.jl all` |
| `95_cvqpu` | squeezed-light (continuous-variable) processor on a projective plane: source, mesh, homodyne program, verdict | `julia -O1 -t auto --project=. scripts/95_cvqpu.jl` |
| `96_tls_qpu` | erbium-ion processor linked by photons, [[22,2,6]] code on 32 qubits: design tool, error rates, 32-qubit state vector (GPU host) | `julia -t auto --project=. scripts/96_tls_qpu.jl design` |
| `97_qpu22` | 2 × 2 photonic processor: whole chip in 2D FDTD (GPU host), then gates, CNOT, cluster state and Grover search from its amplitudes | `julia -t auto --project=. scripts/97_qpu22.jl photons` |
| `98_oneway` | one-way photonic processor: run an OpenQASM 2.0 file and compare with MINSPM; corpus regression, random programs, paper numbers | `julia -t auto --project=. scripts/98_oneway.jl qasm FILE.qasm` |
| `99_qpuclock` | clocked one-way processor: control signals of a program as `results/qpuclock/NAME.qpue` and `.tsv` (load them in the studio, page "QPU timeline"); algorithms and corpus against MINSPM (`algorithms`, `regress`) | `julia --project=. scripts/99_qpuclock.jl events FILE.qasm` |
| `100_qpuqec` | error-correcting codes for the photonic processor under photon loss: surface, bicycle, projective-plane codes, lifted Fano planes | `julia -t auto --project=. scripts/100_qpuqec.jl` |
| `101_pramatra` | one QASM file on MINSPM and on the processor (used by `tools/pramatra.sh`, see below) | `tools/pramatra.sh FILE.qasm` from anywhere |
| `103_tiles2` | GPU: coupler convergence over five grids, fabrication corners, link tile on three grids, tunable tile against wrong widths, GHZ and read tiles in one field run | `julia -t 8 --project=. scripts/103_tiles2.jl converge\|corners\|tile\|tuned\|ghzread gpu` |
| `104_proof` | entanglement: \|U\|²−\|V\|²=1 and PPT test from nonlinear FDTD of poled LiNbO3, joint spectrum and purity, Mermin and CHSH on the FDTD tiles | `julia -t 8 --project=. scripts/104_proof.jl source\|jsa\|bell` |
| `105_shor` | capstone: Shor for 15 and 21, transpiled, on guarded leaves with FDTD tiles, loss and sign errors, against exact probabilities | `julia -t 4 --project=. scripts/105_shor.jl 1000` |
| `106_qec` | surface codes d = 3, 5, 7 with guarded leaves under loss and sign errors, 10^4 blocks, 95 % intervals | `julia -t 8 --project=. scripts/106_qec.jl` |
| `107_qpu44` | 4x4 chip: loss budget, link tile on three grids, demo ladder (CHSH, phase 1/3, [[4,2,2]], link benchmark) routed onto the grid, with and without errors | `julia -t 4 --project=. scripts/107_qpu44.jl [shots]` |
| `108_scaleout` | codes cut into 16-lane chips joined by fibre: flagged sign errors, seams, surface vs bicycle/projective/Fano codes (large codes need more memory than a laptop) | `julia -t 3 --project=. scripts/108_scaleout.jl [blocks]` |
| `109_pramatra_figs` | pure-Julia figures 1–8 for the PRAMATRA monograph and webpage | `julia --project=. scripts/109_pramatra_figs.jl` |
| `102_pramatra_page` | builds the web page `web/pramatra/index.html` from the results | `julia --project=. scripts/102_pramatra_page.jl` |
| `120_gate1_*`–`125_*` | FD-SOI / GF Fotonix JSON PDKs, 5 scale-out gates, 4th-order FDTD complex V&V, Palomar OCS FDTD & live 91/136-engine LLM + 16-engine BF16 Attention verification | `julia -t 16 --project=. scripts/124_palomar_ocs_llm_fdtd.jl` |
| `90_export_tex` | regenerate `LaTeX/data/*.dat` from the results | `julia --project=. scripts/90_export_tex.jl` |

Heavy runs belong on spark (`/scratch1/skoranne/RESEARCH_MM/Research`), wrapped the same way every time:

```sh
flock /tmp/metafd_gpu.lock scripts/guard.sh 25 timeout 1500 julia --project=. scripts/40_fdtd3d.jl perf
euv_bench/gpu_run.sh LOG julia --project=. scripts/61_euv_fdtd.jl ls ...   # waits for memory, retries guard kills
```

`guard.sh` kills the job if available memory drops below 25 GB, and it is Linux-only. Keep problem sizes at or
below 2^20 cells.

### Accuracy status of the vacuum-QED numbers

- **Planar results** are exact Lifshitz evaluations. They are checked against Brown–Maclay (7e-10), Boyer (exact)
  and two independent implementations (1e-6).
- **The periodic Si-grating cell** converges algebraically in the number of diffraction orders. The extrapolated
  values are ρ = 90.32 ± 0.02 J/m³ and P = −3.3512 ± 0.0002 Pa (`results/vacuumqed/port_grating_convergence.txt`).
  The ±8 values quoted in `port_grating.txt` are 0.1 % off.
- **The dominant uncertainty is the material model.** Swapping the LN infrared model moves the pressure by 0.3 %.
- **An independent SCUFF-EM (periodic BEM) check of the grating agrees.** It gives P = −3.3518 ± 0.0004 Pa
  (about −3.3526 after an estimated bias correction), within 2–4e-4 of our value. That confirms about 3–4
  significant figures. Details are in `port_grating_convergence.txt`; inputs, scripts and per-ξ tables are in
  `spark:/scratch1/skoranne/scuff_casimir/`. Run the scuff tools with `< /dev/null`, or they hang reading stdin
  under ssh.

## 4. NESL / VCODE

```sh
cd nesl
tools/neslc.sh drivers/chk_d_f.nesl OUTDIR 1           # compile one driver with CMU NESL; VCODE archived as prog_NNNNN.vc
julia --project=../julia/MetaFD scripts/check_opt.jl     # constant-depth kernels (sections f-l) vs MetaFD
julia --project=../julia/MetaFD scripts/bench_nesl_opt.jl
scripts/gpu_jobs.sh JOB                                  # GPU runs with the lock and the guard
```

- 3D Yee FDTD in NESL: `src/yee3d.nesl`, drivers `chk_yee3d` / `bench_yee3d` / `run_yee3d` (fields read from files), harness
  `scripts/yee3d.jl check|bench|ka|summary` (compiles with `nesljl` at fp64 and fp32 from `$NESL_HOME`, default `~/GITHUB/nesl`;
  results in `results/yee3d_*`). **Use the Studio page "NESL FDTD" to run it**: it checks stability, resolution, memory and the
  NESL build before the run, refuses a run with an error, and compares every result with a Julia reference. Which builds are
  validated or defective is in `julia/MetaFD/gui/data/nesl/yee3d.json`.
- Solver comparison (MetaFD, NESL/VCODE, MEEP, Khronos.jl, PALACE against the 39 Kronos gallery studies): Studio page
  "Gallery & comparison", or as text `cd julia/MetaFD && julia --project=gui gui/tools/gallery_report.jl`
  (writes `results/gallery/comparison.txt`). Reference runs of the Bragg mirror: `meep/bragg_meep.py`,
  `khronos/bragg_khronos.jl`, `palace/bragg_palace.py`; MEEP time-stepping rate: `meep/box_meep.py`.
- The original kernels are `cfd.nesl` sections a–e. Sections f–l are the constant-depth rewrite.
- Runtimes: `cpp_cpu`, `cpp_gpu`, `cpp_gpu_nodag`, `cpp_gpu_t0`, `jl_cpu`, `jl_gpu`. They use the NESL/VCODE tree in
  `$NESL_HOME` (default `~/GITHUB/nesl`, else `~/nesl-mtp`, which no longer exists on spark). `tools/neslc.sh` and
  `scripts/yee3d.jl` follow the same rule.
- **Use the fixed build for now.** Until the nesl `fdtd-opt` branch is merged and `~/GITHUB/nesl` is rebuilt, its
  19 Dec `vx-cpp` has three defects:
  - it leaks GPU memory, about 20 GB/s after the result is printed;
  - it gives wrong 3D fields from 64³ up;
  - its NESL `time()` can stop before the GPU work ends.

  For the `cpp_*` runtimes, run with `NESL_HOME=/scratch1/skoranne/fdtdopt_builds/r2`.
- **Time GPU runs by wall clock**, not by the NESL `time()` value. The GPU rows of `perf_tables*.txt`, measured
  with `time()` on older builds, need re-checking on a build that passes `tests/fdtd/check_gpu.py`.
- **Check grids must exceed the runtime's 4096-element GPU threshold**, or the GPU path is never exercised.
- **Size limit.** Keep problems at or below 2^20 cells unless agreed. Note that 64³ is cache-resident on the GB10,
  so rates there do not show memory-bound behaviour.
- Results: `nesl/results/perf_tables_opt{,2}.txt` and `correctness_opt*.txt`.

## 5. Papers

Build with `pdflatex` + `bibtex` in `LaTeX/`:

```sh
cd LaTeX
pdflatex compact4_nonlinear_maxwell && bibtex compact4_nonlinear_maxwell && pdflatex compact4_nonlinear_maxwell && pdflatex compact4_nonlinear_maxwell
pdflatex ln_nonlinear_design && bibtex ln_nonlinear_design && pdflatex ln_nonlinear_design && pdflatex ln_nonlinear_design
```

- `compact4_nonlinear_maxwell`: compact-4 nonlinear Maxwell solvers.
- `ln_nonlinear_design`: X-cut LNOI SHG/SPDC design with the vacuum-QED audit. Includes the `ln_phonon.tex`
  chapter and the `ln_sec_*` / `ln_*_table.tex` files.
- The figures read `LaTeX/data/*.dat`. Regenerate them with `scripts/90_export_tex.jl` (compact-4) or the
  `export`/`summary` sections of 81/82 (LN), then rebuild.
- Numbers quoted in the text come from `julia/MetaFD/results/`. Keep them consistent when results change.

## 6. Not in git (by design)

- **Force-free training sets** `julia/MetaFD/results/forcefree/models/{lj,nlse}_data.jld2` (180 MB and 133 MB).
  Regenerate them with `70_forcefree.jl lj_data` / `nlse`.
- **Scratch outputs:** `nesl/build/`, `nesl/data/`, `julia/MetaFD/gui/runs/`, `julia/MetaFD/results/library/`.
- **LaTeX build outputs:** `*.aux`, `*.log` and the like.
