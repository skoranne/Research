# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this repo is

Research material for publications on nonlinear/dispersive Maxwell solvers and metamaterial optics. There are three generations of work:

- `Simulation/` and `LaTeX/skoranne_nl_wave.tex`, `LaTeX/skoranne_homogenization.tex`: the original 2017–18 MS-thesis codes and papers (old Julia, Maxima `.mac`, XPPAUT `.ode`, gnuplot). **Keep these as they are.** They are the historical record that the newer work corrects.
- `julia/MetaFD/`: a Julia 1.13 package that redoes and extends that work: compact 4th-order FDTD in 1D/2D/3D on the GPU (CUDA.jl + KernelAbstractions), ADE dispersion, χ2/χ3, NLSE, Au plasmonics, metalens, and subgridding. `julia/MetaFD/README.md` has the file-by-file layout and the main numerical findings. Read it before changing solver code.
- `nesl/`: NESL nested-data-parallel versions of the MetaFD compact-operator and nonlinear-ADE kernels (`nesl/src/cfd.nesl`). They are compiled to VCODE and benchmarked/checked against MetaFD on several VCODE runtimes.

The companion paper is `LaTeX/compact4_nonlinear_maxwell.tex`. Its pgfplots figures read `LaTeX/data/*.dat`.

Step-by-step run guide for everything (GUI, tests, scripts, NESL, papers): `RUNNING.md`.

## MetaFD Studio (web GUI)

`./start_gui.sh` (repo root) starts or re-starts the studio at http://127.0.0.1:8790/ (`status`, `stop`, `restart`, `log`). See `julia/MetaFD/gui/README.md`.

## MetaFD (julia/MetaFD)

```sh
cd julia/MetaFD
julia --project=. -e 'using Pkg; Pkg.instantiate()'
./scripts/guard.sh 25 julia --project=. scripts/NN_name.jl [args]
julia --project=. scripts/40_fdtd3d.jl conv cpu      # single section, forced CPU
julia --project=. scripts/90_export_tex.jl           # regenerate LaTeX/data/*.dat
```

- **Regression tests (run before every commit): `tools/test_all.sh`** at the repo root runs the core suite (`julia/MetaFD/test/`, accuracy of `src/`) and the studio suite (`julia/MetaFD/gui/test/`), fast tier. Strategy, tiers (fast/full/gpu), golden files and rules are in `julia/MetaFD/test/TESTING.md`: goldens change only on purpose (`MF_UPDATE_GOLDEN=1` / `MS_UPDATE_GOLDEN=1`, explained in the commit message), failing tests are never loosened, and new code comes with tests plus a mutation (`test/mutations_<area>.jl`) that they kill. One area: `julia -t auto --project=. test/runtests.jl compact`.
- The numbered scripts in `scripts/` (00–90) are the large validation runs. Each one writes `results/<topic>/summary.txt` (sectioned scripts write `results/<topic>/<section>.txt`) plus PNGs; the test goldens are pinned to these. Most take a stage/section argument (`20_nlse cpu|gpu`, `30_gold <stage>`, `40_fdtd3d kerr|conv|energy|cfl|shg1d|shg3d|perf|cpuperf|summary|all`) so you can run one piece. The header comment of each script gives its usage.
- GPU scripts fall back to `CPU()` when `CUDA.functional()` is false. Passing `cpu` forces CPU where it is supported.
- Module structure: `src/MetaFD.jl` includes only the core files (kink, materials, compact, nlmaxwell1d, fdtd2d, unitcell, metalens). `nlse.jl`, `gold.jl`, `fdtd2d_te.jl`, `fdtd3d.jl` and `subgrid1d.jl` are **add-on files that are not part of the module**. Scripts do `using MetaFD` and then `include(joinpath(@__DIR__, "..", "src", "<file>.jl"))`, and some also do `using .SubModule`. Follow the same pattern for new add-ons, and update exports in `MetaFD.jl` when you add core API.
- `scripts/90_export_tex.jl` is the bridge to the paper. It recomputes cheap quantities and parses expensive GPU results out of `results/**/summary*.txt`. If you change a summary format, update the parser here.
- `legacy/*.jl` are Julia-1.x ports of `Simulation/*.jl`, with the fixed bugs listed in each file header. `xpp/` holds the corrected kink ODE and XPPAUT case files (XPPAUT runs remotely through apptainer, see the MetaFD README). `meep/` holds the independent MEEP Python reference runs.
- Scripts set `ENV["GKSwstype"] = "100"` for headless Plots.

### Execution environment
The heavy runs target a shared GB10 (aarch64, unified CPU/GPU memory) host where the repo is at `/scratch1/skoranne/RESEARCH_MM/Research`. `scripts/guard.sh MIN_GB cmd…` kills the command's process group if `MemAvailable` drops below MIN_GB. It reads `/proc/meminfo`, so it is Linux-only. GPU jobs are serialized through `flock /tmp/metafd_gpu.lock`. Keep GPU sections short and keep problem sizes within the memory floor (see `nesl/scripts/configs.jl`: ≤ 2^20 cells).

## NESL / VCODE (nesl/)

- `nesl/src/cfd.nesl`: kernels that mirror `compact.jl` and `nlmaxwell1d.jl` (0-based indices). Its `hrand` must stay identical to `hrand` in `nesl/scripts/common.jl`, because both sides generate the same pseudo-random inputs that way. NESL comments are `% … %` and must avoid brackets and parentheses.
- `nesl/drivers/{chk_*,bench_*}.nesl`: driver programs. `tools/neslc.sh DRIVER.nesl OUTDIR [1]` compiles one with CMU NESL (sbcl + `nesl.image`, located through `tools/nesl_env.sh` / `$NESL`, `$SBCL`) and archives the generated VCODE as `OUTDIR/prog_NNNNN.vc`. `tests/nesl/backend.sh` is the NESL `interp_file` shim that records programs and rewrites Lisp float literals. Compiled `.vc` files are checked in under `nesl/vc/<driver>/`. Drivers hard-code `/scratch1/...` paths for `cfd.nesl` and `nesl/data/`.
- The Julia harness runs under the MetaFD project: `julia --project=../julia/MetaFD scripts/{check,bench_nesl,bench_ka,validate,make_summary}.jl`. Runtimes are `cpp_cpu`, `cpp_gpu`, `cpp_gpu_nodag`, `cpp_gpu_t0`, `jl_cpu` and `jl_gpu`. They use `vx-cpp` / `libvxfront.so` from `$NESL_HOME/build/aarch64` (default `~/GITHUB/nesl`, else `~/nesl-mtp`), which is outside this repo; `tools/neslc.sh` uses the same `$NESL_HOME`. Until the `fdtd-opt` nesl branch is merged and `~/GITHUB/nesl` rebuilt, its 19 Dec vx-cpp leaks GPU memory and gives wrong 3D fields: set `NESL_HOME=/scratch1/skoranne/fdtdopt_builds/r2` for the `cpp_*` runtimes. Do not use the NESL `time()` value as a GPU rate (it can stop before the GPU work finishes on old builds); time by wall clock. Check grids must exceed the 4096-element GPU threshold, or the GPU path is never exercised. `scripts/gpu_jobs.sh JOB` wraps the GPU runs with the lock and the guard.
- `cfd.nesl` sections a–e are the original scan-based kernels (kept for reproducibility). Sections f–l are the constant-depth rewrite: a truncated Green-function stencil per compact derivative, and unchecked gathers inside the time loop. They are exercised by the `drivers/*_{t,f,f6,r,h,p}.nesl` drivers and the `scripts/*_opt.jl` harness (`results/perf_tables_opt.txt`). They need vx-cpp built from the `nesl-slowdown-opt` branch of `~/nesl-mtp` (STOP_TIMER flush fix).
- Outputs go to `nesl/results/` (CSV, logs, `perf_tables.txt`, `summary.txt`). `nesl/build/` and `nesl/data/` are gitignored scratch.

## LaTeX

Build with `pdflatex` + `bibtex` in `LaTeX/`. Only `compact4_nonlinear_maxwell` has its `.bib` and compiled PDF tracked; the `.bib` files for the two older papers (`hom.bib`, `nlwave.bib`) are not in the repo. Numbers quoted in `compact4_nonlinear_maxwell.tex` come from MetaFD `results/` and `LaTeX/data/`, so keep them consistent when results change.
