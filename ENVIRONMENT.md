# Machines and tools

What is installed where, how to start each tool, and the rules on the shared machine.
What to run for a given result is in `RUNNING.md`; the test rules are in `julia/MetaFD/test/TESTING.md`.
Versions were read from the machines on 2026-12-26. "Not needed" means that no step in this repository uses the tool there.

## 1. Machines

| Name | Hardware | System | Used for |
|---|---|---|---|
| Mac | Intel i9-9880H, 8 cores, 64 GB, no CUDA GPU | macOS 26.7 | editing, tests, Studio, layout, Verilog, papers, 2D runs |
| spark (`spark-bc08.local`) | NVIDIA GB10, aarch64, 20 cores, 121 GB shared by CPU and GPU | Ubuntu 24.04, driver 580 | GPU runs, MEEP, FMMAX, Khronos.jl, NESL/VCODE |
| x86 node (address in `julia/MetaFD/README.md`) | x86_64 | Linux | PALACE and XPPAUT containers; reached by ssh **from spark** |

spark and the x86 node are shared with other people and jobs. Log in with an ssh key; no password or token belongs in this repository, which is public.

## 2. Tools

| Tool | Mac | spark | Used by |
|---|---|---|---|
| Julia (juliaup) | 1.13.5 | 1.13.4, and 1.10.14 for Khronos.jl | everything |
| Python 3 with gdstk 1.0, numpy, matplotlib | 3.9 | not usable: no gdstk, and matplotlib fails with the installed NumPy 2.4 | `billiard_pic/`, `epic_ocs/` |
| KLayout | 0.28.5 | 0.28.16 | design rules, `epic_ocs/` |
| Icarus Verilog, Yosys | 11.0, 0.35 | not needed | `98_billiard_pic.jl rtl chip`, `test/t_billiard_{asic,quad,device,tool}.jl` (skipped without them) |
| C compiler (`cc`) | Apple clang | gcc | driver in `billiard_pic/asic`, example in `billiard_pic/sim`, `test/t_billiard_{asic,device,tool}.jl` |
| TeX Live | 2022 | not needed | papers |
| gnuplot | 5.4 | installed | old figures in `Simulation/` |
| GitHub CLI `gh` | 2.105 | not needed | pull requests |
| SBCL, CMU NESL, vx-cpp | not needed | SBCL 2.2.9; tree `~/GITHUB/nesl` | `nesl/` |
| MEEP 1.36 | not needed | conda environment `pymeep` | `julia/MetaFD/meep/` |
| FMMAX 0.11 | not needed | `~/venvs/fmmax` | Studio, `euv_bench/` |
| Khronos.jl | not needed | `/scratch1/skoranne/khronos` | `julia/MetaFD/khronos/` |
| PALACE 0.14, gmsh | not needed | on the x86 node | `julia/MetaFD/palace/`, Studio |
| XPPAUT | not needed | on the x86 node | `julia/MetaFD/xpp/` |

ngspice, for `epic_ocs/`, runs on spark in the Docker image `hpretl/iic-osic-tools`; see `epic_ocs/REPRODUCE.txt`.

## 3. Set up a new machine

```sh
curl -fsSL https://install.julialang.org | sh        # juliaup; then: juliaup add 1.13 && juliaup default 1.13
git clone git@github.com:skoranne/Research.git && cd Research
cd julia/MetaFD
julia --project=. -e 'using Pkg; Pkg.instantiate()'                      # core package
julia --project=gui -e 'using Pkg; Pkg.instantiate()'                    # Studio
julia --project=../BilliardRef -e 'using Pkg; Pkg.instantiate()'         # only for the DynamicalBilliards.jl reference
python3 -m pip install gdstk numpy matplotlib                            # only for layout
```

`billiard_pic/check_layout.py` looks for KLayout in `/Applications/KLayout/klayout.app/Contents/MacOS/klayout`. Elsewhere:

```sh
export KLAYOUT=/usr/bin/klayout
```

Check the installation with one short test:

```sh
cd julia/MetaFD && julia -t auto --project=. test/runtests.jl compact
```

## 4. Tools on the Mac

| Task | Command, from the repository root |
|---|---|
| Studio | `./start_gui.sh` (also `status`, `log`, `stop`, `restart`), http://127.0.0.1:8790/ |
| All tests, before each commit | `tools/test_all.sh` (20 to 35 min) |
| Tests of one area | `cd julia/MetaFD && julia -t auto --project=. test/runtests.jl billiard_pic` |
| Mutations whose name contains a text | `cd julia/MetaFD && julia --project=. test/mutation.jl "billiard chip"` |
| Validation script | `cd julia/MetaFD && julia -t auto --project=. scripts/NN_name.jl SECTION` |
| Simulated device key, command line | `julia billiard_pic/bk_sim.jl` (`help`, `quick`) |
| Paper | `cd LaTeX && pdflatex NAME && bibtex NAME && pdflatex NAME && pdflatex NAME` |
| Film on the billiard paper (Manim, on spark) | `video/billiards/README.md`; wave frames first: `julia -t 4 --project=julia/MetaFD julia/MetaFD/scripts/99_billiard_video.jl` |

Billiard chip, in this order because each step reads files of earlier ones:

```sh
cd julia/MetaFD
julia -t auto --project=. scripts/96_billiard.jl horizon lyapunov uniform light precision predict sts apsk poster
julia -t auto --project=. scripts/97_billiard_wave.jl ports            # 5 to 15 min; then exact raywave levels gain entropy kerr nist keyflip field
julia -t auto --project=. scripts/98_billiard_pic.jl walls spec
julia -t auto --project=. scripts/96_billiard.jl memory                # reads the loss found by `walls`
(cd ../../billiard_pic && python3 gen_billiard.py && python3 check_layout.py out/billiard --plant && python3 draw_layout.py out/billiard ../LaTeX/billiards_layout)
(cd ../../billiard_pic && python3 gen_quad.py && python3 check_layout.py out/quad --plant && python3 draw_layout.py out/quad ../LaTeX/billiards_quad)
julia -t auto --project=. scripts/98_billiard_pic.jl parts hybrid fine tolerance heater layer rtl devices
# the 3D parts, on spark: section 5
julia -t auto --project=. scripts/98_billiard_pic.jl budget corners
# device key: 80 cavities, 2 to 5 min each with 2 threads (results are in git); run several ranges side by side
julia -t 2 --project=. scripts/98_billiard_pic.jl copies s0 1 1          # also s5, s10, s20 1 16; shape 1 13; rough2 1 12; rough4 1 6
julia -t auto --project=. scripts/98_billiard_pic.jl sense key
julia -t 3 --project=. scripts/98_billiard_pic.jl lockruns 1             # also 0 to 8, about 20 min each, results in git
julia -t auto --project=. scripts/98_billiard_pic.jl lock
julia ../../billiard_pic/asic/gen_regs.jl                                # after a change of asic/regs.toml
julia -t auto --project=. scripts/98_billiard_pic.jl roms quad           # tables of the control chip, four cavities; 30 s
julia -t auto --project=. scripts/98_billiard_pic.jl oracle              # what the misfit tells a host that may try helper data; 30 s
julia --project=. scripts/98_billiard_pic.jl chip                        # C driver, control chip and photonic chip together; 6 to 10 min
julia --project=. scripts/98_billiard_pic.jl tool                        # session at the command line, quoted in paper and data sheet; some minutes
for s in 96_billiard 97_billiard_wave 98_billiard_pic; do julia --project=. scripts/$s.jl tex; done
```

The machine has 8 cores. Two jobs with 4 threads each are the practical limit; `-t auto` takes all of them.

## 5. Running on spark

Copy the code to a folder of your own. Do not run in `/scratch1/skoranne/RESEARCH_MM/Research`, which is an older checkout with changes of its own.

```sh
H=spark-bc08.local; D=/scratch1/skoranne/RESEARCH_MM/<your folder>
rsync -a --exclude results --exclude gui/runs julia/MetaFD/ $H:$D/julia/MetaFD/
ssh $H
```

Julia is not in the search path of a non-interactive shell there:

```sh
export PATH=$HOME/.juliaup/bin:$PATH
```

A GPU job:

```sh
cd $D/julia/MetaFD
flock /tmp/metafd_gpu.lock timeout 5400 ./scripts/guard.sh 25 julia -t 4 --project=. scripts/99_billiard_pic3d.jl crossing
```

A long CPU job that survives the end of the ssh session:

```sh
nohup nice julia -t 5 --project=. scripts/99_billiard_pic3d.jl oblique cpu > ../../obl.log 2>&1 < /dev/null &
```

Copy the results back:

```sh
rsync -a "$H:$D/julia/MetaFD/results/billiard/*pic3d*" julia/MetaFD/results/billiard/
```

Rules:

- Every GPU job goes under the lock `/tmp/metafd_gpu.lock`, under `guard.sh 25` and under `timeout`. The guard stops the job when less than 25 GB are free; do not lower it. It is Linux-only.
- Take the lock for one section at a time, so that others get their turn.
- A job that holds the lock must not call `flock` on it again in a child; it would wait for itself.
- `timeout` inside `flock` does not count the time spent waiting for the lock.
- Stop only processes that you started, by their number. `pkill -f NAME` in an ssh command also matches the shell that runs it.
- See who holds the lock with `lslocks | grep metafd_gpu`, and the load with `nvidia-smi` and `free -g`.

### Reference solvers

| Solver | Command on spark |
|---|---|
| MEEP | `~/miniconda3/envs/pymeep/bin/python meep/billiard3d_meep.py bend 2 30` (one CPU core, no MPI) |
| Khronos.jl | Julia 1.10 with the environment `env110` and the depot `depot` in `/scratch1/skoranne/khronos`; the full command is in the head of `khronos/bragg_khronos.jl`, with a warning about its GPU mode |
| PALACE | `gui/jobs/run_palace.py` and `palace/bragg_palace.py` start it on the x86 node; `PALACE_SIF` and `PALACE_APPTAINER` name the container and `apptainer` |
| XPPAUT | on the x86 node: `apptainer run xppauto.sif case.ode -silent -outfile out.dat` |
| FMMAX | `~/venvs/fmmax/bin/python`, see `gui/jobs/run_fmmax.py` |

### NESL and VCODE

```sh
export NESL_HOME=/scratch1/skoranne/fdtdopt_builds/r2      # the build validated for the 3D kernel yee3d.nesl
```

- `nesl/scripts/yee3d.jl` uses `NESL_HOME`; its default is `~/GITHUB/nesl`. `julia/MetaFD/gui/data/nesl/yee3d.json` lists which builds are good.
- The older scripts (`common.jl`, `neslc.sh`, `stats_*_job.sh`) look in `~/nesl-mtp`. **That folder no longer exists on spark.** For `neslc.sh` set `NESL=~/GITHUB/nesl/cmu-nesl`. The others have the path written in and must be edited, and the `*_opt` drivers need the branch `nesl-slowdown-opt` of that tree.

## 6. Environment variables

| Variable | Meaning |
|---|---|
| `MF_TEST_TIER`, `MS_TEST_TIER` | test tier of core (`fast`, `full`, `gpu`) and Studio (`fast`, `full`, `remote`) |
| `MF_UPDATE_GOLDEN=1`, `MS_UPDATE_GOLDEN=1` | rewrite the golden values; only on purpose, with the reason in the commit message |
| `PORT` | port of the Studio, default 8790 |
| `KLAYOUT` | path of the KLayout program |
| `NESL_HOME`, `NESL`, `SBCL` | NESL tree, compiler folder, Lisp |
| `PALACE_SIF`, `PALACE_APPTAINER` | container and `apptainer` on the x86 node |
| `GKSwstype=100` | plots without a display; the scripts set it themselves |

## 7. When something fails

| Symptom | Cause and remedy |
|---|---|
| Studio does not answer | run `./start_gui.sh` again; `./start_gui.sh log` shows why |
| `julia: command not found` under `flock` or ssh | set `PATH` as in section 5 |
| exit code 99, `GUARD: MemAvailable` | less than 25 GB free on spark: wait or make the grid coarser |
| `hz must divide half the film` | choose `hz` so that 0.25 um is a multiple of it, for example 0.05, 0.25/6, 0.03125 |
| `cache_ports.jld2` missing | not in git; run `97_billiard_wave.jl ports` |
| GPU section runs on the CPU | `CUDA.functional()` is false; expected on the Mac |
| a golden test fails after an intended change | read `TESTING.md` first, then use the update variable |
