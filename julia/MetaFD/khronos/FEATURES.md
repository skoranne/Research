# Khronos.jl feature inventory

Khronos.jl is Meta's open-source Julia GPU FDTD (`github.com/facebookresearch/Khronos.jl`). It is not the
commercial Kronos solver.

- Commit read: `f8371f1f124dfa4a9c6cbe09bfa51da7ecf2d918` (2026-04-09, "Revamp (#23)"), `Project.toml` version 0.2.0.
- Checkout: `/scratch1/skoranne/khronos/Khronos.jl` on spark-bc08. All paths below are relative to it.
- Method: read from the source. "Not found" means a search of `src/` found no implementation.
  Items marked **ran here** were exercised by `bragg_khronos.jl` or its debug runs (Julia 1.10.14).
  Everything else is a statement about what the code contains, not a test result.

## Summary table

| Area | Present | Where | Notes |
|---|---|---|---|
| 3D | yes | `src/DataStructures.jl` (`ThreeD`), `src/Kernels/` | **ran here** |
| 2D TE / TM | yes | `src/Simulation.jl` `get_sim_dims`, `src/DataStructures.jl` (`TwoD_TE`, `TwoD_TM`) | selected when `cell_size[3] == 0`; polarisation taken from the source components |
| 1D | not found | | a 1D problem has to be run as a thin 3D (or 2D) column |
| Cylindrical | no | `src/DataStructures.jl:55` | type declared, comment "Not yet implemented" |
| PML | yes | `src/Boundaries.jl`, `src/Kernels/Helpers.jl` | graded-σ PML with auxiliary U/W fields, quadratic profile, target 1e-15; the κ and α arrays are declared "currently not used", so it is not a CPML. **ran here** |
| Adiabatic absorber | yes | `src/Boundaries.jl` (`Absorber`), `src/Geometry.jl` `_apply_absorbers!` | polynomial conductivity ramp |
| Periodic | yes | `src/Chunking.jl` `_add_periodic_connections!` | halo wrap-around. **ran here** |
| Bloch | yes | `src/Chunking.jl` (phase factor), `src/Fields.jl:139-153` (complex fields) | `Bloch(k = …)` per axis |
| PEC / PMC walls | types only | `src/DataStructures.jl:161-162`, `src/Boundaries.jl:105` | `PECBoundary` and `PMCBoundary` are exported, but the only code that reads them sets the PML thickness of that face to zero. No PMC update was found. A face without PML ends in zero-valued ghost cells (`src/Fields.jl`) |
| Symmetry planes | field only | `src/DataStructures.jl:726` | `symmetry` is declared on the simulation and read nowhere in `src/` |
| Plane wave | yes | `src/Sources/SpatialSources.jl` `PlaneWaveSource` | electric and magnetic current sheets, oblique incidence through `k_vector`. **ran here** |
| Gaussian beam | yes | `src/Sources/SpatialSources.jl` `GaussianBeamSource` | |
| Mode source | yes | `src/Sources/SpatialSources.jl` `ModeSource`, `src/Mode.jl` | mode profiles from VectorModesolver.jl, injected as an equivalent source |
| Dipole / point source | yes | `src/Sources/SpatialSources.jl` `UniformSource` | zero size gives a point source (`examples/dipole.jl`) |
| TFSF | yes | `src/Sources/SpatialSources.jl` `TFSFSource` | six equivalent-source faces; not exported, used in `examples/pec_sphere_rcs.jl` |
| Equivalent source from given E and H | yes | `src/Sources/SpatialSources.jl` `EquivalentSource` | |
| Custom current source | stub | `src/Sources/SpatialSources.jl:268` | body is `# TODO` |
| Time profiles | yes | `src/Sources/TimeSources.jl` | `ContinuousWaveSource`, `GaussianPulseSource`, `CustomSource` |
| DFT field monitor | yes | `src/Monitors/Monitors.jl` `DFTMonitor` | one field component per monitor, point to volume. **ran here** |
| Flux monitor | yes | `src/Monitors/FluxMonitor.jl` `FluxMonitor`, `get_flux` | four internal DFT monitors. No equivalent of MEEP's `load_minus_flux_data` was found. **ran here** |
| Mode decomposition | yes | `src/Monitors/ModeMonitor.jl` `ModeMonitor`, `compute_mode_amplitudes` | forward and backward amplitudes |
| Near-to-far field | yes | `src/Monitors/Near2Far.jl` `Near2FarMonitor` | Green-function projection, optional layered-medium projection (`LayerStack`) |
| Diffraction orders | yes | `src/Monitors/DiffractionMonitor.jl` `get_diffraction_efficiencies` | |
| Time monitor | yes | `src/Monitors/Monitors.jl` `TimeMonitor` | copies values to the host every step; no example or test in the checkout uses it |
| Lorentz / Drude dispersion | yes | `src/Susceptibility.jl`, `src/Kernels/Dispersive.jl` | ADE, electric poles only |
| Magnetic dispersion | not found | | |
| Anisotropic ε and μ | diagonal only | `src/DataStructures.jl` `Material` (`εx`, `εy`, `εz`, `μx`, …) | off-diagonal fields exist on `Material`, but `src/Fields.jl:96` and `src/Simulation.jl:39` say off-diagonal terms are not handled |
| Conductivity | yes | `Material` `σD`, `σB` | electric and magnetic |
| χ3 (Kerr) | yes | `src/Kernels/Dispersive.jl` `_chi3_correction_kernel!` | applied after the E update as `E / (1 + χ3 |E|²)` |
| χ2 | not found | | |
| Subpixel smoothing | yes | `src/Geometry.jl` `_apply_subpixel_smoothing!` | `NoSmoothing` (default), `VolumeAveraging`, `AnisotropicSmoothing`; 3D only. The anisotropic mode has its two averages swapped, see below. **ran here** |
| Geometry primitives | yes | `src/Geometry.jl`, GeometryPrimitives.jl | `Cuboid`, `Ball`, `Cylinder`, `Prism` appear in examples and tests |
| GDS-II import | yes | `src/GDS.jl` `read_gds`, `gds_to_objects` | polygons extruded between `z_min` and `z_max` per layer |
| Non-uniform grid | partial | `src/Geometry.jl:368`, `src/Kernels/Helpers.jl:281` | vector spacings are handled in places; `README.md` lists "Uniform gridding" as a current limitation |
| Float32 / Float64 | yes | `src/load_deps.jl` `choose_backend` | chosen per run. Float64 **ran here** |
| CUDA backend | yes | `src/load_deps.jl`, `src/Kernels/CUDAKernels.jl` | hand-written CUDA kernels plus CUDA-graph replay after the sources end. **ran here**, see item 1 below |
| Metal backend | yes | `src/load_deps.jl` `MetalDevice` | |
| CPU backend | yes | `src/load_deps.jl` `CPUDevice` | KernelAbstractions kernels. **ran here** |
| AMD / Intel GPUs | not found | `src/load_deps.jl:14` | `AMDDevice` is declared with no `choose_backend` method; no oneAPI code. `README.md` lists both |
| Multi-GPU, MPI | yes | `src/Distributed.jl`, `src/Chunking.jl` | MPI ranks with NCCL or host-staged halo exchange. `test/test_mpi.jl` is not part of `test/runtests.jl` |
| Batched runs on one GPU | yes | `src/Batch.jl` `run_batch`, `run_batch_concurrent` | |
| Adjoint / inverse design | yes | `src/Adjoint/` | design regions, filters and projections, eigenmode and Fourier-field objectives, ChainRules `rrule`; `examples/waveguide_bend_inverse_design.jl` |
| GUI | not found | | |
| Plotting | yes | `src/Visualization.jl` | CairoMakie: `plot2D`, `plot_monitor`, `plot_source`, `plot_timesource`, geometry slices |
| Python interface | yes | `python/khronos/meep/` | MEEP-style API. Symmetries are "stored but NOT enforced" (`python/khronos/meep/simulation.py:46`); `perfect_electric_conductor` is `D_conductivity = 1e7` (`geom.py:334`) |
| Docs | yes | `docs/` | five Markdown files: installation, Julia API, Python API, examples, roadmap |
| Examples | yes | `examples/` | 28 Julia scripts |
| Tests | yes | `test/runtests.jl`, `.github/workflows/ci.yml` | `runtests.jl` includes 16 test files; the adjoint and MPI test files in `test/` are not among them |
| Benchmarks | yes | `benchmark/` | ten cases with stored rates in YAML |

## Behaviour seen at this commit

These came out of running the Bragg mirror (`bragg_khronos.jl`) and small debug cases on spark-bc08 with the
CPU backend, Float64. The CUDA backend was run for the Bragg mirror only (item 1).

1. **CUDA-graph replay after the sources end gave wrong results on both backends.**
   Once the sources are off, `step!` (`src/Kernels/Kernels.jl`) calls `_try_capture_graphs!`, which first
   runs one full field step that advances neither the clock nor the monitors, and does not check the backend.
   - CPU backend, on a machine with a working CUDA.jl: the capture reports success, and every later step
     replays an empty graph. The fields freeze while the monitors keep accumulating.
   - CUDA backend: R + T − 1 for the Bragg mirror was 1.0e-1, 5.1e-2 and 2.2e-2 at 125, 250 and 500 cells/um,
     against 4.2e-3, 1.0e-3 and 3.1e-4 from the CPU backend with graphs off. The error halves with the time
     step, which fits the one unclocked step.
   - `KHRONOS_CUDA_GRAPHS=0` switches the replay off. That is confirmed on the CPU backend. The CUDA run
     with it off was still waiting for the GPU lock when this was written, so it is not confirmed there.
2. **Periodic faces with the default chunking were unstable.** With `Periodic()` in x and y and PML in z the
   default plan splits the column into three chunks (interior and two PML slabs). The fields then grew
   without bound (above 1e34 by t = 8), for 4 and for 16 transverse cells. `num_chunks = 1` gives a stable run.
3. **`AnisotropicSmoothing()` has its two averages swapped.** In `_smooth_component_yrange!`
   (`src/Geometry.jl`) a component parallel to the interface gets the harmonic mean of ε and the normal
   component gets the arithmetic mean; the Farjadpour scheme the docstring cites is the other way round.
   For the Bragg mirror, where E is parallel to every interface, `VolumeAveraging()` is the correct average.
   max|R − R_exact| over 0.40 to 0.75 um, 3 um PML:

   | cells/um | `VolumeAveraging` | `AnisotropicSmoothing` | `NoSmoothing` |
   |---|---|---|---|
   | 125 | 5.35e-2 | 2.54e-1 | 1.35e-1 |
   | 250 | 1.17e-2 | 1.15e-1 | 1.06e-1 |
   | 500 | 3.09e-3 | 5.42e-2 | 2.47e-2 |

   Only `VolumeAveraging` converges at second order. Subpixel smoothing is skipped with a warning in 2D.
4. **The PML reflects at the 1e-2 to 1e-4 level and the reflection falls only linearly with the cell size.**
   Echo of a normally incident pulse (centre 550 nm) from a vacuum PML, relative to the incident peak:

   | PML thickness | 125 cells/um | 250 cells/um |
   |---|---|---|
   | 0.48 um | 1.1e-2 | 4.9e-3 |
   | 0.96 um | 4.9e-4 | 2.1e-4 |
   | 1.44 um | 1.4e-4 | 6.1e-5 |

   Measured as the difference to the same column with a 2.88 um PML. In the Bragg mirror a 0.5 um PML
   (the thickness of the MEEP reference) puts a ripple on R: R(550 nm) is 97.22 %, 97.91 % and 98.23 % at
   125, 250 and 500 cells/um against 98.53 % exact. With 3 um it is 98.51 %, 98.53 % and 98.53 %.
5. **`FluxMonitor` pairs E and H half a cell apart**, and how many planes it averages depends on where the
   plane falls in the grid (`get_flux`, `src/Monitors/FluxMonitor.jl`). Two monitors in the same vacuum run
   differed by up to 4e-3 at 125 cells/um. Normalising each monitor by its own empty run removes that part;
   R + T − 1 was then 4.2e-3, 1.0e-3 and 3.1e-4 at 125, 250 and 500 cells/um.
6. **`PlaneWaveSource` with `k_vector` along the negative plane normal radiates nothing**
   (`src/Sources/SpatialSources.jl:462`: the aligned case is only recognised for a dot product of exactly +1).
7. **`GaussianPulseSource` cuts the pulse off early.** The peak sits at about half the cutoff time and the
   sources are switched off at the cutoff time (`src/Sources/TimeSources.jl`, `step!`), so by those formulas the default
   `cutoff_scale = 5` starts the pulse at 3 % to 4 % of its peak. `cutoff_scale = 10` was used.
8. **Monitors are decimated automatically** (`auto_decimate!` in `src/Monitors/Monitors.jl`): the DFT was
   updated every 38th step at 125 cells/um. Setting `decimation = 2` by hand changed R(550 nm) by 1.5e-6.
9. **Loading the package on Linux prints a Metal.jl error** (`Metal.jl is only supported on macOS`), because
   `src/load_deps.jl` loads Metal unconditionally. The run continues.
