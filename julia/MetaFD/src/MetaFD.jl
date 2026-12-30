"""
MetaFD — compact higher-order finite-difference tools for nonlinear / metamaterial
optics (Julia port and extension of the 2017-18 `Research/Simulation` codes).

* `kink.jl`       travelling-wave ODE of skoranne_nl_wave.tex (+ variants of aut_optics.ode)
* `compact.jl`    staggered / collocated compact (Padé) and explicit 2M-order FD operators
* `nlmaxwell1d.jl` 1D Yee + bi-Lorentz ADE + chi2/chi3 Kerr scheme with discrete energy
* `fdtd2d.jl`     2D TM_z FDTD with selectable spatial operator, CPML, KernelAbstractions (GPU/CPU)
* `unitcell.jl`   batched periodic unit cells (pillar library), slab TMM reference
* `metalens.jl`   full metalens simulation, focal-spot metrics
* `surrogate.jl`  MLP surrogate (Flux) for the pillar library
"""
module MetaFD
using LinearAlgebra, Printf, Statistics
using KernelAbstractions
using Adapt
using FFTW

# The operator, material and 3D-FDTD core lives in MetaFDCore (julia/MetaFDCore). MetaFD imports every
# name of the moved files so `MetaFD.x` and `using MetaFD` behave exactly as before.
import MetaFDCore
import MetaFDCore: step!, step_composed!, update_H!, electric_energy, magnetic_cross
for _n in (MetaFDCore.COMPACT_NAMES..., MetaFDCore.MATERIALS_NAMES..., :cpml_profile)
    @eval import MetaFDCore: $_n
end

include("kink.jl")
include("nlmaxwell1d.jl")
include("fdtd2d.jl")
include("unitcell.jl")
include("metalens.jl")

export KinkParams, RescaledKink, kink_rhs, kink_rhs!, kink_dim_rhs!, kink_equilibria, kink_lambda2,
       kink_bp, kink_lp, caseI, caseII_III, refractive_index2, omega0, bcoef
export STAGGERED, COLLOCATED2, modified_wavenumber, modified_wavenumber2, stability_rho, TriFactor,
       staggered_derivative, collocated_d2
export Pole2, lorentz, drude, critical_point, Debye, Material, epsilon, epsilon_lambda, refindex, Units, time_unit,
       freq_norm, field_from_intensity, chi2_norm, chi3_norm, LaserLine, LASERS, LaserSource, envelope, waveform,
       lithium_niobate, sellmeier_LN, water_debye, susceptibility
export NLMaxwell1D, set_state!, electric_energy, magnetic_cross
export LensLayout, lens_phase, lens_geometry, run_lens, focal_metrics, angular_spectrum
export CellLayout, cell_eps, run_cells, tmm_film, slab_trel, rect_eps!, layered_bg
export dft_accumulate!, record_line_avg!
export FDTD2D, step!, step_composed!, update_H!, update_E!, add_line_source!, YOSHIDA4, YOSHIDA6, todev
end
