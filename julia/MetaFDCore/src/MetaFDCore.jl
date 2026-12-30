"""
MetaFDCore: the light core of MetaFD, the part that other packages (FWS) call.

* `compact.jl`        staggered / collocated compact (Padé) and explicit FD operators, Thomas + Sherman–Morrison
* `materials.jl`      Lorentz/Drude/critical-point/Debye poles, `Material`, SI units, laser sources, LiNbO3
* `cpml.jl`           CPML coefficient profile
* `fdtd3d.jl`         3D Maxwell FDTD (`FDTD3D`) with selectable operator, CPML, CN-ADE, χ2/χ3, Kottke `subpixel3d`
* `subgrid1d.jl`      `SubGrid1D`: 1D energy-conserving SBP-SAT space–time subgridding
* `fdtd_vv.jl`        `FDTDVV`: independent V&V tools (TMM, 2D FDFD, S-matrix invariants, Richardson, div H)
* `rf60ghz_radar.jl`  `RF60GHzRadar`: multiport network algebra, 60 GHz RF models

Dependencies are kept light: no CUDA (pass any KernelAbstractions backend, e.g. `CUDABackend()`), no plotting,
no ML/ODE packages. MetaFD depends on this package and re-exports it, so MetaFD code is unchanged.
"""
module MetaFDCore
using LinearAlgebra, Printf, Statistics
using KernelAbstractions

# Generic functions shared by all solvers; MetaFD's 1D/2D solvers add methods to them.
function step! end
function step_composed! end
function update_H! end
function electric_energy end
function magnetic_cross end

include("materials.jl")
include("compact.jl")
include("cpml.jl")
include("fdtd3d.jl")
include("subgrid1d.jl")
include("fdtd_vv.jl")
include("rf60ghz_radar.jl")

export STAGGERED, COLLOCATED2, StaggeredScheme, CollocatedScheme2, modified_wavenumber, modified_wavenumber2,
       stability_rho, TriFactor, staggered_derivative, collocated_d2
export Pole2, lorentz, drude, critical_point, Debye, Material, epsilon, epsilon_lambda, refindex, susceptibility,
       Units, time_unit, freq_norm, field_from_intensity, chi2_norm, chi3_norm, LaserLine, LASERS, LaserSource,
       envelope, waveform, lithium_niobate, sellmeier_LN, water_debye
export cpml_profile
export step!, step_composed!, update_H!, electric_energy, magnetic_cross
export FDTD3D, set_fields!, physical_energy, step_energy!, ade_dissipation, subpixel3d, ncells
export SubGrid1D, FDTDVV, RF60GHzRadar

# Top-level names of each moved file. MetaFD imports them so `MetaFD.x` keeps working, and the
# compatibility shims in julia/MetaFD/src make `include("src/fdtd3d.jl")` bring them into the includer.
const COMPACT_NAMES = (:StaggeredScheme, :STAGGERED, :CollocatedScheme2, :COLLOCATED2, :modified_wavenumber,
    :modified_wavenumber2, :stability_rho, :TriFactor, :thomas!, :solve!, :staggered_derivative, :collocated_d2)
const MATERIALS_NAMES = (:Pole2, :lorentz, :drude, :critical_point, :Debye, :Material, :susceptibility, :epsilon,
    :epsilon_lambda, :refindex, :C0, :EPS0, :ETA0, :Units, :time_unit, :freq_norm, :field_from_intensity, :chi2_norm,
    :chi3_norm, :LaserLine, :LASERS, :LaserSource, :envelope, :waveform, :lithium_niobate, :sellmeier_LN, :water_debye)
const FDTD3D_NAMES = (:KA3, :todev3, :AxisOp3, :_green_stencils3, :FDTD3D, :ncells, :wrapi, :wrapg, :sh3, :axidx,
    Symbol("deriv3!"), :lidx, Symbol("tri3!"), Symbol("dx_tri3!"), Symbol("dy_tri3!"), Symbol("dz_tri3!"),
    Symbol("combine3!"), Symbol("_cpml_apply!"), Symbol("updH_expl3!"), Symbol("curlH_expl3!"), :_gst_x, :_gst_y,
    :_gst_z, Symbol("updH_green3!"), Symbol("curlH_green3!"), :_pole_cn, Symbol("_ensure_cn!"), :lin_pmc_k,
    Symbol("ade_update!"), Symbol("lin_comp_val!"), Symbol("lin_comp!"), Symbol("constit_lin!"),
    Symbol("updE_lin_expl3!"), Symbol("updE_lin_green3!"), :interp_node, :interpT_comp, :node_law, :node_law_diag,
    Symbol("interp_nodes!"), Symbol("nl_nodes!"), Symbol("rhs_comp!"), Symbol("nl_rhs!"), Symbol("iter_comp!"),
    Symbol("nl_iter!"), Symbol("ade_all!"), Symbol("updH_cx3!"), Symbol("updH_cy3!"), Symbol("updH_cz3!"),
    Symbol("curlH_cx3!"), Symbol("curlH_cy3!"), Symbol("curlH_cz3!"), Symbol("deriv!"), Symbol("update_H!"),
    Symbol("curl_H!"), Symbol("constitutive!"), Symbol("plane_src!"), Symbol("_apply_src!"),
    Symbol("_advance_E_lin!"), Symbol("step!"), Symbol("step_composed!"), :coordsE, :coordsH, Symbol("set_fields!"),
    :en_comp, Symbol("energy_density!"), :electric_energy, :magnetic_cross, :physical_energy, Symbol("step_energy!"),
    :ade_dissipation, :subpixel3d, :cpml_profile)

"""
    import_names!(mod, names)

Import each `MetaFDCore` name in `names` into module `mod` unless `mod` already has that binding.
Used by the MetaFD compatibility shims (`include("src/fdtd3d.jl")` and friends).
"""
function import_names!(mod::Module, names)
    for n in names
        isdefined(mod, n) && getfield(mod, n) === getfield(@__MODULE__, n) && continue
        isdefined(mod, n) && @warn "MetaFDCore shim: $(n) already defined in $(mod); not importing"
        isdefined(mod, n) || Core.eval(mod, :(import MetaFDCore: $n))
    end
    nothing
end

end
