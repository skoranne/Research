# Shared physics modules (add-on files of MetaFD, light dependencies only: LinearAlgebra, FFTW, Printf).
# Included once here; other server files refer to them as VQ, VC, SP, RC.
using FFTW
include(joinpath(METAFD_ROOT, "src", "vacuumqed.jl"))
include(joinpath(METAFD_ROOT, "src", "vacuumcell.jl"))
include(joinpath(METAFD_ROOT, "src", "spdc.jl"))
const VQ = VacuumQED
const VC = VacuumCell
const SP = SPDC
const RC = SPDC.RCWA

const DEFAULT_STRUCTURE = Dict{String,Any}(
    "schema" => "metafd-structure/1",
    "name" => "LN dimer quasi-BIC (recommended SHG / SPDC design)",
    "source" => Dict{String,Any}("lambda_um" => 1.55, "pol" => "y", "theta_deg" => 0, "phi_deg" => 0, "side" => "top",
                                 "intensity_W_cm2" => 1.0e6, "kind" => "cw"),
    "superstrate" => "air", "substrate" => "SiO2",
    "layers" => Any[Dict{String,Any}("name" => "LN film", "material" => "LiNbO3", "thickness_um" => 0.3, "patterned" => true, "nonlinear" => true)],
    "pattern" => Dict{String,Any}("type" => "dimer_grating", "period_um" => [0.91659, 0.91659], "etch_um" => 0.3,
                                  "fill" => 0.7, "alpha" => 0.15, "shape" => "circle", "w_um" => 0.4, "d_um" => 0.4, "rot_deg" => 0,
                                  "lens" => Dict{String,Any}("D_um" => 20, "f_um" => 10, "widths_um" => Any[], "harmonic" => "SH")),
    "sheets" => Any[],
    "crystal" => Dict{String,Any}("c_axis" => "y", "d33_pm_V" => 25.2, "d31_pm_V" => 4.4, "d22_pm_V" => 2.1),
    "loss_Q" => 2000)

const STRUCT_DIR = joinpath(RUNS_ROOT, "structures")
route!("GET", "/api/structure/default", q -> Dict("structure" => DEFAULT_STRUCTURE))
route!("GET", "/api/structure/list", q -> Dict("names" => isdir(STRUCT_DIR) ? sort!([splitext(f)[1] for f in readdir(STRUCT_DIR) if endswith(f, ".json")]) : String[]))
route!("GET", "/api/structure/load", function (q)
    n = get(q, "name", ""); occursin(r"^[\w .+-]+$", n) || throw(ApiError(400, "bad name"))
    p = joinpath(STRUCT_DIR, n * ".json"); isfile(p) || throw(ApiError(404, "no structure $(n)"))
    Dict("structure" => JSON.parsefile(p))
end)
route!("POST", "/api/structure/save", function (q, b)
    s = b isa AbstractDict ? get(b, "structure", nothing) : nothing
    s isa AbstractDict || throw(ApiError(400, "structure missing"))
    n = getstr(s, "name", "unnamed"); n = replace(n, r"[^\w .+-]" => "_")
    mkpath(STRUCT_DIR); open(io -> JSON.print(io, s, 2), joinpath(STRUCT_DIR, n * ".json"), "w")
    Dict("saved" => n)
end)
