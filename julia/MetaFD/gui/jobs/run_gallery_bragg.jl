# Runner for solver `gallery_bragg`: the Kronos gallery Bragg mirror (air | (2.32 / 1.38) x 5, quarter-wave at 550 nm |
# glass 1.5) by the MetaFD 1D FDTD of src/gallery.jl, against the characteristic-matrix result.
#   julia --project=julia/MetaFD gui/jobs/run_gallery_bragg.jl job.json result.json
# params: h_nm (cell size), scheme (compact4 | yee2), subcell (cell-mean permittivity instead of a staircase)
include(joinpath(@__DIR__, "lib", "solver_common.jl"))
job, out = load_job()
using MetaFD
include(joinpath(@__DIR__, "..", "..", "src", "gallery.jl"))
using .KronosGallery

run_job(job, out) do R
    h = param(job, "h_nm", 2.0) * 1e-3; scheme = Symbol(string(param(job, "scheme", "compact4"))); sub = param(job, "subcell", true)
    scheme in (:compact4, :yee2) || error("scheme must be compact4 or yee2")
    0.00025 <= h <= 0.02 || error("h_nm must be between 0.25 and 20")
    r = bragg_fdtd(h = h, scheme = scheme, subcell = sub)
    i0 = argmin(abs.(r.λ .- 0.55))
    m = R["metrics"]
    m["R550"] = r.R[i0]; m["ratio"] = r.R[i0] / r.design.R0; m["max_dR"] = maximum(abs.(r.R .- r.Rtmm))
    m["max_RT1"] = maximum(abs.(r.R .+ r.T .- 1)); m["cells"] = r.cells; m["steps"] = r.steps; m["residual"] = r.residual
    R["spectra"] = Dict("x" => r.λ, "xlabel" => "λ (µm)", "series" => Dict("R" => r.R, "T" => r.T, "R_exact" => r.Rtmm, "T_exact" => r.Ttmm))
    note!(R, @sprintf("h = %g nm, %s, %s permittivity: %d cells, %d steps", 1e3h, scheme, sub ? "cell-mean" : "staircase", r.cells, r.steps))
    r.residual > 1e-3 && warn!(R, @sprintf("the field at the probes had not decayed at the end of the run (%.1e of its peak)", r.residual))
end
