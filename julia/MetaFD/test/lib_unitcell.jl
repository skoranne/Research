# Workloads for t_unitcell.jl / t_metalens.jl (src/unitcell.jl, src/metalens.jl) on the KernelAbstractions CPU
# backend, normally in a single-threaded child (see lib_ka.jl). Return plain Dicts.
using MetaFD, KernelAbstractions

const UC_LAMS = collect(0.50:0.02:0.70)
const UC_HS = [0.2, 0.4, 0.6, 0.8]

"max |t_FDTD - t_TMM| of full-width pillars (slabs) over H ∈ UC_HS and λ ∈ UC_LAMS (validation.txt section 1)"
function uc_slab_err(sch, res; T = Float64)
    L = CellLayout(res = res)
    r = run_cells(CPU(), T, L, fill(L.P, length(UC_HS)), UC_HS, 1 ./ UC_LAMS; scheme = sch)
    maximum(abs(r.t[k, m] - slab_trel(L, UC_HS[k], UC_LAMS[m])) for k in eachindex(UC_HS), m in eachindex(UC_LAMS)), r.tail
end

function uc_all(full::Bool)
    R = Dict{String, Any}()
    R["slab_compact4_30"], R["tail_30"] = uc_slab_err(:compact4, 30)
    R["slab_yee2_30"], _ = uc_slab_err(:yee2, 30)
    full && (R["slab_compact4_60"] = uc_slab_err(:compact4, 60)[1])
    L = CellLayout(res = 20); fs = 1 ./ UC_LAMS[1:3:end]
    R["batch"] = run_cells(CPU(), Float64, L, [0.1, 0.2, L.P], [0.5, 0.6, 0.4], fs).t
    R["solo"] = run_cells(CPU(), Float64, L, [0.2], [0.6], fs).t
    R["ref"] = run_cells(CPU(), Float64, L, [0.0], [0.0], fs).t
    R["solo32"] = run_cells(CPU(), Float32, L, [0.2], [0.6], fs).t
    R
end

"small full-wave lens: D = 6, f = 3 um, H = 0.84, widths from a run_cells library at the same resolution"
function ml_small_lens(res)
    λ = 0.6; f = 3.0; D = 6.0; H = 0.84
    L = CellLayout(res = res)
    wl = collect(0.05:0.015:0.26)
    lib = run_cells(CPU(), Float32, L, wl, fill(H, length(wl)), [1 / λ]).t[:, 1]
    M = round(Int, D / L.P); xs = [-D / 2 + (m - 0.5) * L.P for m in 1:M]
    ws = [wl[argmax(real.(lib .* cis(-lens_phase(x, f, λ))))] for x in xs]
    Ly = LensLayout(H = H, z_air = f + 2.0, res = res, margin = 1.5)
    rref = run_lens(CPU(), Float32, Ly, zeros(length(ws)), λ)
    r = run_lens(CPU(), Float32, Ly, ws, λ)
    m = focal_metrics(r, rref, Ly, λ, f)
    Dict("ws" => ws, "lib" => lib, "focal_distance" => m.focal_distance, "fwhm" => m.fwhm, "fwhm_dl" => m.fwhm_dl,
         "eff_focus" => m.eff_focus, "transmission" => m.transmission, "Iline" => m.Iline, "f" => f)
end
ml_all(full::Bool) = ml_small_lens(full ? 60 : 30)
