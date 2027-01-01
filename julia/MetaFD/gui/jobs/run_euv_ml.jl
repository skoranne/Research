# Runner for solver `euv_ml_fdtd`: independent full-wave check of an EUV multilayer mirror (EUV page, server/euv_api.jl).
#   julia --project=julia/MetaFD gui/jobs/run_euv_ml.jl job.json result.json
# The planar stack is GRIDDED in the CW complex-field FDTD of src/euv_fdtd.jl (module EUVFDTD, read-only): every cap and
# multilayer layer is a gridded EUVFDTD.Layer (laminate sub-cell smoothing at the non-aligned interfaces, compact4,
# dispersion compensation, frequency pre-warp), the bottom TFSF/impedance plane sits in the substrate itself (its exact
# Γ is 0: a semi-infinite homogeneous substrate), so no multilayer physics is supplied analytically.  Lateral cell
# Lx = 4 h (4 cells, Bloch-periodic, the oblique incidence enters through kx); s and p are one batch (ny = 2).
# Compares r_s (E_y) and r_p (H_y; EUVFDTD's r_p convention) with
#   (1) the studio's Parratt recursion (passed in by the page: params.parratt),
#   (2) EUVFDTD.tmm_gamma (impedance recursion of src/euv_fdtd.jl, a third independent implementation),
# at each grid step h (params.h_nm), and the observed order / Richardson extrapolation.
# params (from POST /api/euv/fdtd_params): lambda_nm, theta_deg, layers [[n_re, n_im, d_nm] top->bottom], n_sub [re, im],
#   h_nm [list], parratt {rs, rp}; optional scheme (compact4|yee2), maxper, tol.
include(joinpath(@__DIR__, "lib", "solver_common.jl"))
job, out = load_job()
# no ensure_threads!(): the grid is tiny (4 × 2 × ~10³ cells); one thread is fastest, especially on a loaded host
using MetaFD, KernelAbstractions
include(joinpath(@__DIR__, "..", "..", "src", "euv_fdtd.jl"))
using .EUVFDTD

run_job(job, out) do R
    P = params(job)
    λ = param(job, "lambda_nm", 13.5); θ = param(job, "theta_deg", 6.0)
    Ls = get(P, "layers", Any[])
    isempty(Ls) && error("params.layers is empty (use POST /api/euv/fdtd_params)")
    ns = get(P, "n_sub", Any[1.0, 0.0]); nsub = complex(Float64(ns[1]), Float64(ns[2]))
    hs = Float64.(collect(get(P, "h_nm", Any[0.5, 0.25])))
    sch = Symbol(param(job, "scheme", "compact4"))
    maxper = param(job, "maxper", 800); tol = param(job, "tol", 1e-9)
    # gridded layers: top of the stack at z = 0, downward
    layers = EUVFDTD.Layer[]
    z = 0.0
    tm = Tuple{ComplexF64,Float64}[]
    for l in Ls
        n = complex(Float64(l[1]), Float64(l[2])); d = Float64(l[3])
        d > 0 || continue
        push!(layers, EUVFDTD.Layer(z - d, z, n^2)); push!(tm, (n^2, d))
        z -= d
    end
    total = -z
    # the "multilayer" below the gridded region is just more substrate: its exact reflection is 0
    mkprob(h) = EUVFDTD.EUVProblem(λ = λ, Lx = 4h, habs = 0.0, layers = layers, ml = [(nsub^2, 40.0)], eps_sub = nsub^2)
    incs = [EUVFDTD.Incidence(θ, 0.0, 1, 0), EUVFDTD.Incidence(θ, 0.0, 0, 1)]
    k0 = 2π / λ; kp = k0 * sind(θ)
    rs_t = EUVFDTD.tmm_gamma(1.0 + 0im, tm, nsub^2, k0, kp, :s)
    rp_t = -EUVFDTD.tmm_gamma(1.0 + 0im, tm, nsub^2, k0, kp, :p)
    pa = get(P, "parratt", Dict{String,Any}())
    rs_p = haskey(pa, "rs") ? complex(Float64(pa["rs"][1]), Float64(pa["rs"][2])) : NaN + 0im
    rp_p = haskey(pa, "rp") ? complex(Float64(pa["rp"][1]), Float64(pa["rp"][2])) : NaN + 0im
    progress(@sprintf("euv_ml_fdtd: %d gridded layers, %.2f nm thick, λ = %.4f nm, θ = %.2f°, scheme %s, h = %s",
                      length(layers), total, λ, θ, sch, join(hs, ", ")))
    note!(R, @sprintf("EUVFDTD.tmm_gamma (independent impedance recursion) vs studio Parratt: |Δr_s| = %.2e, |Δr_p| = %.2e",
                      abs(rs_t - rs_p), abs(rp_t - rp_p)))
    rows = Any[]
    for h in hs
        t = @elapsed (res, st) = EUVFDTD.solve_euv(CPU(), Float64, mkprob(h), incs; h = h, scheme = sch, tol = tol, maxper = maxper,
                                                  average = :box, npml = 16)       # the settings of the pinned validation table (guide, golden)
        rs = res[(1, 0, 0)][1]; rp = res[(2, 0, 0)][2]
        progress(@sprintf("h = %.4f: nz = %d, %.0f periods, %.1f s: R_s = %.6f (TMM %.6f), R_p = %.6f (TMM %.6f), |Δr| = %.2e / %.2e",
                          h, st.nz, st.info[:periods], t, abs2(rs), abs2(rs_t), abs2(rp), abs2(rp_t), abs(rs - rs_t), abs(rp - rp_t)))
        push!(rows, Dict{String,Any}("h_nm" => h, "nz" => st.nz, "periods" => st.info[:periods], "wall_s" => t,
                                     "rs" => [real(rs), imag(rs)], "rp" => [real(rp), imag(rp)], "Rs" => abs2(rs), "Rp" => abs2(rp),
                                     "err_rs" => abs(rs - rs_t), "err_rp" => abs(rp - rp_t),
                                     "err_Rs" => abs2(rs) - abs2(rs_t), "err_Rp" => abs2(rp) - abs2(rp_t),
                                     "conv_last" => isempty(st.info[:hist]) ? NaN : st.info[:hist][end]))
    end
    M = R["metrics"]
    last_ = rows[end]
    M["R_s_fdtd"] = last_["Rs"]; M["R_p_fdtd"] = last_["Rp"]; M["R"] = (last_["Rs"] + last_["Rp"]) / 2
    M["R_s_tmm"] = abs2(rs_t); M["R_p_tmm"] = abs2(rp_t); M["R_s_parratt"] = abs2(rs_p); M["R_p_parratt"] = abs2(rp_p)
    M["err_r_max"] = max(last_["err_rs"], last_["err_rp"])
    M["parratt_vs_euvtmm"] = max(abs(rs_t - rs_p), abs(rp_t - rp_p))
    if length(rows) >= 2
        e1 = max(rows[end-1]["err_rs"], rows[end-1]["err_rp"]); e2 = M["err_r_max"]
        ratio = rows[end-1]["h_nm"] / rows[end]["h_nm"]
        M["order"] = log(e1 / e2) / log(ratio)
        # Richardson (p = 2, interface-limited, summary.txt of scripts/61): r* = (4 r_h/2 − r_h)/3 for ratio 2
        p = 2.0; f = ratio^p
        rich(k) = (c1 = complex(rows[end-1][k]...); c2 = complex(rows[end][k]...); (f * c2 - c1) / (f - 1))
        M["err_r_richardson"] = max(abs(rich("rs") - rs_t), abs(rich("rp") - rp_t))
    end
    R["rows"] = rows
    R["spectra"] = Dict("x" => [r["h_nm"] for r in rows], "xlabel" => "grid step h (nm)",
                        "series" => Dict("err_rs" => [r["err_rs"] for r in rows], "err_rp" => [r["err_rp"] for r in rows]))
    note!(R, "Sharp interfaces only (the FDTD has no roughness model); the stack is gridded, the substrate is semi-infinite (CPML below).")
end
