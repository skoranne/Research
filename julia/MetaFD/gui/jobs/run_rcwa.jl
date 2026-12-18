# Runner for solver `rcwa_jl`: Julia anisotropic RCWA (src/spdc.jl, Li factorisation, diagonal anisotropic ε) for the
# linear R / T / A spectra and the SHG efficiency η/I by reciprocity (scripts/81_ln_design.jl `shg_eff`, validated against
# the 1D χ2 FDTD to 0.1-0.6 %).  Structure conversion: gui/jobs/lib/structure_rcwa.jl (rcwa_model).
#   julia --project=julia/MetaFD gui/jobs/run_rcwa.jl job.json result.json
# params: M (Fourier orders -M:M), lambda_min, lambda_max, points, refine (zoom on the η peak), shg (bool), nz (Gauss
#         points per nonlinear layer), film_ref (bool: also the unpatterned-film η at λ0 for the enhancement)
include(joinpath(@__DIR__, "lib", "solver_common.jl"))
job, out = load_job()
ensure_threads!()
include(joinpath(@__DIR__, "lib", "structure_rcwa.jl"))
using .StructureRCWA
const SPm = SPDC
BLAS.set_num_threads(1)

run_job(job, out) do R
    s = job["structure"]
    Mp = param(job, "M", -1)
    m = rcwa_model(s; M = Mp >= 0 ? Mp : nothing)
    append!(R["notes"], m.notes)
    S, o, χ = m.S, m.o, m.χ
    patterned = any(L -> !isempty(L.blocks), S.layers)
    λ0 = m.λ
    span = patterned ? 0.01 : 0.10
    a = param(job, "lambda_min", λ0 - span); b = param(job, "lambda_max", λ0 + span)
    npts = param(job, "points", patterned ? 41 : 41)
    want_shg = param(job, "shg", true) && m.nl_t > 0
    refine = param(job, "refine", patterned) && want_shg
    nz = param(job, "nz", 20)
    progress(@sprintf("rcwa_jl: %s, dim %d, M = %d (%d orders), %d layers, λ0 = %.5f µm, %d threads", m.ptype, S.dim, m.M,
                      length(o), length(S.layers), λ0, Threads.nthreads()))
    m.nl_t > 0 || note!(R, "no χ2-active (LiNbO3, nonlinear) layer: linear spectra only")

    function point(λ)
        sp = SPm.pump_solution(S, o, λ, m.side, m.pol; θ = m.θ, φ = m.φ)
        Rr, Tt, _, _ = order_flux(sp)
        η = (NaN, NaN, NaN)
        if want_shg
            tot, ch = shg_eff(S, o, λ, χ; M = m.M, side_in = m.side, pol = m.pol, θ = m.θ, φ = m.φ, nz, sp)
            top = sum((c.ηI for c in ch if c.side === :top); init = 0.0)
            η = (tot, top, tot - top)
        end
        (λ = λ, R = Rr, T = Tt, η = η)
    end
    t1 = time()
    p0 = point(λ0)
    progress(@sprintf("one wavelength point: %.2f s (R = %.4f, T = %.4f, η/I = %.4e cm²/W)", time() - t1, p0.R, p0.T, p0.η[1]))
    λs = collect(range(a, b, length = npts))
    pts = Any[]
    append!(pts, tmap(point, λs))
    progress(@sprintf("coarse spectrum: %d points done", npts))
    if refine
        w = 2 * (λs[2] - λs[1])
        for lev in 1:6
            ηv = [p.η[1] for p in pts]; λv = [p.λ for p in pts]; pr = sortperm(λv)
            c = λv[pr][argmax(ηv[pr])]
            new = collect(range(c - w, c + w, length = 41))
            append!(pts, tmap(point, new))
            sort!(pts; by = p -> p.λ)
            fw = fwhm_interp([p.λ for p in pts], [p.η[1] for p in pts])
            st = 2w / 40
            progress(@sprintf("refine %d: peak near %.6f µm, FWHM(η) %.4f nm, step %.4f nm", lev, c, fw * 1e3, st * 1e3))
            (isfinite(fw) && fw >= 8st) && break
            w = isfinite(fw) ? max(2fw, 3st) : w / 4
        end
    end
    sort!(pts; by = p -> p.λ)
    λv = [p.λ for p in pts]
    ser = Dict{String,Any}("R" => [p.R for p in pts], "T" => [p.T for p in pts], "A" => [1 - p.R - p.T for p in pts])
    if want_shg
        ser["eta_shg_cm2_W"] = [p.η[1] for p in pts]
        ser["eta_shg_top_cm2_W"] = [p.η[2] for p in pts]
        ser["eta_shg_bottom_cm2_W"] = [p.η[3] for p in pts]
    end
    R["spectra"] = Dict{String,Any}("x" => λv, "xlabel" => "λ (µm)", "series" => ser)
    M_ = R["metrics"]
    M_["R"] = p0.R; M_["T"] = p0.T; M_["A"] = 1 - p0.R - p0.T
    if want_shg
        M_["eta_shg_cm2_W"] = p0.η[1]; M_["eta_shg_top_cm2_W"] = p0.η[2]; M_["eta_shg_bottom_cm2_W"] = p0.η[3]
        ηv = ser["eta_shg_cm2_W"]; i = argmax(ηv)
        M_["eta_shg_peak_cm2_W"] = ηv[i]
        if patterned && 1 < i < length(ηv)
            M_["lambda_res_um"] = λv[i]
            fw = fwhm_interp(λv, ηv)
            isfinite(fw) && (M_["Q"] = λv[i] / (fw / sqrt(sqrt(2) - 1)))     # η ∝ |L|² of a Lorentzian L
            isfinite(fw) || warn!(R, "η peak half-maximum not inside the window: widen lambda_min / lambda_max for Q")
        elseif patterned
            warn!(R, "η maximum at the edge of the λ window (no resonance found inside it)")
        end
        if patterned && param(job, "film_ref", true)
            mf = rcwa_model(film_twin(s); M = 0)
            ηf = shg_eff(mf.S, mf.o, λ0, mf.χ; M = 0, side_in = mf.side, pol = mf.pol, θ = mf.θ, φ = mf.φ)[1]
            M_["eta_film_cm2_W"] = ηf
            M_["film_enhancement"] = p0.η[1] / ηf
        end
        note!(R, "η/I = P_SH/(P_FF I_FF) by reciprocity (RCWA reverse fields, P(2ω) = ε0 (χ/2) E E), summed over all propagating SH channels; χ = 3m LiNbO3 tensor (lab frame)")
    end
    if patterned && !want_shg
        i = argmax(ser["R"]); 1 < i < length(λv) && (M_["lambda_res_um"] = λv[i])
    end
    M_["orders"] = length(o)
    R["model"] = Dict("dim" => S.dim, "M" => m.M, "orders" => length(o), "layers" => length(S.layers),
                      "Lx_um" => S.Lx, "Ly_um" => S.Ly, "points" => length(λv))
    note!(R, @sprintf("RCWA: %d orders (M = %d), Li factorisation, %d spectral points", length(o), m.M, length(λv)))
end
