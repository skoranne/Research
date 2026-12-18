# Runner for solver `metafd_nl1d`: 1D χ2 FDTD (src/nlmaxwell1d.jl, compact4, CPML) for unpatterned stacks, the setup of
# scripts/81_ln_design.jl `shg_valid` generalised to any stack of the structure document.
#   julia --project=julia/MetaFD gui/jobs/run_nl1d.jl job.json result.json
# CW FF (ramped) launched in the superstrate by a soft current sheet; probes 1 µm in front of the stack (reflection) and
# 2 µm behind it (transmission); the last 100 time units are demodulated at f and 2f.  A reference run with the whole
# domain made of the superstrate gives the incident amplitude.  η/I = n_out |E_SH|² / (½ c ε0 n_in² |E_inc|⁴).
# params: h_um (grid), T_end (normalised time, µm/c), amp (V/nm)
include(joinpath(@__DIR__, "lib", "solver_common.jl"))
job, out = load_job()
using MetaFD
include(joinpath(@__DIR__, "lib", "structure_rcwa.jl"))
using .StructureRCWA

const CEPS_ = 299_792_458.0 * 8.8541878128e-12
sio2_material() = MetaFD.Material(name = "SiO2", eps_inf = 1.0,
    poles = [MetaFD.lorentz(B, 2π / l) for (B, l) in ((0.6961663, 0.0684043), (0.4079426, 0.1162414), (0.8974794, 9.896161))])

run_job(job, out) do R
    s = job["structure"]
    m = rcwa_model(s; M = 0)
    S = m.S
    any(L -> !isempty(L.blocks), S.layers) && error("metafd_nl1d handles unpatterned stacks only; this structure is patterned")
    abs(m.θ) > 1e-9 && warn!(R, "1D FDTD is normal incidence only: theta_deg ignored")
    m.side === :bottom && warn!(R, "incidence from the substrate side is not implemented: FF launched from the superstrate")
    pol = string(get(s["source"], "pol", "y")); ax = pol in ("x", "s") ? 1 : 2
    χ = m.χ
    u = MetaFD.Units()
    λf = m.λ; f = 1 / λf; ω = 2π * f
    get(s, "loss_Q", nothing) isa Number && warn!(R, "loss_Q is not modelled by the 1D FDTD (lossless Lorentz poles); its effect on a non-resonant film is ~1/Q")
    cax = StructureRCWA.caxis_index(s)
    "MetaFD Material for a structure material name / dict seen along lab axis ax"
    function mat_of(mname, nl)
        if mname isa AbstractDict
            e = real(material_eps(mname, s)(λf)[ax]); warn!(R, "constant ε = $(round(e, digits = 4)) (no dispersion) for $(mname)")
            return MetaFD.Material(name = "const", eps_inf = e)
        end
        n = lowercase(string(mname))
        n in ("air", "vacuum") && return MetaFD.Material()
        n in ("sio2", "silica", "glass") && return sio2_material()
        if n in ("linbo3", "ln", "lithium niobate")
            axis = ax == cax ? :e : :o
            deff = nl ? χ[ax, ax, ax] / 2 : 0.0
            m0 = MetaFD.lithium_niobate(axis; u = u, d_pmV = 25.2)
            return MetaFD.Material(name = "LN($(axis))", eps_inf = m0.eps_inf, poles = m0.poles,
                                   chi2 = nl ? MetaFD.chi2_norm(u, deff) : 0.0, chi3 = 0.0)
        end
        e = real(material_eps(mname, s)(λf)[ax])
        warn!(R, "$(mname): constant ε = $(round(e, digits = 4)) at λ0 (no dispersion model in the 1D FDTD runner)")
        MetaFD.Material(name = n, eps_inf = e)
    end
    any(χ[b, ax, ax] != 0 for b in 1:3 if b != ax) && note!(R, "cross-polarised χ2 terms (χ_baa, b ≠ a) are outside the scalar 1D model and are ignored (≈ (d31/d33)² ≈ 3 % for x-pol in X-cut)")
    sup = s["superstrate"]; sub = s["substrate"]
    h = param(job, "h_um", 0.005); Tend = param(job, "T_end", 420.0); amp = param(job, "amp", 1e-3)
    layers = [L for L in s["layers"] if Float64(get(L, "thickness_um", 0)) > 0]
    nts = [round(Int, Float64(L["thickness_um"]) / h) for L in layers]
    for (L, n) in zip(layers, nts)
        abs(n * h - Float64(L["thickness_um"])) > 1e-9 && warn!(R, @sprintf("layer %s: thickness %.4f µm rounded to %d cells = %.4f µm", get(L, "name", "?"), L["thickness_um"], n, n * h))
    end
    npml = 80; z0 = 6.0; iz0 = round(Int, z0 / h) + 1
    ttot = sum(nts) * h
    N = round(Int, (z0 + ttot + 4.0) / h) + npml
    mats = [mat_of(sup, false)]
    matid = fill(1, N)
    i = iz0
    for (L, n) in zip(layers, nts)
        mn = get(L, "material", "LiNbO3")
        nl = Bool(get(L, "nonlinear", StructureRCWA.is_ln(mn))) && StructureRCWA.is_ln(mn)
        push!(mats, mat_of(mn, nl)); matid[i:i+n-1] .= length(mats); i += n
    end
    push!(mats, mat_of(sub, false)); matid[i:end] .= length(mats)
    isrc = npml + 40; ir = isrc + round(Int, 1.0 / h); it = iz0 + sum(nts) + round(Int, 2.0 / h)
    progress(@sprintf("metafd_nl1d: N = %d cells, h = %.4f µm, %d layers, λ = %.4f µm, T_end = %.0f", N, h, length(layers), λf, Tend))
    function run1(mats_, mid)
        st = MetaFD.NLMaxwell1D(N, h, mats_, mid; scheme = :compact4, npml = npml)
        ramp(t) = 0.5 * (1 + tanh((t - 40) / 10))
        ts = Float64[]; rec = [Float64[] for _ in 1:2]
        k = 0
        while st.t < Tend
            MetaFD.step!(st; src = (isrc, amp * ramp(st.t) * ω * sin(ω * st.t)))
            if st.t > Tend - 100
                push!(ts, st.t); push!(rec[1], st.E[ir]); push!(rec[2], st.E[it])
            end
            (k += 1) % 20000 == 0 && progress(@sprintf("  t = %.1f / %.0f", st.t, Tend))
        end
        [demod(ts, r, [f, 2f]) for r in rec], st
    end
    t1 = time()
    e0, _ = run1([mats[1]], fill(1, N))                     # reference: superstrate everywhere
    progress(@sprintf("reference run done (%.1f s)", time() - t1))
    e1, st = run1(mats, matid)
    progress(@sprintf("structure run done (%.1f s, Newton iterations %d, failures %d)", time() - t1, st.newton_iters, st.newton_fail))
    Einc = abs(e0[1][1])
    nin = real(sqrt(material_eps(sup, s)(λf)[ax]))
    nsupH = real(sqrt(material_eps(sup, s)(λf / 2)[ax])); nsubH = real(sqrt(material_eps(sub, s)(λf / 2)[ax]))
    nsubF = real(sqrt(material_eps(sub, s)(λf)[ax]))
    Rr = abs2(e1[1][1] - e0[1][1]) / Einc^2
    Tt = nsubF / nin * abs2(e1[2][1]) / Einc^2
    den = 0.5 * CEPS_ * nin^2 * Einc^4 * u.Eu^2
    ηr = nsupH * abs2(e1[1][2]) / den * 1e4
    ηt = nsubH * abs2(e1[2][2]) / den * 1e4
    M_ = R["metrics"]
    M_["R"] = Rr; M_["T"] = Tt; M_["A"] = 1 - Rr - Tt
    M_["eta_shg_cm2_W"] = ηr + ηt; M_["eta_shg_top_cm2_W"] = ηr; M_["eta_shg_bottom_cm2_W"] = ηt
    M_["E_inc_V_per_nm"] = Einc
    note!(R, @sprintf("1D compact4 χ2 FDTD, h = %.4f µm, %d cells, CW FF %.1e V/nm, demodulated over the last 100 time units", h, N, amp))
    note!(R, "materials: Zelmon LN / Malitson SiO2 as exact Lorentz poles (lossless); χ2 = 2 d_eff along the polarisation axis")
    progress(@sprintf("R = %.5f T = %.5f  η/I = %.5e (top %.4e, bottom %.4e) cm²/W", Rr, Tt, ηr + ηt, ηr, ηt))
end
