# SPDC sections of scripts/80_vacuum_spdc.jl (included there; not a stand-alone script).
const RC = SPDC.RCWA
const χLN = chi2_ln_lab()                       # d33 = 25.2, d31 = 4.4, d22 = 2.1 pm/V (designs/lnoi_metalens_1550.json)
const POLY = (0.0im, 1.0 + 0im, 0.0im)          # y = c-axis

# ---------------------------------------------------------------- structures
film_structure(t; sub = eps_sio2, sup = eps_air) = Structure(1.0, 1.0, 1, sup, sub, [Layer(t, eps_ln_xcut, true)])
"Square (w x w) LiNbO3 pillars of height h on a residual LN slab of thickness r, period Λ (2D)."
pillar_structure(Λ, w, h; r = 0.0) = Structure(Λ, Λ, 2, eps_air, eps_sio2,
    vcat([Layer(h, eps_air, false, [Block((Λ - w) / 2, (Λ + w) / 2, (Λ - w) / 2, (Λ + w) / 2, eps_ln_xcut, true)])],
         r > 0 ? [Layer(r, eps_ln_xcut, true)] : Layer[]))
"""Dimerised 1D grating (lines along y): period Λ with bars of width f Λ/2 and f(1-α) Λ/2 centred at Λ/4, 3Λ/4,
etched to depth e into an LN film of thickness t on SiO2."""
function dimer_structure(Λ, t, e, f, α)
    w1 = f * Λ / 2; w2 = f * (1 - α) * Λ / 2
    bl = [Block(Λ / 4 - w1 / 2, Λ / 4 + w1 / 2, 0.0, 1.0, eps_ln_xcut, true),
          Block(3Λ / 4 - w2 / 2, 3Λ / 4 + w2 / 2, 0.0, 1.0, eps_ln_xcut, true)]
    layers = [Layer(e, eps_air, false, bl)]
    t > e + 1e-9 && push!(layers, Layer(t - e, eps_ln_xcut, true))
    Structure(Λ, 1.0, 1, eps_air, eps_sio2, layers)
end
orders_for(S, M) = S.dim == 1 ? RC.orders_1d(M) : RC.orders_rect(M)
grid_for(S, M) = M == 0 ? (1, 1) : S.dim == 1 ? (max(8(2M + 1), 64), 1) : (max(4(2M + 1), 48), max(4(2M + 1), 48))

"""Rate densities (pairs/s/sr/nm/mW) for signal at λs with tangential ks into side_s and idler into side_i.
Returns (total over the 4 pol combos, yy-like (p,p at normal = y,y) component)."""
function rate_at(S, o, sp, λs, side_s, side_i, ks; M = 0, nz = 24)
    λp = sp.λ; λi = 1 / (1 / λp - 1 / λs)
    nx, ny = grid_for(S, M)
    r, _ = spdc_point(S, o, sp, λs, λi, side_s, side_i, ks, χLN; nx, ny, nz)
    sum(r), r[2, 2]
end

# ---------------------------------------------------------------- validation
function sfg_fdtd_check(say)
    # uses MetaFD core (1D compact4 chi2 FDTD): free-standing LN film, CW seeds at 1.50 and 1.60 um

    u = MetaFD.Units()
    λs, λi = 1.50, 1.60; fs, fi = 1 / λs, 1 / λi; fp = fs + fi
    ωs, ωi, ωp = 2π * fs, 2π * fi, 2π * fp
    h = 0.01; Lf = 1.0; N = 2400; zf0 = 10.0; zf1 = zf0 + Lf
    m0 = MetaFD.lithium_niobate(:e; u = u, d_pmV = 25.0)
    mln = MetaFD.Material(name = m0.name, eps_inf = m0.eps_inf, poles = m0.poles, chi2 = m0.chi2, chi3 = 0.0)
    vac = MetaFD.Material()
    zz(i) = (i - 1) * h
    function run(withfilm)
        mat = [withfilm && zf0 <= zz(i) < zf1 ? 2 : 1 for i in 1:N]
        st = MetaFD.NLMaxwell1D(N, h, [vac, mln], mat; scheme = :compact4, npml = 60)
        ifr = round(Int, zf0 / h) + 1; ipr = round(Int, (zf1 + 5) / h) + 1; irf = round(Int, (zf0 - 3) / h) + 1
        ramp(t) = 0.5 * (1 + tanh((t - 30) / 7.5))
        ts = Float64[]; rec = [Float64[] for _ in 1:3]
        while st.t < 400
            t = st.t
            MetaFD.step!(st; src = (300, 1e-3 * ramp(t) * (ωs * sin(ωs * t) + ωi * sin(ωi * t))))
            if st.t > 200
                push!(ts, st.t); push!(rec[1], st.E[ifr]); push!(rec[2], st.E[ipr]); push!(rec[3], st.E[irf])
            end
        end
        fr = [fs, fi, fp, 2fs, 2fi, fi - fs]
        Mx = reduce(hcat, vcat([[cos.(2π * f .* ts), sin.(2π * f .* ts)] for f in fr]..., [ones(length(ts))]))
        [(c = Mx \ r; [c[2k-1] + im * c[2k] for k in 1:length(fr)]) for r in rec], (zz(ifr), zz(ipr), zz(irf))
    end
    o0, geo = run(false); o1, _ = run(true)
    Es0, Ei0 = o0[1][1], o0[1][2]
    function film(ω, side)
        n2 = sqrt(MetaFD.epsilon(mln, ω)); k2 = ω * n2
        I1, I3 = side === :top ? (1.0, 0.0) : (0.0, 1.0)
        Mm = ComplexF64[1 -1 -1 0; -ω -k2 k2 0; 0 cis(k2 * Lf) cis(-k2 * Lf) -1; 0 k2*cis(k2 * Lf) -k2*cis(-k2 * Lf) -ω]
        x = Mm \ ComplexF64[-I1, -ω * I1, I3, -ω * I3]; (x[2], x[3], k2)
    end
    function predict(out, zprobe)
        A, B, k1 = film(ωs, :top); C, D, k2 = film(ωi, :top); E, F, k3 = film(ωp, out === :t ? :bottom : :top)
        ph = out === :t ? cis(ωp * (zprobe - zf1)) : cis(ωp * (zf0 - zprobe))
        s = sum(a * b * c * (cis((p + q + r) * Lf) - 1) / (im * (p + q + r))
                for (a, p) in ((A, k1), (B, -k1)), (b, q) in ((C, k2), (D, -k2)), (c, r) in ((E, k3), (F, -k3)))
        (im * ωp / 2) * mln.chi2 * Es0 * Ei0 * s * ph
    end
    pt = predict(:t, geo[2]); pr = predict(:r, geo[3])
    say(@sprintf("  1D chi2-FDTD (compact4, h=10 nm) SFG 1.50+1.60 um -> %.4f um, 1 um LN film:", 1 / fp))
    say(@sprintf("    transmitted |E_FDTD/E_overlap| = %.5f  phase diff %.4f rad", abs(o1[2][3] / pt), angle(o1[2][3] / pt)))
    say(@sprintf("    reflected   |E_FDTD/E_overlap| = %.5f  phase diff %.4f rad", abs(o1[3][3] / pr), angle(o1[3][3] / pr)))
    say("    (phase offset ≈ 2 k_p h/2 from the staircased film faces; amplitude is the overlap/reciprocity test)")
    abs(o1[2][3] / pt), abs(o1[3][3] / pr)
end

function sp_valid()
    io, say = logger(joinpath(OUTS, "validation.txt"))
    say("# SPDC validation")
    say("## (1) RCWA (uniform-layer path) overlap vs closed-form TE film overlap: 0.68 um X-cut LN on SiO2, pump 775 nm y-pol")
    d = 0.68; S = film_structure(d); o = RC.orders_1d(0)
    λp = 0.775; sp = pump_solution(S, o, λp, :top, POLY)
    worst = 0.0
    for (side, θs, λs) in ((:top, 0.3, 1.5), (:top, 0.6, 1.6), (:bottom, 0.2, 1.55), (:bottom, 0.5, 1.45))
        λi = 1 / (1 / λp - 1 / λs)
        ns = side === :top ? 1.0 : n_sio2(λs); kx = 2π * ns / λs * sin(θs)
        _, γ = spdc_point(S, o, sp, λs, λi, side, side, (kx, 0.0), χLN; nx = 4, ny = 1, nz = 24)
        nsub = n_sio2
        fp = film_te_fields(λp, 0.0, 1.0, n_ln(λp, :e), nsub(λp), d, :top)
        fs = film_te_fields(λs, -kx, 1.0, n_ln(λs, :e), nsub(λs), d, side)
        fi = film_te_fields(λi, kx, 1.0, n_ln(λi, :e), nsub(λi), d, side)
        ga = film_gamma_te(fp, fs, fi, d, χLN[2, 2, 2])
        worst = max(worst, abs(abs(γ[1, 1]) / abs(ga) - 1))
        say(@sprintf("  %-6s θs=%.1f λs=%.2f  |γ| RCWA %.12e  closed form %.12e", side, θs, λs, abs(γ[1, 1]), abs(ga)))
    end
    say(@sprintf("  max rel diff %.1e", worst))
    say("## (2) classical SFG <-> overlap (reciprocity) with the independent 1D chi2 FDTD")
    sfg_fdtd_check(say)
    say("## (3) RCWA reciprocity on a patterned anisotropic metasurface (cross-polarised, oblique):")
    say("##     e_b · E_refl[a in, k||]  ==  e_a · E_refl[b in, -k||]   (Lorentz reciprocity; checks the reverse fields)")
    Sm = pillar_structure(0.9, 0.62, 0.68; r = 0.1); om = RC.orders_rect(5)
    for (λ, θ, φ) in ((1.55, 0.3, 0.5), (0.775, 0.2, 1.1))
        k = 2π / λ; kx = k * sin(θ) * cos(φ); ky = k * sin(θ) * sin(φ)
        din = (sin(θ) * cos(φ), sin(θ) * sin(φ), cos(θ)); dout = (din[1], din[2], -din[3])
        sa = pol_basis(din); sb = pol_basis(dout)
        for (ia, ib) in ((1, 2), (2, 1), (1, 1))
            ea = ComplexF64.(sa[ia]); eb = ComplexF64.(sb[ib])
            r1 = reflected_amplitude(solve_rcwa(Sm, om, Incident(λ, kx, ky, :top, ea)))
            r2 = reflected_amplitude(solve_rcwa(Sm, om, Incident(λ, -kx, -ky, :top, eb)))
            v1 = sum(eb .* r1); v2 = sum(ea .* r2)
            say(@sprintf("  λ=%.3f θ=%.1f φ=%.1f (%d->%d): %.10f%+.10fi  vs  %.10f%+.10fi  |Δ|=%.1e", λ, θ, φ, ia, ib,
                         real(v1), imag(v1), real(v2), imag(v2), abs(v1 - v2)))
        end
    end
    say("## (4) energy conservation |r|^2 + |t|^2 (lossless metasurface, normal incidence, all propagating orders)")
    for λ in (0.775, 1.55)
        sol = solve_rcwa(Sm, om, Incident(λ, 0.0, 0.0, :top, POLY))
        say(@sprintf("  λ=%.3f  R+T = %.12f", λ, power_balance(sol)))
    end
    say("## (5) truncation convergence of the degenerate pair-rate density (pillars Λ=0.9, w=0.62, h=0.68 + 0.1 slab, normal)")
    for M in (3, 5, 7, 9)
        o2 = RC.orders_rect(M)
        sp2 = pump_solution(Sm, o2, 0.775, :top, POLY)
        r, ryy = rate_at(Sm, o2, sp2, 1.55, :top, :top, (0.0, 0.0); M)
        say(@sprintf("  M=%d (N=%d)  rate=%.6e  yy=%.6e pairs/s/sr/nm/mW", M, length(o2), r, ryy))
    end
    close(io)
end

"R + T over propagating orders (incident from top, isotropic half-spaces)."
function power_balance(sol)
    N = length(sol.o); λ = sol.λ
    n1 = sqrt(real(sol.S.sup(λ)[1])); n3 = sqrt(real(sol.S.sub(λ)[1]))
    function flux(et, n, kx, ky, dir)
        tot = 0.0
        for i in 1:N
            kzz = n^2 - kx[i]^2 - ky[i]^2
            kzz <= 0 && continue
            kz = sqrt(kzz); ex = et[i]; ey = et[N+i]; ez = -dir * (kx[i] * ex + ky[i] * ey) / kz
            tot += (abs2(ex) + abs2(ey) + abs2(ez)) * kz
        end
        tot
    end
    inc = flux(sol.m0.W * sol.a0, n1, sol.kx, sol.ky, 1)
    (flux(sol.m0.W * sol.b0, n1, sol.kx, sol.ky, -1) + flux(sol.ms.W * sol.ft, n3, sol.kx, sol.ky, 1)) / inc
end

# ---------------------------------------------------------------- films (Okoth-type)
function sp_film()
    io, say = logger(joinpath(OUTS, "film.txt"))
    say("# Unpatterned X-cut LiNbO3 films on SiO2: pump y-pol (c-axis, d33), normal incidence from air.")
    say("# Coherence lengths Lc = pi/|Δk| (collinear degenerate, extraordinary):")
    for (λp, dir) in ((0.405, :fwd), (0.5, :fwd), (0.775, :fwd), (0.775, :bwd))
        λs = 2λp
        Δk = 2π * (n_ln(λp, :e) / λp + (dir === :fwd ? -2 : 2) * n_ln(λs, :e) / λs)
        say(@sprintf("  λp=%.3f %s: Lc = %.3f um", λp, dir, π / abs(Δk)))
    end
    say("  (Okoth et al. PRL 123, 263602 (2019) quote Lc = 1.37 um for 405 -> 810 nm forward in MgO:LN; congruent Zelmon above)")
    o = RC.orders_1d(0)
    say("# thickness scan: degenerate normal-direction rate density (pairs/s/sr/nm/mW), λp = 0.775, both photons forward (substrate)")
    say("#   vs |Int_0^L e^{iΔk z}dz|^2 scaling (Okoth: P ∝ d^2 L^2 sinc^2(ΔkL/2))")
    Δk = 2π * (n_ln(0.775, :e) / 0.775 - 2n_ln(1.55, :e) / 1.55)
    ref = nothing
    for L in (0.1, 0.2, 0.3, 0.5, 0.68, 1.0, 1.5, 2.0, 3.0, 6.0)
        S = film_structure(L); sp = pump_solution(S, o, 0.775, :top, POLY)
        r, ryy = rate_at(S, o, sp, 1.55, :bottom, :bottom, (0.0, 0.0); nz = max(24, ceil(Int, 40L)))
        rb, _ = rate_at(S, o, sp, 1.55, :top, :top, (0.0, 0.0); nz = max(24, ceil(Int, 40L)))
        s2 = (L * sinc(Δk * L / 2 / π))^2
        ref === nothing && (ref = ryy / s2)
        say(@sprintf("  L=%5.2f um  fwd=%.4e (yy %.4e)  bwd=%.4e  fwd_yy/[L^2 sinc^2] normalised=%.3f", L, r, ryy, rb, ryy / s2 / ref))
    end
    # Okoth-type absolute rate: 6 um x-cut film, 500 nm CW pump; integrate over angles and wavelengths (forward, substrate side)
    say("# Okoth-type source: 6.0 um X-cut LN on fused silica, 500 nm pump y-pol; total pair generation (both photons into the")
    say("#   substrate half-space, all angles, λs in [0.7, 1.7] um)")
    L = 6.0; S = film_structure(L); λp = 0.5; sp = pump_solution(S, o, λp, :top, POLY)
    λss = collect(range(0.70, 1.0, length = 16))          # signal on the short side; idler = complement (symmetrised x2)
    θs = collect(range(0.0, asin(0.95), length = 12))
    φs = [(j - 0.5) * π / 8 for j in 1:4]                  # film is mirror-symmetric in φ -> -φ, π - φ: quarter-circle midpoints = full average
    nsub(λ) = n_sio2(λ)
    jobs = [(λs, θ) for λs in λss, θ in θs]
    vals = tmap(jobs) do (λs, θ)
        n = nsub(λs); k = 2π * n / λs * sin(θ)
        acc = 0.0
        for φ in φs
            r, _ = rate_at(S, o, sp, λs, :bottom, :bottom, (k * cos(φ), k * sin(φ)); nz = 120)
            acc += r
        end
        acc / length(φs)
    end
    V = reshape(vals, length(λss), length(θs))
    dθ = θs[2] - θs[1]; dλ = (λss[2] - λss[1]) * 1e3
    perλ = [sum(V[i, j] * 2π * sin(θs[j]) * dθ for j in eachindex(θs)) for i in eachindex(λss)]   # per nm (signal)
    # pairs with signal in [0.7, 1.0] = all pairs on one side of degeneracy (counted once per pair)
    tot = sum(perλ) * dλ
    say(@sprintf("  generated pairs (signal λ < 1.0 um side, all substrate angles < asin 0.95): %.3e pairs/s/mW", tot))
    say(@sprintf("  -> %.3e pairs/s at 100 mW; at normal, degenerate: %.3e pairs/s/sr/nm/mW", tot * 100, V[end, 1]))
    say("  Okoth et al. report > 1000 detected pairs/s at moderate power (CAR 1400 at 100 mW, 500 nm), with fibre-coupled detection")
    say("  of a limited angular and spectral (~200 nm) range: detected/generated ~ 1e-2..1e-1 is typical, so the order of magnitude")
    say("  is consistent if the generated rate is ~1e4-1e5 pairs/s.")
    writedlm(joinpath(OUTS, "film_okoth_spectrum.csv"), hcat(λss, perλ), ',')
    close(io)
end


# ---------------------------------------------------------------- fair metrics for the best quasi-BIC design
"""Peak-refined spectrum: coarse grid of nc points on [a, b], then zoom around the maximum until the FWHM is resolved by
>= 8 points (up to `levels` zooms of nf points).  Returns (λ, r) sorted on the merged grid."""
function refined_spectrum(fr, a, b; nc = 401, nf = 61, levels = 6)
    λ = collect(range(a, b, length = nc)); r = tmap(fr, λ)
    w = 2 * (λ[2] - λ[1])
    for _ in 1:levels
        c = λ[argmax(r)]
        λf = collect(range(c - w, c + w, length = nf)); rf = tmap(fr, λf)
        λ = vcat(λ, λf); r = vcat(r, rf); p = sortperm(λ); λ = λ[p]; r = r[p]
        st = 2w / (nf - 1); fw = fwhm_of(λ, r) * 1e-3
        fw >= 8st && break
        w = max(2fw, 3st)
    end
    λ, r
end
trapz(x, y) = sum((x[k+1] - x[k]) * (y[k+1] + y[k]) / 2 for k in 1:length(x)-1)
function fwhm_of(λ, r)
    i = argmax(r); h = r[i] / 2
    lo = i; while lo > 1 && r[lo] >= h; lo -= 1; end
    hi = i; while hi < length(r) && r[hi] >= h; hi += 1; end
    (λ[hi] - λ[lo]) * 1e3
end

function sp_post()
    io, say = logger(joinpath(OUTS, "design_post.txt"))
    line = first(filter(l -> startswith(l, "## best quasi-BIC design:"), readlines(joinpath(OUTS, "design.txt"))))
    p = eval(Meta.parse(split(line, ":"; limit = 2)[2]))
    say("# Fair metrics for the best quasi-BIC dimer $(p)")
    say("# Peak rate density at exact resonance scales ~Q^2 while the bandwidth scales ~1/Q, so the single-point 'enhancement'")
    say("# in design.txt (vs the air-side film, which is itself suppressed) overstates what a detector integrating over")
    say("# wavelength and angle sees.  Here: spectra resolved to the linewidth, M convergence, and λ x θx integrated rates.")
    Sf = film_structure(p.t); of = RC.orders_1d(0); spf = pump_solution(Sf, of, 0.775, :top, POLY)
    # (1) truncation convergence with the resonance re-located for each M (normal, both photons into air)
    say("## (1) truncation: resonance re-located per M (normal direction, both photons into air)")
    for M in (10, 15, 20, 30)
        S = dimer_structure(p.Λ, p.t, p.e, p.f, p.α); o = orders_for(S, M); sp = pump_solution(S, o, 0.775, :top, POLY)
        λ, r = refined_spectrum(x -> rate_at(S, o, sp, x, :top, :top, (0.0, 0.0); M, nz = 20)[1], 1.50, 1.60; nc = 201)
        i = argmax(r)
        say(@sprintf("  M=%2d  peak %.4e at λs=%.5f um  FWHM %.3g nm  ∫dλ (1.50-1.60) %.4e pairs/s/sr/mW", M, r[i], λ[i], fwhm_of(λ, r), trapz(λ .* 1e3, r)))
    end
    # (2) λ x θx map at θy = 0 (mirror symmetric in θx), M = 20, both sides
    M = 20
    S = dimer_structure(p.Λ, p.t, p.e, p.f, p.α); o = orders_for(S, M); sp = pump_solution(S, o, 0.775, :top, POLY)
    sθ = [0.0, 0.0025, 0.005, 0.01, 0.02, 0.035, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3]
    say("## (2) λ-integrated rate vs sinθx (θy = 0; signal at +θx, idler at -θx), metasurface vs film of the same thickness")
    rows = []
    for side in (:top,)
        nside = side === :top ? 1.0 : n_sio2(1.55)
        Im = Float64[]; If = Float64[]; Pk = Float64[]; Fw = Float64[]; Lp = Float64[]
        for st in sθ
            k = 2π / 1.55 * nside * st       # tangential k at the degenerate wavelength (sinθ in the collection medium)
            λ, r = refined_spectrum(x -> rate_at(S, o, sp, x, side, side, (k * 1.55 / x, 0.0); M, nz = 20)[1], 1.50, 1.60)
            λ2, r2 = refined_spectrum(x -> rate_at(Sf, of, spf, x, side, side, (k * 1.55 / x, 0.0); nz = 20)[1], 1.50, 1.60; nc = 41, levels = 0)
            push!(Im, trapz(λ .* 1e3, r)); push!(If, trapz(λ2 .* 1e3, r2)); i = argmax(r)
            push!(Pk, r[i]); push!(Fw, fwhm_of(λ, r)); push!(Lp, λ[i])
            say(@sprintf("  %-6s sinθx=%.3f  peak %.3e at %.4f um (FWHM %.3g nm)  ∫dλ: meta %.4e film %.4e  ratio %.2f",
                         side, st, r[i], λ[i], fwhm_of(λ, r), Im[end], If[end], Im[end] / If[end]))
            push!(rows, (side === :top ? 1 : 2, st, λ[i], r[i], fwhm_of(λ, r), Im[end], If[end]))
        end
        Am = trapz(sθ, Im); Af = trapz(sθ, If)
        say(@sprintf("  %-6s ∫dλ dsinθx (0-0.3, θy=0): metasurface %.4e  film %.4e  -> integrated enhancement %.2fx  (normal-only, λ-integrated: %.2fx)",
                     side, Am, Af, Am / Af, Im[1] / If[1]))
    end
    writedlm(joinpath(OUTS, "design_post_angle.csv"), reduce(vcat, [collect(r)' for r in rows]), ',')
    close(io)
end

"θy cut of the λ-integrated rate for the best dimer, separable 2D estimate, forward-film baseline (appends to design_post.txt)."
function sp_post2()
    io, say = logger(joinpath(OUTS, "design_post.txt"); append = true)
    line = first(filter(l -> startswith(l, "## best quasi-BIC design:"), readlines(joinpath(OUTS, "design.txt"))))
    p = eval(Meta.parse(split(line, ":"; limit = 2)[2]))
    M = 20
    S = dimer_structure(p.Λ, p.t, p.e, p.f, p.α); o = orders_for(S, M); sp = pump_solution(S, o, 0.775, :top, POLY)
    Sf = film_structure(p.t); of = RC.orders_1d(0); spf = pump_solution(Sf, of, 0.775, :top, POLY)
    sθ = [0.0, 0.0025, 0.005, 0.01, 0.02, 0.035, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3]
    say("## (3) λ-integrated rate vs sinθy (θx = 0, along the grating lines), into air")
    Iy = Float64[]; Fy = Float64[]
    for st in sθ
        k = 2π / 1.55 * st
        λ, r = refined_spectrum(x -> rate_at(S, o, sp, x, :top, :top, (0.0, k * 1.55 / x); M, nz = 20)[1], 1.50, 1.60)
        λ2, r2 = refined_spectrum(x -> rate_at(Sf, of, spf, x, :top, :top, (0.0, k * 1.55 / x); nz = 20)[1], 1.50, 1.60; nc = 41, levels = 0)
        push!(Iy, trapz(λ .* 1e3, r)); push!(Fy, trapz(λ2 .* 1e3, r2)); i = argmax(r)
        say(@sprintf("  top    sinθy=%.4f  peak %.3e at %.4f um (FWHM %.3g nm)  ∫dλ: meta %.4e film %.4e  ratio %.2f",
                     st, r[i], λ[i], fwhm_of(λ, r), Iy[end], Fy[end], Iy[end] / Fy[end]))
    end
    # θx data from part (2)
    D = readdlm(joinpath(OUTS, "design_post_angle.csv"), ',')
    sx = D[:, 2]; Ix = D[:, 6]; Fx = D[:, 7]
    # separable estimate over the square |sinθx|, |sinθy| <= 0.3 (4 quadrants): I2D ≈ 4 ∫Ix ∫Iy / I(0)
    m2 = 4 * trapz(sx, Ix) * trapz(sθ, Iy) / Ix[1]
    f2 = 4 * trapz(sx, Fx) * trapz(sθ, Fy) / Fx[1]
    say(@sprintf("  separable 2D estimate, |sinθx|,|sinθy| <= 0.3, into air: metasurface %.4e  film(air side) %.4e pairs/s/mW  -> %.1fx", m2, f2, m2 / f2))
    # forward (substrate-side) film baseline: the stronger, phase-matched-direction unpatterned reference
    ffwd = 0.0
    nsub = n_sio2(1.55)
    gx = [0.0, 0.1, 0.2, 0.3]; vals = Float64[]
    for st in gx
        k = 2π / 1.55 * nsub * st
        λ2, r2 = refined_spectrum(x -> rate_at(Sf, of, spf, x, :bottom, :bottom, (k * 1.55 / x, 0.0); nz = 20)[1], 1.50, 1.60; nc = 41, levels = 0)
        push!(vals, trapz(λ2 .* 1e3, r2))
    end
    ffwd = 4 * trapz(gx, vals) * trapz(gx, vals) / vals[1]
    say(@sprintf("  forward film (substrate side, same |sinθ| <= 0.3 in SiO2, separable): %.4e pairs/s/mW -> metasurface(air)/film(fwd) = %.1fx", ffwd, m2 / ffwd))
    say("  (the pairs/s/mW numbers count photon-bins of the signal over 1.50-1.60 um; same convention for all entries)")
    close(io)
end

# ---------------------------------------------------------------- index-matched film: exact Okoth scaling + absolute value
function sp_scaling()
    io, say = logger(joinpath(OUTS, "scaling.txt"))
    say("# Index-matched X-cut film (superstrate = substrate = isotropic n_e(λ)): no Fresnel reflections, so for y-polarised")
    say("# pump/signal/idler at normal incidence gamma/A = chi_yyy Int_0^L e^{iΔk z} dz exactly, and the forward rate density is")
    say("#   dN/(dt dλ dΩ P) = w_s^3 w_i |chi L sinc(ΔkL/2)|^2 n_s / (2 (2pi)^3 eps0 c^5 n_i n_p) x (2 pi c/λ_s^2)   [closed form]")
    say("# (Okoth et al.: P ∝ d^2 L^2 sinc^2(Δk L/2)).  Columns: L, RCWA+overlap, closed form, ratio")
    λp = 0.775; λs = 1.55; λi = 1 / (1 / λp - 1 / λs)
    match(λ) = (e = complex(n_ln(λ, :e)^2); (e, e, e))
    o = RC.orders_1d(0)
    Δk = 2π * (n_ln(λp, :e) / λp - n_ln(λs, :e) / λs - n_ln(λi, :e) / λi)
    for L in (0.1, 0.5, 1.0, 3.0, 9.5, 20.0)
        S = Structure(1.0, 1.0, 1, match, match, [Layer(L, eps_ln_xcut, true)])
        sp = pump_solution(S, o, λp, :top, POLY)
        r, _ = spdc_point(S, o, sp, λs, λi, :bottom, :bottom, (0.0, 0.0), χLN; nx = 1, ny = 1, nz = max(24, ceil(Int, 8L)))
        ns, ni, np = n_ln(λs, :e), n_ln(λi, :e), n_ln(λp, :e)
        I = abs(Δk * L) < 1e-12 ? L : 2sin(Δk * L / 2) / Δk
        ref = pair_rate_density(χLN[2, 2, 2] * I, λs, λi, 1.0; ns, ni, np)
        say(@sprintf("  L=%5.1f um  numeric(yy) %.6e  closed form %.6e  ratio %.10f  pairs/s/sr/nm/mW", L, r[2, 2], ref, r[2, 2] / ref))
    end
    say(@sprintf("  Δk = %.4f um^-1, Lc = π/Δk = %.3f um", Δk, π / abs(Δk)))
    # hand estimate of the absolute scale (vacuum indices, L = 1 um, |E| = 1, d33 = 25.2 pm/V)
    ω = 2π * C0 / 1.55e-6; χ = 2 * 25.2e-12; L = 1e-6
    hand = ω^4 * (χ * L)^2 / (2 * (2π)^3 * EPS0 * C0^5) * (2π * C0 / 1.55e-6^2) * 1e-9 * 1e-3
    say(@sprintf("  hand estimate (n = 1, L = 1 um, |E| = 1, Δk = 0): %.4e pairs/s/sr/nm/mW", hand))
    close(io)
end

# ---------------------------------------------------------------- Santiago-Cruz et al. Nano Lett. 21, 4423 (2021)
function spectrum(S, o, sp, λss, side; M = 5, nz = 24)
    tmap(λs -> rate_at(S, o, sp, λs, side, side, (0.0, 0.0); M, nz), λss)
end
function sp_santiago()
    io, say = logger(joinpath(OUTS, "santiago_cruz.txt"))
    say("# Model of Santiago-Cruz et al., Nano Lett. 21, 4423 (2021): X-cut LN 680 nm on SiO2, square pillars (truncated pyramids")
    say("# in the paper, modelled as vertical square pillars), period 0.9 um, pump 788 nm from the substrate, y (c-axis) polarised,")
    say("# pairs collected in reflection = substrate side (also given: air side).  Degenerate 1576 nm.")
    say("# Paper: resonances 1546-1591 nm; enhancement over the unpatterned film 130x (spectral, QOM A), 20x / 77x (50 nm filter).")
    M = 5; λp = 0.788
    λss = collect(range(1.45, 1.75, length = 61))
    Sf = film_structure(0.68); of = RC.orders_1d(0)
    for side in (:bottom, :top)
        spf = pump_solution(Sf, of, λp, :bottom, POLY)
        film = spectrum(Sf, of, spf, λss, side; M = 0)
        say("## collection side: $(side === :bottom ? "substrate (paper's reflection geometry)" : "air")")
        best = (0.0, 0.0, 0.0)
        for w in (0.62, 0.66, 0.70, 0.74)
            S = pillar_structure(0.9, w, 0.68); o = RC.orders_rect(M)
            sp = pump_solution(S, o, λp, :bottom, POLY)
            ms = spectrum(S, o, sp, λss, side; M)
            enh = [m[1] / f[1] for (m, f) in zip(ms, film)]
            i = argmax(enh)
            band = findall(λ -> 1.551 <= λ <= 1.601, λss)
            favg = sum(ms[j][1] for j in band) / sum(film[j][1] for j in band)
            ideg = argmin(abs.(λss .- 1.576))
            say(@sprintf("  w=%.2f um: peak enh %.1f at λs=%.4f um ; at 1.576: %.1f ; 50-nm (1551-1601) averaged: %.1f ; film(1.576)=%.3e",
                         w, enh[i], λss[i], enh[ideg], favg, film[ideg][1]))
            favg > best[1] && (best = (favg, w, enh[i]))
            writedlm(joinpath(OUTS, "santiago_w$(round(Int, 1000w))_$(side).csv"),
                     hcat(λss, [m[1] for m in ms], [f[1] for f in film], enh), ',')
        end
        say(@sprintf("  best filter-averaged enhancement %.1f (w = %.2f, spectral peak %.1f)", best...))
    end
    close(io)
end

# ---------------------------------------------------------------- design study
"Degenerate (1.55) normal-direction rate density for structure S (pump 0.775 normal from air), both photons to `side`."
function deg_rate(S, M; side = :top, λs = 1.55, nz = 20)
    o = orders_for(S, M); sp = pump_solution(S, o, 0.775, :top, POLY)
    rate_at(S, o, sp, λs, side, side, (0.0, 0.0); M, nz)
end
function sp_design()
    io, say = logger(joinpath(OUTS, "design.txt"))
    say("# X-cut LNOI design study, pump 775 nm normal incidence from air, y (c-axis) polarised, d33; degenerate 1550 nm pairs.")
    say("# Figure of merit: pair-rate density at λs = λi = 1.55 um, both photons normal, into air (pairs/s/sr/nm/mW),")
    say("# enhancement over the unpatterned LNOI film of the same thickness (same sides).")
    filmref = Dict{Float64,Tuple{Float64,Float64}}()
    for t in (0.3, 0.6)
        S = film_structure(t); filmref[t] = (deg_rate(S, 0)[1], deg_rate(S, 0; side = :bottom)[1])
        say(@sprintf("  film t=%.1f: air %.4e  substrate %.4e", t, filmref[t]...))
    end
    # --- (A) dimerised-grating quasi-BIC: scan Λ finely for each (t, e, f, α)
    say("## (A) dimerised 1D grating quasi-BIC (lines along y): t, etch e, fill f, asymmetry α; Λ scanned 0.60-1.10 um")
    M1 = 20
    designs = []
    for t in (0.3, 0.6), ef in (0.5, 1.0), f in (0.5, 0.7), α in (0.1, 0.2, 0.35)
        e = ef * t
        Λs = collect(0.60:0.002:1.10)
        r = tmap(Λ -> deg_rate(dimer_structure(Λ, t, e, f, α), M1)[1], Λs)
        i = argmax(r)
        # golden refinement around the best Λ
        a, b = Λs[max(i - 1, 1)], Λs[min(i + 1, end)]
        g = (sqrt(5) - 1) / 2
        F(Λ) = deg_rate(dimer_structure(Λ, t, e, f, α), M1)[1]
        c = b - g * (b - a); d = a + g * (b - a); Fc = F(c); Fd = F(d)
        for _ in 1:30
            if Fc > Fd; b = d; d = c; Fd = Fc; c = b - g * (b - a); Fc = F(c)
            else; a = c; c = d; Fc = Fd; d = a + g * (b - a); Fd = F(d); end
        end
        Λb = Fc > Fd ? c : d; Rb = max(Fc, Fd)
        enh = Rb / filmref[t][1]
        push!(designs, (enh, Rb, :dimer, (t = t, e = e, f = f, α = α, Λ = Λb)))
        say(@sprintf("  t=%.1f e=%.2f f=%.1f α=%.2f : best Λ=%.5f  rate=%.4e  enhancement=%.1f", t, e, f, α, Λb, Rb, enh))
    end
    # --- (B) square pillars (Mie) on SiO2, fully etched
    say("## (B) square LN pillars (fully etched), period Λ, side w, height t")
    M2 = 5
    for t in (0.3, 0.6)
        best = (0.0, 0.0, 0.0, 0.0)
        cands = [(Λ, wr) for Λ in 0.60:0.02:1.00 for wr in (0.5, 0.6, 0.7, 0.8)]
        r = tmap(c -> deg_rate(pillar_structure(c[1], c[2] * c[1], t), M2)[1], cands)
        i = argmax(r)
        Λ, wr = cands[i]
        say(@sprintf("  t=%.1f: best Λ=%.2f w=%.3f  rate=%.4e  enhancement=%.1f", t, Λ, wr * Λ, r[i], r[i] / filmref[t][1]))
        push!(designs, (r[i] / filmref[t][1], r[i], :pillar, (t = t, Λ = Λ, w = wr * Λ)))
    end
    sort!(designs; by = x -> -x[1])
    say("## ranking (top 5)")
    for dsg in designs[1:min(5, end)]
        say(@sprintf("  %-7s enh=%.1f rate=%.4e  %s", dsg[3], dsg[1], dsg[2], string(dsg[4])))
    end
    # --- best dimer design: spectra and angular map
    bd = first(filter(x -> x[3] === :dimer, designs))
    p = bd[4]
    S = dimer_structure(p.Λ, p.t, p.e, p.f, p.α); o = orders_for(S, M1)
    Sf = film_structure(p.t); of = RC.orders_1d(0)
    sp = pump_solution(S, o, 0.775, :top, POLY); spf = pump_solution(Sf, of, 0.775, :top, POLY)
    say(@sprintf("## best quasi-BIC design: %s", string(p)))
    λss = collect(range(1.50, 1.60, length = 401))
    ms = tmap(λ -> rate_at(S, o, sp, λ, :top, :top, (0.0, 0.0); M = M1, nz = 20)[1], λss)
    fs = tmap(λ -> rate_at(Sf, of, spf, λ, :top, :top, (0.0, 0.0); nz = 20)[1], λss)
    i = argmax(ms)
    half = findall(>=(ms[i] / 2), ms)
    fwhm = (λss[half[end]] - λss[half[1]]) * 1e3
    say(@sprintf("  normal-direction spectrum: peak %.4e at λs=%.4f, FWHM(signal) ≈ %.2f nm, film %.4e -> peak enhancement %.1f", ms[i],
                 λss[i], fwhm, fs[i], ms[i] / fs[i]))
    dλ = (λss[2] - λss[1]) * 1e3
    say(@sprintf("  spectrally integrated (1.50-1.60, normal, per sr): metasurface %.4e, film %.4e pairs/s/sr/mW -> %.1fx",
                 sum(ms) * dλ, sum(fs) * dλ, sum(ms) / sum(fs)))
    writedlm(joinpath(OUTS, "design_spectrum.csv"), hcat(λss, ms, fs), ',')
    # angular map at λs = 1.55 (θx, θy within NA 0.3, signal into air; idler = mirror direction)
    na = range(-0.3, 0.3, length = 25)
    k = 2π / 1.55
    pts = [(sx, sy) for sx in na, sy in na if sx^2 + sy^2 <= 0.09]
    ang = tmap(pt -> rate_at(S, o, sp, 1.55, :top, :top, (k * pt[1], k * pt[2]); M = M1, nz = 20)[1], pts)
    angf = tmap(pt -> rate_at(Sf, of, spf, 1.55, :top, :top, (k * pt[1], k * pt[2]); nz = 20)[1], pts)
    writedlm(joinpath(OUTS, "design_angular.csv"), hcat(first.(pts), last.(pts), ang, angf), ',')
    # NA 0.14 average and 50 nm band (1.525-1.575)
    sel = [i for (i, pt) in enumerate(pts) if pt[1]^2 + pt[2]^2 <= 0.14^2]
    say(@sprintf("  angular (λs=1.55): max over NA0.3 %.4e ; NA0.14 mean %.4e vs film %.4e -> %.1fx ; FW of angular peak along x/y: see design_angular.csv",
                 maximum(ang), sum(ang[sel]) / length(sel), sum(angf[sel]) / length(sel), sum(ang[sel]) / sum(angf[sel])))
    # 1D sections of the angular map
    for (lab, ax) in (("θx", 1), ("θy", 2))
        line = [(pt[ax], a) for (pt, a) in zip(pts, ang) if pt[3-ax] == 0.0]
        sort!(line)
        say("  $lab cut (sinθ: rate): " * join([@sprintf("%.3f:%.2e", s, a) for (s, a) in line[1:3:end]], " "))
    end
    # pump resonance check and other sides
    for (ss, si) in ((:bottom, :bottom), (:top, :bottom))
        r = rate_at(S, o, sp, 1.55, ss, si, (0.0, 0.0); M = M1, nz = 20)[1]
        rf = rate_at(Sf, of, spf, 1.55, ss, si, (0.0, 0.0); nz = 20)[1]
        say(@sprintf("  sides (signal %s, idler %s): metasurface %.4e  film %.4e  -> %.1fx", ss, si, r, rf, r / rf))
    end
    close(io)
end

# ---------------------------------------------------------------- summary
function write_summary()
    for (dir, files) in ((OUTV, ["validation.txt", "claims.txt", "sopova_ford.txt", "hadamard.txt", "qei.txt", "thermal.txt",
                                 "torque.txt", "pullin.txt"]),
                         (OUTS, ["validation.txt", "scaling.txt", "film.txt", "santiago_cruz.txt", "design.txt", "design_post.txt"]))
        open(joinpath(dir, "summary.txt"), "w") do io
            println(io, "# summary of results/", basename(dir), " (generated by scripts/80_vacuum_spdc.jl summary)")
            for f in files
                p = joinpath(dir, f)
                isfile(p) || continue
                println(io, "\n==================== ", f)
                for l in eachline(p)
                    (startswith(l, "#") || occursin(r"max|best|ratio|enh|rate|rel|P/P_PEC|L=|t=", l)) && println(io, l)
                end
            end
        end
    end
end
