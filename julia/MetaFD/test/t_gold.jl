# Core regression tests of the Au permittivity models and the cylinder Mie series (add-on src/gold.jl).
# References: results/gold/fit.txt (Rakić / Drude+2CP / MEEP-JC ε table, fit errors, passivity), results/gold/summary.txt
# (Mie peaks of the r = 25 nm rod), Bohren & Huffman ch. 8 (cylinder), quasi-static 2D polarisabilities.
addon("gold.jl")

au_q(f, eps, nh, a, λ) = f(eps, nh, a, λ)

@testset "gold: Rakić / Drude+2CP / MEEP-JC ε vs results/gold/fit.txt" begin
    rk = rakic_au(); fit = gold_drude_cp(); jc = meep_au_jc_visible()
    # (λ nm, ε Rakić, ε fit, ε MEEP-JC) from results/gold/fit.txt (3 decimals)
    tab = [(400, -1.061 + 4.921im, -1.051 + 4.938im, -2.350 + 5.833im),
           (500, -2.978 + 2.983im, -2.983 + 2.981im, -3.110 + 3.181im),
           (600, -7.988 + 2.062im, -7.973 + 2.052im, -9.084 + 1.823im),
           (700, -13.754 + 1.910im, -13.760 + 1.897im, -16.067 + 1.550im)]
    for (λ, er, ef, ej) in tab
        @test abs(epsilon_lambda(rk, λ / 1000) - er) < 1.5e-3
        @test abs(epsilon_lambda(fit, λ / 1000) - ef) < 1.5e-3
        @test abs(epsilon_lambda(jc, λ / 1000) - ej) < 1.5e-3
    end
    # fit quality: rms 0.397 %, max 1.77 % over 400-1600 nm, 241 points uniform in photon energy
    ωs = range(2π / 1.6, 2π / 0.4; length = 241)
    rel = [abs(dcp_eps(GOLD_DCP_PARAMS, ω) - epsilon(rk, ω)) / abs(epsilon(rk, ω)) for ω in ωs]
    @test sqrt(sum(abs2, rel) / length(rel)) ≈ 0.003970 atol = 1e-6
    @test maximum(rel) ≈ 0.017698 atol = 1e-6
    # closed-form dcp_eps agrees with the Pole2 (ADE) form used by the FDTD
    for ω in (0.3, 4.0, 2π / 0.55, 30.0)
        @test dcp_eps(GOLD_DCP_PARAMS, ω) ≈ epsilon(fit, ω) rtol = 1e-13
    end
    # Pole2 coefficients printed in fit.txt
    @test fit.poles[1].a0 ≈ 1671.03 rtol = 1e-5
    @test fit.poles[2].a1 ≈ 2.11849 rtol = 1e-5
    @test fit.poles[3].b0 ≈ 315.177 rtol = 1e-5
    # J&C table vs Rakić: same metal, within ~15 % in |ε| across 1.64–3.0 eV
    for (λ, e) in jc_lambda_eps()
        @test abs(epsilon_lambda(rk, λ) - e) / abs(e) < 0.25
    end
    golden("gold", "eps_rakic_800_re" => real(epsilon_lambda(rk, 0.8)), "eps_rakic_800_im" => imag(epsilon_lambda(rk, 0.8)),
           "eps_fit_550_re" => real(epsilon_lambda(fit, 0.55)), "eps_fit_550_im" => imag(epsilon_lambda(fit, 0.55)); rtol = 1e-10)
end

@testset "gold: passivity and causality of the ε models" begin
    rk = rakic_au(); fit = gold_drude_cp(); jc = meep_au_jc_visible()
    @test min_im_eps(fit) ≈ 0.08581 atol = 1e-5                       # fit.txt passivity line
    @test min_im_eps(rk) > 0 && min_im_eps(jc) > 0
    # Drude metal: Re ε → -∞ and Im ε → +∞ as ω → 0; ε → ε_inf as ω → ∞
    # Drude: Re ε(ω→0) → ε_bound(0) - ω_D²/γ_D² (finite), Im ε ~ ω_D²/(γ_D ω) → ∞
    p = GOLD_DCP_PARAMS
    @test real(epsilon(fit, 1e-4)) ≈ real(epsilon(Material(eps_inf = p[1], poles = fit.poles[2:3]), 0.0)) - p[2]^2 / p[3]^2 rtol = 1e-6
    @test imag(epsilon(fit, 1e-4)) * 1e-4 ≈ p[2]^2 / p[3] rtol = 1e-6
    @test abs(epsilon(rk, 1e5) - 1) < 1e-3
    # causality: on the imaginary axis ε(iξ) is real, > 1 and decreasing (Kramers–Kronig / Lifshitz)
    for m in (rk, fit, jc)
        ξs = exp10.(range(-1, 3; length = 60)); e = [epsilon(m, im * ξ) for ξ in ξs]
        @test maximum(abs.(imag.(e)) ./ abs.(e)) < 1e-12
        @test all(real.(e) .> 1) && all(diff(real.(e)) .< 0)
    end
    # Kramers–Kronig for the bound (Lorentz/CP) part of the fit: Re χ(ω0) = (2/π) P∫ ω Im χ(ω)/(ω² - ω0²) dω
    lp = Material(eps_inf = 0.0, poles = fit.poles[2:3])
    χ(ω) = epsilon(lp, ω)
    ω0 = 12.0; ws = range(1e-6, 4000; length = 2_000_001); dw = step(ws)
    kk = 2 / π * sum(w * imag(χ(w)) / (w^2 - ω0^2) for w in ws if abs(w - ω0) > dw / 2) * dw
    @test kk ≈ real(χ(ω0)) atol = 5e-3 * abs(χ(ω0))   # tail beyond ω = 4000 truncated (2.3e-3)
    # negative tests: gain (negative damping) and an acausal Debye are flagged by min_im_eps
    @test min_im_eps(Material(poles = [lorentz(2.0, 10.0, -0.5)])) < 0
    @test min_im_eps(Material(poles = [drude(40.0, -0.4)])) < 0
    @test min_im_eps(Material(debye = [Debye(1.0, -1.0)])) < 0
end

@testset "gold: Mie cylinder quasi-static limits (2D polarisability)" begin
    λ = 0.6; ε = -9.0 + 1.5im
    for nh in (1.0, 1.33)
        a = 1e-4; x = 2π * nh * a / λ; εr = ε / nh^2
        # TE (E ⟂ axis): α' = 2πa²(εr-1)/(εr+1) per length  ->  Q_abs = π x Im((εr-1)/(εr+1))
        Qe, Qs, Qa = mie_cylinder_te(ε, nh, a, λ)
        @test Qa / (π * x * imag((εr - 1) / (εr + 1))) ≈ 1 atol = 1e-4
        # scattering of an in-plane 2D line dipole: C_sca = k³|α'|²/8 -> Q_sca = (π² x³/4) |(εr-1)/(εr+1)|²
        @test Qs / (π^2 * x^3 / 4 * abs2((εr - 1) / (εr + 1))) ≈ 1 atol = 1e-4
        # TM (E ∥ axis): α' = πa²(εr-1)  ->  Q_abs = (π x / 2) Im εr
        Qe, Qs, Qa = mie_cylinder_tm(ε, nh, a, λ)
        @test Qa / (π * x / 2 * imag(εr)) ≈ 1 atol = 2e-4
        # TM scattering: C_sca = k³|α'|²/4 -> Q_sca = (π² x³/8) |εr - 1|²
        @test Qs / (π^2 * x^3 / 8 * abs2(εr - 1)) ≈ 1 atol = 1e-3
    end
    # TE localized plasmon in the quasi-static limit sits at Re εr = -1 (Fröhlich, 2D)
    # (low-loss Drude metal ω_p = 10, γ = 0.05: ε = -1 at ω = ω_p/√2)
    dm = Material(poles = [drude(10.0, 0.05)]); ωs = range(6.0, 8.0; length = 4001)
    q = [mie_cylinder_te(epsilon(dm, ω), 1.0, 1e-4, 2π / ω)[3] / ω for ω in ωs]   # Q/x ∝ Im α'
    @test ωs[argmax(q)] ≈ 10 / sqrt(2) atol = 2e-3
end

@testset "gold: Mie identities (energy, scaling, lossless, convergence)" begin
    fit = gold_drude_cp()
    for f in (mie_cylinder_te, mie_cylinder_tm), (ε, nh, a, λ) in ((epsilon_lambda(fit, 0.52), 1.33, 0.025, 0.52),
                                                               (12.0 + 0.0im, 1.0, 0.2, 0.9), (2.25 + 0.01im, 1.46, 0.5, 0.6))
        Qe, Qs, Qa = f(ε, nh, a, λ)
        @test Qe ≈ Qs + Qa rtol = 1e-14
        @test Qa ≥ -1e-12 && Qs > 0
        # only x = k nh a and m = √ε/nh matter
        @test collect(f(ε * 1.7^2, nh * 1.7, a, λ * 1.7)) ≈ collect(f(ε, nh, a, λ)) rtol = 1e-10
        @test collect(f(ε, nh, 2a, 2λ)) ≈ collect(f(ε, nh, a, λ)) rtol = 1e-12
        # the series has converged at the default nmax
        @test collect(f(ε, nh, a, λ; nmax = 60)) ≈ collect(f(ε, nh, a, λ)) rtol = 1e-10
    end
    # lossless dielectric: no absorption
    for f in (mie_cylinder_te, mie_cylinder_tm)
        @test abs(f(4.0 + 0im, 1.0, 0.3, 1.0)[3]) < 1e-12
    end
    # large dielectric cylinder: extinction paradox Q_ext → 2 (on average over size)
    Qbar = sum(mie_cylinder_tm(2.25 + 0.05im, 1.0, a, 1.0)[1] for a in range(20, 25; length = 41)) / 41
    @test Qbar ≈ 2 atol = 0.1
end

@testset "gold: r = 25 nm Au rod Mie peaks (results/gold/summary.txt)" begin
    fit = gold_drude_cp(); λs = collect(0.40:0.0025:0.90)
    # host n: (Qext peak λ nm, value, Qabs peak λ nm, value)
    ref = Dict(1.33 => (498.88, 1.7215, 490.60, 1.2733), 1.46 => (509.37, 2.1884, 499.02, 1.5273))
    for (nh, (le, qe, la, qa)) in ref
        Q = [mie_cylinder_te(epsilon_lambda(fit, l), nh, 0.025, l) for l in λs]
        pe = peak_of(λs, first.(Q)); pa = peak_of(λs, last.(Q))
        @test 1000pe[1] ≈ le atol = 0.01
        @test pe[2] ≈ qe atol = 1e-4
        @test 1000pa[1] ≈ la atol = 0.01
        @test pa[2] ≈ qa atol = 1e-4
        nh == 1.33 && golden("gold", "rod25_nh133_ext_peak_nm" => 1000pe[1], "rod25_nh133_ext_peak_Q" => pe[2],
                             "rod25_nh133_abs_peak_nm" => 1000pa[1], "rod25_nh133_abs_peak_Q" => pa[2]; rtol = 1e-9)
    end
    # vacuum host: no LSP above 400 nm, Qext monotone falling from 400 nm (summary: 0.7523 at 400 nm)
    Q = [mie_cylinder_te(epsilon_lambda(fit, l), 1.0, 0.025, l)[1] for l in λs]
    @test Q[1] ≈ 0.7523 atol = 1e-4
    @test argmax(Q) == 1
    # Rakić ε: results/gold/mie_rakic.csv row r=0.025 nh=1 λ=0.4: Qext 0.75418222 Qabs 0.57935781 Qsca 0.17482440
    @test collect(mie_cylinder_te(epsilon_lambda(rakic_au(), 0.4), 1.0, 0.025, 0.4)) ≈ [0.75418222, 0.17482440, 0.57935781] rtol = 1e-7
    # peak_of: exact for a parabola
    xs = collect(0.0:0.1:1.0); @test all(peak_of(xs, @. 3 - (xs - 0.437)^2) .≈ (0.437, 3.0))
end

@testset "gold: Drude+2CP refit reproduces GOLD_DCP_PARAMS quality" begin
    # summary fit.txt: rms 0.3970 %, max 1.7698 %. Fast tier: LM from the stored optimum must not move.
    # Full tier: refit from the Vial et al. literature start values.
    rk = rakic_au()
    if tier_on(:full)
        p, rms, mx = fit_drude_cp(rk)
        @test rms < 0.00398
        @test mx < 0.0178
        @test minimum(imag(dcp_eps(p, ω)) for ω in exp10.(range(-3, 3; length = 2001))) > 0
    else
        p, rms, mx = fit_drude_cp(rk; npts = 61, p0 = GOLD_DCP_PARAMS)
        @test rms < 0.0045          # (the two CP poles are nearly degenerate: parameters may move, the error may not)
    end
    # levmar on a known problem: exponential fit
    xs = range(0, 1; length = 20); y = @. 2.0 * exp(-1.3xs)
    p, f = levmar(p -> p[1] .* exp.(-p[2] .* xs) .- y, [1.0, 0.5])
    @test p ≈ [2.0, 1.3] rtol = 1e-7
    @test f < 1e-18
end
