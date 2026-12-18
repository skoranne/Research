# src/spdc.jl: anisotropic RCWA with internal fields, χ2 overlap, absolute SPDC pair rates, SHG by reciprocity.
# References: results/spdc/{validation,scaling}.txt, results/ln_design/{summary,joint,joint_kcheck,shg_design}.txt,
# README "LN nonlinear-optics design".  SHG efficiency / structures: test/lib_rcwa.jl (verbatim from scripts/81_ln_design.jl).
addon("spdc.jl")
using .SPDC
isdefined(Main, :LIB_RCWA) || include(joinpath(@__DIR__, "lib_rcwa.jl"))
using LinearAlgebra

Kth(λF) = 299_792_458.0 * 1e-16 / (λF * 1e-6)^4     # SHG↔SPDC constant, results/ln_design/joint.txt (5.1939e15 at 1550)

@testset "materials: Zelmon LN, Malitson SiO2, 3m χ2 tensor in the X-cut lab frame" begin
    # Zelmon 1997 congruent LN (results/nlse/summary.txt (e): n_e 2.15554 @1064, 2.13756 @1550; n_o(1550) ≈ 2.2112)
    @test n_ln(1.064, :e) ≈ 2.15554 atol = 6e-6
    @test n_ln(1.55, :e) ≈ 2.13756 atol = 6e-6
    @test n_ln(1.55, :o) ≈ 2.2112 atol = 2e-4
    @test n_ln(1.55, :o) > n_ln(1.55, :e)                       # negative uniaxial
    for λ in (0.5, 0.775, 1.064, 1.55, 3.0), ax in (:e, :o)
        @test n_ln(λ, ax) == MetaFD.sellmeier_LN(λ, ax)          # one Sellmeier in the code base
    end
    @test n_sio2(1.55) ≈ 1.44402 atol = 2e-5                     # Malitson 1965
    @test n_sio2(0.775) ≈ 1.4539 atol = 2e-4
    e = eps_ln_xcut(1.55)
    @test e[2] ≈ n_ln(1.55, :e)^2 && e[1] ≈ n_ln(1.55, :o)^2 && e[3] == e[1]   # c-axis along lab y
    χ = chi2_ln_lab()
    @test χ[2, 2, 2] ≈ 50.4                                       # 2 d33 (lab y = crystal Z)
    @test χ[2, 1, 1] ≈ 8.8 && χ[2, 3, 3] ≈ 8.8                    # 2 d31 (Z XX, Z YY)
    @test χ[1, 1, 2] ≈ 8.8 && χ[3, 3, 2] ≈ 8.8                    # 2 d15 = 2 d24 = 2 d31 (Kleinman)
    @test χ[1, 1, 1] ≈ 4.2 && χ[1, 3, 3] ≈ -4.2 && χ[3, 3, 1] ≈ -4.2   # 2 d22, 2 d21 = −2 d22, 2 d16 = −2 d22
    @test all(χ[i, j, k] == χ[i, k, j] for i in 1:3, j in 1:3, k in 1:3)
    @test count(!iszero, χ) == 11
    @test chi2_ln_lab(d33 = 19.5)[2, 2, 2] ≈ 39.0
end

@testset "uniform-layer RCWA overlap == closed-form TE film overlap (results/spdc/validation.txt (1))" begin
    d = 0.68; S = film_structure(d); o = RCS.orders_1d(0); λp = 0.775
    sp = pump_solution(S, o, λp, :top, POLY)
    γs = Float64[]
    for (side, θs, λs) in ((:top, 0.3, 1.5), (:top, 0.6, 1.6), (:bottom, 0.2, 1.55), (:bottom, 0.5, 1.45))
        λi = 1 / (1 / λp - 1 / λs)
        ns = side === :top ? 1.0 : n_sio2(λs); kx = 2π * ns / λs * sin(θs)
        _, γ = spdc_point(S, o, sp, λs, λi, side, side, (kx, 0.0), χ252; nx = 4, ny = 1, nz = 24)
        fp = film_te_fields(λp, 0.0, 1.0, n_ln(λp, :e), n_sio2(λp), d, :top)
        fs = film_te_fields(λs, -kx, 1.0, n_ln(λs, :e), n_sio2(λs), d, side)
        fi = film_te_fields(λi, kx, 1.0, n_ln(λi, :e), n_sio2(λi), d, side)
        ga = film_gamma_te(fp, fs, fi, d, χ252[2, 2, 2])
        @test abs(abs(γ[1, 1]) / abs(ga) - 1) < 1e-10           # measured 2.2e-15
        push!(γs, abs(γ[1, 1]))
    end
    # validation.txt: |γ| 1.616004072667, 1.305811265888, 14.87579768197, 11.68977047862
    @test γs ≈ [1.616004072667, 1.305811265888, 14.87579768197, 11.68977047862] rtol = 1e-10
    golden("spdc", "film068_gamma_top_03_150" => γs[1], "film068_gamma_bot_02_155" => γs[3]; rtol = 1e-10)
    # closed-form TE film: continuity of E and ∂zE at both faces; free-standing quarter-wave limit is a pure phase
    A, B, k2 = film_te_fields(1.55, 0.0, 1.0, 2.0, 1.0, 1.55 / 8, :top)
    @test abs(k2 - 2π * 2 / 1.55) < 1e-12
end

@testset "index-matched film: rate == χ L sinc(ΔkL/2) closed form; L² growth; hand estimate (results/spdc/scaling.txt)" begin
    λp = 0.775; λs = 1.55; λi = 1 / (1 / λp - 1 / λs)
    match(λ) = (e = complex(n_ln(λ, :e)^2); (e, e, e))
    o = RCS.orders_1d(0)
    Δk = 2π * (n_ln(λp, :e) / λp - n_ln(λs, :e) / λs - n_ln(λi, :e) / λi)
    @test Δk ≈ 0.3309 atol = 1e-4                               # scaling.txt: Lc = π/Δk = 9.495 um
    ns, ni, np = n_ln(λs, :e), n_ln(λi, :e), n_ln(λp, :e)
    rates = Float64[]
    for L in (0.1, 1.0, 9.5)
        S = Structure(1.0, 1.0, 1, match, match, [Layer(L, eps_ln_xcut, true)])
        sp = pump_solution(S, o, λp, :top, POLY)
        r, _ = spdc_point(S, o, sp, λs, λi, :bottom, :bottom, (0.0, 0.0), χ252; nx = 1, ny = 1, nz = max(24, ceil(Int, 8L)))
        I = 2sin(Δk * L / 2) / Δk
        ref = pair_rate_density(χ252[2, 2, 2] * I, λs, λi, 1.0; ns, ni, np)
        @test r[2, 2] / ref ≈ 1 atol = 1e-9                     # scaling.txt: ratio 1.0000000000
        push!(rates, r[2, 2])
    end
    @test rates ≈ [1.874477, 185.7607, 6849.094] rtol = 1e-6   # scaling.txt (L = 0.1, 1.0, 9.5 um)
    golden("spdc", "matched_L1_rate_yy" => rates[2]; rtol = 1e-9)
    @test rates[2] / rates[1] ≈ 100 rtol = 0.01                 # ∝ L² for L ≪ Lc
    # hand estimate (n = 1, L = 1 um, |E| = 1, Δk = 0): 4.0837e+02 pairs/s/sr/nm/mW, from SI constants independently
    ω = 2π * 299_792_458.0 / 1.55e-6; χ = 2 * 25.2e-12; L = 1e-6; c = 299_792_458.0; ε0 = 8.8541878128e-12
    hand = ω^4 * (χ * L)^2 / (2 * (2π)^3 * ε0 * c^5) * (2π * c / 1.55e-6^2) * 1e-9 * 1e-3
    @test pair_rate_density(50.4 * 1.0, 1.55, 1.55, 1.0) ≈ hand rtol = 1e-12
    @test hand ≈ 408.37 rtol = 1e-4
    # rate ∝ |γ|², ∝ 1/A², obliquity factors
    @test pair_rate_density(2.0, 1.55, 1.55, 1.0) ≈ 4 * pair_rate_density(1.0, 1.55, 1.55, 1.0)
    @test pair_rate_density(1.0, 1.55, 1.55, 2.0) ≈ pair_rate_density(1.0, 1.55, 1.55, 1.0) / 4
    @test pair_rate_density(1.0, 1.55, 1.55, 1.0; cosi = 0.5) ≈ 2 * pair_rate_density(1.0, 1.55, 1.55, 1.0)
end

@testset "linearity: rate ∝ pump power, ∝ d33²; idler beyond the light cone gives zero" begin
    S = film_structure(0.3); o = RCS.orders_1d(0)
    sp1 = solve_rcwa(S, o, Incident(0.775, 0.0, 0.0, :top, POLY))
    sp2 = solve_rcwa(S, o, Incident(0.775, 0.0, 0.0, :top, (0.0im, sqrt(3.0) + 0im, 0.0im)))    # 3× pump power
    r1, γ1 = spdc_point(S, o, sp1, 1.55, 1.55, :top, :top, (0.0, 0.0), χ252; nx = 1, ny = 1, nz = 20)
    r2, γ2 = spdc_point(S, o, sp2, 1.55, 1.55, :top, :top, (0.0, 0.0), χ252; nx = 1, ny = 1, nz = 20)
    @test sum(r2) / sum(r1) ≈ 3 rtol = 1e-10
    @test γ2 ≈ sqrt(3) .* γ1 rtol = 1e-10
    r3, _ = spdc_point(S, o, sp1, 1.55, 1.55, :top, :top, (0.0, 0.0), chi2_ln_lab(d33 = 19.5); nx = 1, ny = 1, nz = 20)
    @test r3[2, 2] / r1[2, 2] ≈ (19.5 / 25.2)^2 rtol = 1e-10    # spdc_map.txt: 0.5988
    @test r3[1, 1] ≈ r1[1, 1] rtol = 1e-10                       # xx channel is d31 only
    # idler tangential wavevector outside the idler light cone: no propagating pair
    rz, γz = spdc_point(S, o, sp1, 1.55, 1.55, :top, :top, (1.2 * 2π / 1.55, 0.0), χ252; nx = 1, ny = 1, nz = 20)
    @test all(iszero, rz) && all(iszero, γz)
    # determinism: repeat is bit-identical
    r1b, _ = spdc_point(S, o, sp1, 1.55, 1.55, :top, :top, (0.0, 0.0), χ252; nx = 1, ny = 1, nz = 20)
    @test r1b == r1
end

@testset "SHG ↔ SPDC reciprocity K_yy = c·1e-16/λF⁴ and the film / dimer golden values (results/ln_design)" begin
    # film t = 0.3 on SiO2 (joint.txt / joint_kcheck.txt / shg_design.txt)
    S = film_structure(0.3); o = orders_for(S, 0)
    η0 = shg_eff(S, o, 1.55, χ252; only0 = true, sides = (:top,))
    ηall = shg_eff(S, o, 1.55, χ252)
    r = spdc_rate(S, o, 1.55, χ252; which = :all)
    @test η0 ≈ 1.53926e-17 rtol = 1e-5                          # joint.txt  η0/I = 1.53926e-17 cm²/W
    @test ηall ≈ 4.6249e-16 rtol = 1e-4                         # shg_design.txt film t=0.3: 4.6249e-16 (both sides)
    @test sum(r) ≈ 8.22336e-02 rtol = 1e-5                      # joint.txt SPDC = 8.22336e-02
    @test r[2, 2] / η0 / Kth(1.55) ≈ 1 atol = 1e-6              # joint_kcheck.txt K_yy/K_th = 1.000000
    @test r[1, 1] / sum(r) ≈ 0.028 atol = 1e-3                  # xx (d31) share 0.028
    @test Kth(1.55) ≈ 5.1939e15 rtol = 1e-4
    golden("spdc", "film03_shg_eta0_cm2W" => η0, "film03_shg_eta_all_cm2W" => ηall, "film03_spdc_rate" => sum(r); rtol = 1e-8)
    # SPDC-best dimer quasi-BIC (α = 0.1, Λ = 0.91246, M = 20): joint.txt η0/I 3.58983e-09, SPDC 1.86452e+07
    Sd = dimer_structure(BEST_DIMER_Λ, 0.3, 0.3, 0.7, 0.1); od = orders_for(Sd, 20)
    ηd = shg_eff(Sd, od, 1.55, χ252; M = 20, only0 = true, sides = (:top,))
    rd = spdc_rate(Sd, od, 1.55, χ252; M = 20, which = :all)
    @test ηd ≈ 3.58983e-9 rtol = 1e-4
    @test sum(rd) ≈ 1.86452e7 rtol = 1e-4
    @test rd[2, 2] / ηd / Kth(1.55) ≈ 1 atol = 1e-5
    @test sum(rd) / sum(r) > 1e8                                 # resonant enhancement over the film
    golden("spdc", "dimer01_M20_shg_eta0_cm2W" => ηd, "dimer01_M20_spdc_rate" => sum(rd); rtol = 1e-7)
end

@testset "patterned anisotropic metasurface: R+T = 1 (lossless), < 1 (lossy), Lorentz reciprocity" begin
    M = tier_on(:full) ? 5 : 3
    Sm = pillar_structure(0.9, 0.62, 0.68; r = 0.1); om = RCS.orders_rect(M)
    for λ in (0.775, 1.55)
        @test power_balance(solve_rcwa(Sm, om, Incident(λ, 0.0, 0.0, :top, POLY))) ≈ 1 atol = 1e-10   # validation.txt (4)
    end
    k = 2π / 1.55
    @test power_balance(solve_rcwa(Sm, om, Incident(1.55, 0.3k, 0.1k, :top, (1.0 + 0im, 0.0im, -0.3 + 0im) ./ hypot(1, 0.3)))) ≈ 1 atol = 1e-10
    Sl = SPDC.Structure(Sm.Lx, Sm.Ly, Sm.dim, Sm.sup, Sm.sub,
        [SPDC.Layer(L.d, L.bg === eps_ln_xcut ? eps_ln_lossy(100) : L.bg, L.bg_nl,
                    [SPDC.Block(b.x1, b.x2, b.y1, b.y2, eps_ln_lossy(100), b.nl) for b in L.blocks]) for L in Sm.layers])
    pb = power_balance(solve_rcwa(Sl, om, Incident(1.55, 0.0, 0.0, :top, POLY)))
    @test 0.5 < pb < 1 - 1e-4                                    # passive absorber
    # validation.txt (3): e_b · E_refl[a in, k||] == e_a · E_refl[b in, −k||]  (|Δ| ~ 1e-13)
    for (λ, θ, φ) in ((1.55, 0.3, 0.5), (0.775, 0.2, 1.1))
        k = 2π / λ; kx = k * sin(θ) * cos(φ); ky = k * sin(θ) * sin(φ)
        din = (sin(θ) * cos(φ), sin(θ) * sin(φ), cos(θ)); dout = (din[1], din[2], -din[3])
        sa = pol_basis(din); sb = pol_basis(dout)
        for (ia, ib) in ((1, 2), (2, 1), (1, 1), (2, 2))
            ea = ComplexF64.(sa[ia]); eb = ComplexF64.(sb[ib])
            v1 = sum(eb .* reflected_amplitude(solve_rcwa(Sm, om, Incident(λ, kx, ky, :top, ea))))
            v2 = sum(ea .* reflected_amplitude(solve_rcwa(Sm, om, Incident(λ, -kx, -ky, :top, eb))))
            @test abs(v1 - v2) < 1e-10 * max(abs(v1), 1e-2)
        end
    end
    # pol_basis is orthonormal and transverse
    d = plane_direction(1.0, 1.55, 0.3k, 0.2k, 1); s, p = pol_basis(d)
    @test abs(sum(s .* d)) < 1e-15 && abs(sum(p .* d)) < 1e-15 && abs(sum(s .* p)) < 1e-15 && sum(abs2, p) ≈ 1
end

@testset "truncation convergence of the pillar pair rate (results/spdc/validation.txt (5))" begin
    # M=3 14.14570, M=5 12.08311, M=7 11.71700, M=9 11.32498 pairs/s/sr/nm/mW (Λ 0.9, w 0.62, h 0.68 + 0.1 slab)
    Sm = pillar_structure(0.9, 0.62, 0.68; r = 0.1)
    Ms = tier_on(:full) ? (3, 5, 7) : (3,)
    ref = Dict(3 => 1.414570e1, 5 => 1.208311e1, 7 => 1.171700e1)
    vals = Float64[]
    for M in Ms
        o = RCS.orders_rect(M)
        r = spdc_rate(Sm, o, 1.55, χ252; M, nz = 24)
        @test r ≈ ref[M] rtol = 1e-5
        push!(vals, r)
    end
    golden("spdc", "pillar09_M3_rate" => vals[1]; rtol = 1e-7)
    tier_on(:full) && @test abs(vals[3] - vals[2]) < abs(vals[2] - vals[1])     # Cauchy-like decrease
end

@testset "quasi-BIC dimers: Q-capped SHG optimum, threaded == serial η_SHG(λ) on the line" begin
    M = 15
    # recommended SHG design: α = 0.15, Λ = 0.91659, λr 1.5499808 (shg_design.csv); Qm = 2e3 peak η/I 1.104e-10 cm²/W
    # SPDC-best α = 0.10, Λ = 0.91246; Qm = 2e3 peak 7.558e-11 cm²/W (shg_design.txt / README)
    function capped_peak(Λ, α, λ0; nit)
        S = dimer_structure(Λ, 0.3, 0.3, 0.7, α; mat = eps_ln_lossy(2e3)); o = orders_for(S, M)
        f(λ) = shg_eff(S, o, λ, χ252; M)
        a, b = λ0 - 1.2e-3, λ0 + 1.2e-3                             # golden-section on the (broad, ~1.4 nm) capped line
        g = (sqrt(5) - 1) / 2; c = b - g * (b - a); d = a + g * (b - a); fc = f(c); fd = f(d)
        for _ in 1:nit
            fc > fd ? (b = d; d = c; fd = fc; c = b - g * (b - a); fc = f(c)) : (a = c; c = d; fc = fd; d = a + g * (b - a); fd = f(d))
        end
        max(fc, fd)
    end
    # fast: 8 golden-section steps (bracket 1.1e-4 um ≪ capped FWHM ~1.4 nm, peak error ≲ 1e-4 relative)
    η15 = capped_peak(0.9165913753949914, 0.15, 1.5499808; nit = 8)
    @info "capped SHG peak α=0.15 (shg_design.csv: 1.10366e-10)" η15
    @test η15 ≈ 1.1036574854120775e-10 rtol = 3e-3
    golden("spdc", "dimer015_Qm2e3_peak" => η15; rtol = 1e-6)
    if tier_on(:full)
        η10 = capped_peak(0.9124635640338857, 0.10, 1.55000768; nit = 14)
        @info "capped SHG peak α=0.10 (shg_design.csv: 7.5575e-11)" η10
        @test η10 ≈ 7.557502548112446e-11 rtol = 3e-3              # measured 7.5577e-11
        @test η15 > η10                                            # critical coupling: α = 0.15 beats the higher-Q α = 0.1
    end
    # lossless line of α = 0.15 (FWHM_η ≈ 0.69 nm at 1.54998): threaded evaluation must equal serial bit for bit
    S = dimer_structure(0.9165913753949914, 0.3, 0.3, 0.7, 0.15); o = orders_for(S, M)
    η(λ) = shg_eff(S, o, λ, χ252; M)
    λs = collect(range(1.5492, 1.5508, length = 6))
    ser = [η(x) for x in λs]
    @test maximum(ser) / minimum(ser) > 3                        # the sweep spans the line
    @test 2e-10 < maximum(ser) <= 1.4889124267175214e-9 * 1.01   # below the refined lossless peak (shg_design.csv)
    for rep in 1:1
        thr = fetch.([Threads.@spawn η(x) for x in λs])
        @test maximum(abs.(thr .- ser) ./ ser) <= 1e-10
    end
    @test [η(x) for x in λs[1:2]] == ser[1:2]                    # repeat is bit-identical
end

@testset "negative / argument checks" begin
    S2 = pillar_structure(0.9, 0.62, 0.68)
    oc = RCS.orders_circ_fmmax(0.9, 0.9, 49)
    @test_throws ArgumentError solve_rcwa(S2, oc, Incident(1.55, 0.0, 0.0, :top, POLY))   # Li needs rectangular orders
    # lossy LN proxy is passive (Im ε > 0) and the lossless models are real
    @test all(imag.(eps_ln_lossy(2e3)(1.55)) .> 0)
    @test all(iszero ∘ imag, eps_ln_xcut(1.55)) && all(iszero ∘ imag, eps_sio2(0.775))
    # bottom incidence on a film: same R+T bookkeeping via reciprocity of transmission t(top→bottom) = t(bottom→top) (TE, normal)
    S = film_structure(0.5); o = RCS.orders_1d(0)
    st = solve_rcwa(S, o, Incident(1.55, 0.0, 0.0, :top, POLY)); sb = solve_rcwa(S, o, Incident(1.55, 0.0, 0.0, :bottom, POLY))
    tt = reflected_amplitude(st; side = :bottom)[2]; tb = reflected_amplitude(sb; side = :top)[2]
    # E-field transmission obeys n_in t_in→out / n_out... reciprocity for E: t_12 / n_2 ... use the flux-normalised form
    n1 = 1.0; n3 = n_sio2(1.55)
    @test abs(abs2(tt) * n3 / n1 - abs2(tb) * n1 / n3) < 1e-12
end
