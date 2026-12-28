# src/hetero_pic.jl: SiN + TFLN heterogeneous-integration models used by scripts/88_skywater_tfln.jl.
# References: results/skywater_tfln/{modes,eo,rf,mzi,transition,fiber,nonlinear}.txt. Tests use small grids (no results/ writes).
addon("hetero_pic.jl")
using .HeteroPIC
using LinearAlgebra, SpecialFunctions, Random

const HPm = HeteroPIC

@testset "materials: Li Si, Luke Si3N4, Malitson SiO2, shared Zelmon LN, Rakić Au, InGaAs" begin
    @test n_si(1.55) ≈ 3.47532 atol = 1e-4         # Li 1980 fit (293 K); tabulated 3.4757 at 1550 nm
    @test abs(n_si(1.55) - 3.4757) < 5e-4
    @test n_si(1.31) > n_si(1.55)                    # normal dispersion
    @test n_sin(1.55) ≈ 1.9963 atol = 5e-4           # Luke et al. 2015: 1.996 at 1550 nm
    @test HPm.n_sio2(1.55) ≈ 1.44402 atol = 2e-5         # Malitson 1965
    for λ in (0.775, 1.31, 1.55); @test HPm.n_ln(λ, :e) == MetaFD.sellmeier_LN(λ, :e); end
    e = eps_au(1.55)
    @test real(e) < -50 && imag(e) > 0               # metal, passive (e^{-iωt})
    @test imag(n_ingaas(1.55)) ≈ 6.8e5 * 1.55e-6 / (4π) rtol = 1e-12   # k = αλ/4π
end

@testset "analytic slabs: bisection vs complex transfer matrix; cut-off" begin
    λ = 1.55; nc = HPm.n_ln(λ); ns = HPm.n_sio2(λ)
    for pol in (:TE, :TM), t in (0.3, 0.6, 1.2)
        a = slab_neff(nc, ns, 1.0, t, λ; pol)
        b = multilayer_neff(ComplexF64[ns^2, nc^2, 1.0], [0, t, 0], λ, a + 0.01; pol)
        @test real(b) ≈ a atol = 1e-11
        @test abs(imag(b)) < 1e-12
    end
    @test isnan(slab_neff(1.5, 1.45, 1.45, 0.05, 1.55; m = 1))              # below cut-off of TE1
    @test slab_neff(nc, ns, 1.0, 0.6, λ; pol = :TM) < slab_neff(nc, ns, 1.0, 0.6, λ)   # TM below TE
end

@testset "1D scalar FD modes converge at order 2 to the analytic TE slab" begin
    λ = 1.55; nc = HPm.n_ln(λ); ns = HPm.n_sio2(λ); an = slab_neff(nc, ns, 1.0, 0.6, λ)
    hs = [0.02, 0.01, 0.005]; err = Float64[]
    for h in hs
        ys = collect(-2:h:3); e = [y < 0 ? ns^2 : y < 0.6 ? nc^2 : 1.0 for y in ys]
        n, Ψ = slab_modes(e, h, λ; nmodes = 2)
        push!(err, abs(real(n[1]) - an))
        @test sum(Ψ[:, 1] .^ 2) * h ≈ 1 atol = 1e-12
        @test abs(sum(Ψ[:, 1] .* Ψ[:, 2]) * h) < 1e-10
    end
    @test 1.9 < conv_order(hs, err) < 2.1
    @test err[end] < 3e-5
end

@testset "2D semi-vectorial TE solver: separability, TM-type x operator, metal loss vs transfer matrix" begin
    λ = 1.55; k0 = 2π / λ; nc = HPm.n_ln(λ); ns = HPm.n_sio2(λ)
    # ε(y) only: β² = β_y² + discrete Dirichlet x eigenvalue (exact separation of the discrete operator)
    h = 0.02; nx = 41; ys = collect(-1.5:h:2.0)
    ey = [y < 0 ? ns^2 : y < 0.6 ? nc^2 : 1.0 for y in ys]
    E = repeat(ey', nx, 1)
    n2d, _ = te_modes(E, h, h, λ)
    ny_, _ = slab_modes(ey, h, λ)
    λx = -(2 - 2cos(π / (nx + 1))) / h^2
    @test real(n2d[1])^2 * k0^2 ≈ real(ny_[1])^2 * k0^2 + λx rtol = 1e-10
    # ε(x) only, E normal to the layers: the x operator is the TM slab equation
    an = slab_neff(nc, ns, 1.0, 0.6, λ; pol = :TM); err = Float64[]; hs = [0.02, 0.01, 0.005]
    for hx in hs
        xs = collect(-2:hx:3); e = reshape([x < 0 ? ns^2 : x < 0.6 ? nc^2 : 1.0 for x in xs], :, 1)
        n, _ = te_modes(e, hx, 1.0, λ; nshift = 1.9)
        push!(err, abs(real(sqrt(n[1]^2 + 2 / k0^2)) - an))
    end
    @test 1.9 < conv_order(hs, err) < 2.1
    # Au 0.6 um above an LN slab (E normal to the metal): FD vs complex transfer matrix (modes.txt (1))
    d = 0.6; ea = eps_au(λ); hx = 0.005
    xs = collect(-2:hx:(0.6 + d + 1.8))
    e = reshape(ComplexF64[x < 0 ? ns^2 : x < 0.6 ? nc^2 : x < 0.6 + d ? ns^2 : x < 0.9 + d ? ea : ns^2 for x in xs], :, 1)
    ref = multilayer_neff(ComplexF64[ns^2, nc^2, ns^2, ea, ns^2], [0, 0.6, d, 0.3, 0], λ, 1.89; pol = :TM)
    n, _ = te_modes(e, hx, 1.0, λ; nshift = real(ref)); nn = sqrt(n[1]^2 + 2 / k0^2)
    @test real(nn) ≈ real(ref) atol = 3e-5
    @test imag(nn) ≈ imag(ref) rtol = 5e-3
    @test imag(ref) > 0
end

@testset "TFLN rib TE00 (coarse grid golden) and SHG / Kerr overlap integrals" begin
    λ = 1.55; h = 0.04; xs = collect(-2.5:h:2.5); ys = collect(-1.6:h:1.8)
    r = [HPm.Rect(-1e3, 1e3, -1e3, 0.0, :sio2), HPm.Rect(-1e3, 1e3, 0.0, 0.3, :ln), HPm.Rect(-0.6, 0.6, 0.0, 0.6, :ln)]
    ep(λ) = m -> m === :ln ? HPm.n_ln(λ, :e)^2 : m === :sio2 ? HPm.n_sio2(λ)^2 : 1.0
    E1 = paint_eps(xs, ys, r, :air, ep(λ)); n1, F1 = te_modes(E1, h, h, λ)
    E2 = paint_eps(xs, ys, r, :air, ep(λ / 2)); n2, F2 = te_modes(E2, h, h, λ / 2)
    @test HPm.n_sio2(λ) < real(n1[1]) < HPm.n_ln(λ)
    @test real(n2[1]) > real(n1[1])                                    # Δk = 2β1 − β2 < 0 (un-poled)
    lnm = real.(paint_eps(xs, ys, r, :air, m -> m === :ln ? 1.0 : 0.0)) .> 0.5
    ia = inv_aovl(F1[1], F2[1], lnm, h, h); Ae = aeff_kerr(F1[1], lnm, h, h)
    @test 0 < ia < 1 / Ae * 1.5 && 0.3 < Ae < 2.0
    @test inv_aovl(F1[1], F1[1], trues(size(lnm)), h, h) ≤ 1 / aeff_kerr(F1[1], trues(size(lnm)), h, h)   # Cauchy-Schwarz (ΣE³)² ≤ ΣE²ΣE⁴
    golden("heteropic", "rib_neff_1550_h04" => real(n1[1]), "rib_neff_775_h04" => real(n2[1]); rtol = 1e-7)
    # η0 scaling: ∝ d², ∝ 1/λ² (fixed overlap)
    @test shg_eta0(1.55, 2.0, 2.1, 1.0; d = 2D33) ≈ 4shg_eta0(1.55, 2.0, 2.1, 1.0) rtol = 1e-12
    @test shg_eta0(1.55, 2.0, 2.0, 1.0) ≈ 8π^2 * D33^2 / (HPm.EPS0 * HPm.C0 * 8.0 * 1.55e-6^2) * 1e12 rtol = 1e-12
end

@testset "electrostatics: parallel plate exact, CPS on a half-space ε_eff = (1+εr)/2, capacitance vs conformal map" begin
    # parallel plate: electrodes fill rows j = 1 and j = n; zero-flux sides -> uniform field, C = ε0 εy W / d exactly
    h = 0.1; xs = collect(0:h:4.0); ys = collect(0:h:2.0)
    tag = zeros(Int, length(xs), length(ys)); tag[:, 1] .= 1; tag[:, end] .= 2
    ex = fill(7.0, size(tag)); ey = fill(3.0, size(tag))
    φ = electrostatic(ex, ey, tag, (1.0, 0.0), h, h)
    @test maximum(abs.(φ[:, 11] .- 0.5)) < 1e-12
    @test capacitance(φ, ex, ey, h, h, 1.0; tag) ≈ HPm.EPS0 * 3.0 * length(xs) * h / 2.0 rtol = 1e-10   # nx columns of width h
    Exf, Eyf = efield(φ, h, h)
    @test Eyf[20, 10] ≈ 0.5 rtol = 1e-10
    @test abs(Exf[20, 10]) < 1e-12
    # coplanar strips (gap 2, width 4) on a half-space εr: C/C_air = (1+εr)/2 (quasi-static, exact for zero thickness)
    g = 2.0; w = 4.0; h = 0.1; xs = collect(-30:h:30); ys = collect(-30:h:30)
    rects = [HPm.Rect(-g / 2 - w, -g / 2, -h / 2, h / 2, :au, 1), HPm.Rect(g / 2, g / 2 + w, -h / 2, h / 2, :au, 2)]
    tag = paint_tag(xs, ys, rects)
    C = map((1.0, 10.0)) do er
        E = paint_eps(xs, ys, [HPm.Rect(-1e3, 1e3, -1e3, 0.0, :d)], :air, m -> m === :d ? er : 1.0)
        capacitance(electrostatic(E, E, tag, (1.0, 0.0), h, h), E, E, h, h, 1.0; tag)
    end
    @test C[2] / C[1] ≈ 5.5 rtol = 5e-3
    k = g / (g + 2w); Can = HPm.EPS0 * ellipk(1 - k^2) / ellipk(k^2)       # CPS in air (both half-spaces)
    @test C[1] ≈ Can rtol = 3e-2                                       # finite box and one-cell strips: ~1 %
end

@testset "EO overlap, Vπ·L, MZI transfer and travelling-wave response" begin
    # uniform RF field V/g everywhere: Γ = optical power fraction in LN
    E = rand(MersenneTwister(1), 20, 10) .+ 0im; mask = falses(20, 10); mask[5:12, 3:6] .= true
    @test eo_overlap(E, fill(2.0 / 5.0, 20, 10) .* mask, trues(20, 10), 2.0, 5.0) ≈ power_fraction(E, mask) rtol = 1e-12
    ne = HPm.n_ln(1.55)
    @test vpil_pushpull(1.55, 5.0, 1.0) ≈ 1.55e-6 * 5e-6 / (2 * ne^3 * 30.9e-12) * 100 rtol = 1e-12
    # MZI: identical couplers κ = 0.5 + δ: worst crosstalk 4δ²; lossless; perfect couplers
    for δ in (0.01, 0.03, 0.08)
        @test mzi_extinction(0.5 + δ, 0.5 + δ)[3] ≈ 10log10(4δ^2) atol = 1e-3
    end
    for φ in (0.0, 0.7, 2.0, π); b, c = mzi(0.37, 0.61, φ); @test b + c ≈ 1 atol = 1e-14; end
    @test mzi(0.5, 0.5, 0.0)[2] ≈ 1 atol = 1e-14
    @test mzi(0.5, 0.5, π)[1] ≈ 1 atol = 1e-14
    t2 = 0.9; xt = mzi_extinction(0.5, 0.5; t2)[3]
    @test xt ≈ 10log10((1 - t2)^2 / ((1 - t2)^2 + (1 + t2)^2)) atol = 1e-3       # loss imbalance floor
    # walk-off: |H| = |sinc(u/2)|, 3 dB at u/2 = 1.39156 -> f = 1.39156 c/(π Δn L)
    L = 1.0; Δn = 0.1
    @test f3db(L, Δn) ≈ 1.391557 * HPm.C0 / (π * Δn * L * 1e-2) / 1e9 rtol = 1e-5
    @test eo_response(0.0, L, Δn) == 1.0
    # electrode loss only: |H| = (1 − e^{−a})/a with a = α0 √f L / (20/ln 10) (field Np)
    f = 40.0; α0 = 0.5; a = α0 * sqrt(f) * 2.0 / (20 / log(10))
    @test eo_response(f, 2.0, 0.0; α0) ≈ (1 - exp(-a)) / a rtol = 1e-12
    @test f3db(2.0, 0.0; α0) < f3db(1.0, 0.0; α0) && f3db(1.0, Δn; α0 = 0.5) < f3db(1.0, Δn)
end

@testset "fiber modes: Marcuse MFD, Gaussian overlaps, propagation" begin
    @test 2marcuse_w(1.55) ≈ 10.4 atol = 0.3             # SMF-28: 10.4 ± 0.5 um
    @test 2marcuse_w(1.31) ≈ 9.2 atol = 0.3              # SMF-28: 9.2 ± 0.4 um
    h = 0.05; xs = collect(-15:h:15)
    A = [gauss_field(x, y, 3.0, 0.0, 1.55, 1.444) for x in xs, y in xs]
    B = [gauss_field(x - 0.8, y, 2.0, 0.0, 1.55, 1.444) for x in xs, y in xs]
    @test overlap2d(A, B) ≈ gauss_overlap_1d(3.0, 2.0, 0.8) * gauss_overlap_1d(3.0, 2.0) rtol = 1e-8
    @test overlap2d(A, A) ≈ 1 rtol = 1e-12
    # propagated beam: overlap with the waist field = 1/(1 + (z/2zR)²) per 2D (both axes): |2/(2 − i z/zR)|²
    z = 40.0; zR = π * 9.0 * 1.444 / 1.55
    Az = [gauss_field(x, y, 3.0, z, 1.55, 1.444) for x in xs, y in xs]
    @test overlap2d(Az, A) ≈ 1 / (1 + (z / (2zR))^2) rtol = 1e-6
end

@testset "nonlinear coupled modes: undepleted SHG, Manley-Rowe, cascade, TPA/FCA" begin
    η0 = 2e5; Δk = -1.5e6; L = 2e-4
    z, A1, A2 = cmt_shg(1e-3, η0, Δk, L; nz = 20000)
    @test abs2(A2[end]) ≈ η0 * 1e-6 * (2 / Δk)^2 * sin(Δk * L / 2)^2 rtol = 1e-4   # undepleted, sinc²
    @test maximum(abs.(abs2.(A1) .+ abs2.(A2) .- 1e-3)) < 1e-15                     # Manley-Rowe
    _, B1, B2 = cmt_shg(1.0, 1e4, 0.0, 1e-2; nz = 4000)                              # phase matched: tanh²
    @test abs2(B2[end]) ≈ tanh(sqrt(1e4) * 1e-2)^2 rtol = 1e-8
    P = 50.0; L2 = 0.01; _, C1, _ = cmt_shg(P, η0, Δk, L2; nz = 200000)
    @test angle(C1[end] / C1[1]) ≈ η0 * P * L2 / Δk rtol = 2e-2                      # cascaded phase, |Δk|L ≫ 1
    # TPA only: P(L) = P0 / (1 + β P0 L / A); Kerr phase γ ∫P
    β = 0.8e-11; Aeff = 0.1e-12; P0 = 0.5; Ls = 1e-3
    Pout, φ = cmt_kerr_tpa(P0, Ls; γ = 200.0, βtpa = β, aeff = Aeff, σfca = 0.0)
    @test Pout ≈ P0 / (1 + β * P0 * Ls / Aeff) rtol = 1e-10
    @test φ ≈ 200.0 * Aeff / β * log(1 + β * P0 * Ls / Aeff) rtol = 1e-6
    # TPA + FCA: implicit solution G(P) = (c/b²) ln((b + cP)/P) − 1/(bP), G(P_L) − G(P0) = −L
    τ = 1e-9; σ = 1.45e-21; hν = HPm.HPL * HPm.C0 / 1.55e-6
    b = β / Aeff; c = σ * β * τ / (2hν * Aeff^2)
    PL, _ = cmt_kerr_tpa(P0, Ls; γ = 0.0, βtpa = β, aeff = Aeff, σfca = σ, τ)
    G(p) = c / b^2 * log((b + c * p) / p) - 1 / (b * p)
    @test G(PL) - G(P0) ≈ -Ls rtol = 1e-8
end

@testset "plane-wave SVEA: Kerr SPM, non-SVEA cascade factor, Lorentz fit" begin
    ω = 2π / 1.55; n1 = 1.89; n2 = 2.1
    _, a1, _ = svea_chi2(0.8, ω, n1, n2, 1.9, 0.0, 0.02, 30.0; nz = 3000)
    @test angle(a1[end] / a1[1]) ≈ 3ω * 0.02 * 0.64 * 30.0 / (8n1) rtol = 1e-10
    k1 = ω * n1; k2 = 2ω * n2
    _, b1, _ = svea_chi2(1.0, ω, n1, n2, 1.9, 0.02, 0.0, 400.0; nz = 40000)
    _, c1, _ = svea_chi2(1.0, ω, n1, n2, 1.9, 0.02, 0.0, 400.0; nz = 40000, nonsvea = false)
    @test angle(b1[end] / b1[1]) / angle(c1[end] / c1[1]) ≈ 2k2 / (2k1 + k2) rtol = 3e-3
    Δk = 2k1 - k2; φsv = ω^2 * 0.02^2 * 400.0 / (4n1 * n2 * Δk)
    @test angle(c1[end] / c1[1]) ≈ φsv rtol = 3e-2                    # asymptotic cascade (|Δk|L ≈ 650)
    einf, Δε, ω0 = lorentz_fit2(1.89, 1.55, 2.09, 0.775)
    m = Material(eps_inf = einf, poles = [lorentz(Δε, ω0)])
    @test real(sqrt(epsilon_lambda(m, 1.55))) ≈ 1.89 rtol = 1e-12
    @test real(sqrt(epsilon_lambda(m, 0.775))) ≈ 2.09 rtol = 1e-12
    @test_throws ErrorException lorentz_fit2(1.89, 1.55, 2.09, 0.775; λ0 = 0.2)   # eps_inf < 1: refused
end

@testset "SiN -> TFLN taper: stack, EME golden, Landau-Zener, FDTD compact-4 vs EME (L = 5 um)" begin
    s = TaperSpec(L = 20.0)
    @test HPm.taper_widths(s, -1.0) == (s.w_sin0, s.w_ln_tip) && HPm.taper_widths(s, 25.0) == (0.0, s.w_ln)
    @test lateral_index(2.0, 1.444, 0.0, 1.55) == 1.444 && lateral_index(2.0, 1.444, 1.0, 1.55) < 2.0
    xs = collect(s.xlo:0.02:s.xhi)
    e = taper_stack(s, xs, 0.0); h = 0.02
    @test sum(e .* h) ≈ HPm.n_sio2(1.55)^2 * (s.xhi - s.xlo + h) + (lateral_index(n_sin(1.55), HPm.n_sio2(1.55), s.w_sin0, 1.55)^2 - HPm.n_sio2(1.55)^2) * s.t_sin +
                       (lateral_index(HPm.n_ln(1.55), HPm.n_sio2(1.55), s.w_ln_tip, 1.55)^2 - HPm.n_sio2(1.55)^2) * s.t_ln rtol = 1e-10    # cell averaging is conservative
    ηl, ηt = taper_eme(s, xs; dy = 0.05)
    @test ηt ≤ 1 + 1e-9 && ηl ≤ ηt
    golden("heteropic", "eme_L20" => ηl; rtol = 1e-6)                  # results/skywater_tfln/transition.txt
    @test taper_eme(TaperSpec(L = 80.0), xs; dy = 0.1)[1] > 0.999        # adiabatic limit
    @test lz_transfer(0.1, 0.0) == 1.0 && lz_transfer(0.0, 1.0) == 0.0
    @test lz_transfer(0.05, 0.2) ≈ 1 - exp(-2π * 0.0025 / 0.2) rtol = 1e-14
    s5 = TaperSpec(L = 5.0)
    ηc = taper_fdtd(s5, 0.04) / taper_fdtd(s5, 0.04; ref = true)
    ηe = taper_eme(s5, collect(s5.xlo:0.02:s5.xhi); dy = 0.05)[1]
    @test ηc ≈ ηe atol = 1.5e-2                                         # independent methods (EME has no reflection / radiation return)
    golden("heteropic", "fdtd_c4_L5_h04" => ηc; rtol = 1e-6)
end

@testset "1D time domain: Pockels phase (compact-4 ≫ Yee) and χ2 cascade vs CMT" begin
    n0 = 1.888; Lsim = 40.0; Δn = 1.55 / (2Lsim)
    err(s) = ((a0, Lh) = arm_phase_1d(n0, Lsim; scheme = s, nbg = n0); (a1, _) = arm_phase_1d(n0 + Δn, Lsim; scheme = s, nbg = n0);
              abs(mod(angle(a1 / a0), 2π) / (2π / 1.55 * Δn * Lh) - 1))
    ec = err(:compact4); ey = err(:yee2)
    @info "Pockels phase rel. error" ec ey
    @test ec < 1.5e-3                 # residual = leapfrog time error + compact-4 space error (opposite signs), ≤ 7e-4
    @test ey > 5ec
    if tier_on(:fast)
        n1 = 1.888; n2 = 2.095
        lin = nl1d(; n1, n2, χ2 = 0.0, Lnl = 30.0, ppw = 20, nprobe = 16); r = nl1d(; n1, n2, Lnl = 30.0, ppw = 20, nprobe = 16)
        A1 = abs(lin.a1[1])
        _, c1, _ = svea_chi2(A1, 2π / 1.55, n1, n2, r.n0, 0.05, 0.0, 30.0; nz = 3000)
        idx = [round(Int, d / 30 * 3000) + 1 for d in r.dz]
        φf = angle.(r.a1 ./ lin.a1); φc = angle.(c1[idx] ./ A1)
        sl(y) = (x = r.dz; sum((x .- sum(x) / length(x)) .* y) / sum((x .- sum(x) / length(x)) .^ 2))
        @test sl(φf) / sl(φc) ≈ 1 atol = 1.5e-2                          # nonlinear.txt: 1.003 on the 60 um run
        @test r.fails == 0
    end
end
