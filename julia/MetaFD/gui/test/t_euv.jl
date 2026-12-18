# EUV multilayer mirror designer (gui/server/euv_api.jl, module EUVML = EM; page static/views/euv.js).
#   fast : Henke-derived δ, β vs CXRO's own calculator; density / formula; Fresnel (s, p) single interface; Névot–Croce and
#          Debye–Waller against closed forms (oblique, so a missing cos θ shows); σ → 0 limit and σ² scaling; Parratt ==
#          transfer matrix == Abelès == an independent characteristic matrix written here (random stacks, 1e-12);
#          R + T + ΣA = 1 from the field integral; |E_y| continuity; Bragg peak vs the refraction-corrected Bragg law;
#          N → ∞ saturation vs the Bloch eigenvector; optimiser; golden preset numbers; published Mo/Si range; bad input 4xx.
#   full : the independent full-wave FDTD (solver euv_ml_fdtd, src/euv_fdtd.jl with every layer gridded) on the ideal Mo/Si
#          design, through the real job pipeline.
using Random, LinearAlgebra

euv_presets_() = GET("/api/euv/presets")["presets"]
euv_preset(name) = euv_presets_()[findfirst(p -> p["name"] == name, euv_presets_())]
"Stack document from constant-index layers [(n, d)] (no cap), N = 1."
function euv_const_doc(ls, nsub; σ = 0.0, θ = 6.0, λ = 13.5)
    Dict{String,Any}("lambda_nm" => λ, "theta_deg" => θ, "pol" => "s", "sigma_nm" => σ, "N" => 1, "cap" => Any[],
        "period" => Any[Dict("material" => Dict("n" => [real(n), imag(n)]), "d_nm" => d) for (n, d) in ls],
        "substrate" => Dict("n" => [real(nsub), imag(nsub)]))
end
"Independent characteristic-matrix reflection written here (Born & Wolf; U = E_y for s, H_y for p; σ = 0)."
function euv_charmat(ns, ds, λ, θ, pol)
    k0 = 2π / λ; s = sind(θ)
    kz(n) = (q = k0 * sqrt(complex(n^2 - s^2)); imag(q) < 0 ? -q : q)
    Y(n) = pol == :s ? kz(n) : kz(n) / n^2
    M = Matrix{ComplexF64}(I, 2, 2)
    for (n, d) in zip(ns[2:end-1], ds)
        δ = kz(n) * d; y = Y(n)
        M = M * [cos(δ) -im*sin(δ)/y; -im*y*sin(δ) cos(δ)]
    end
    A = M * [1.0, Y(ns[end])]
    (A[1] * Y(ns[1]) - A[2]) / (A[1] * Y(ns[1]) + A[2])
end

"erf, Abramowitz & Stegun 7.1.26 (|error| < 1.5e-7)."
function euv_erf(x)
    t = 1 / (1 + 0.3275911abs(x))
    copysign(1 - (((((1.061405429t - 1.453152027)t) + 1.421413741)t - 0.284496736)t + 0.254829592)t * exp(-x^2), x)
end
"The stack with every sharp interface replaced by an erf profile of ε of width σ, sliced into dz layers (all sharp)."
function euv_graded(st, σ; dz = 0.01)
    tops = vcat(0.0, cumsum(st.d)); ε = st.n .^ 2
    zs = collect(-6σ + dz / 2:dz:tops[end] + 6σ)
    ns = ComplexF64[1.0]
    for z in zs
        e = ε[1]
        for j in eachindex(tops)
            e += (ε[j+1] - ε[j]) * (1 + euv_erf((z - tops[j]) / (sqrt(2) * σ))) / 2
        end
        push!(ns, sqrt(e))
    end
    push!(ns, st.n[end])
    EM.Stack(ns, fill(dz, length(zs)), zeros(length(zs) + 1), fill("g", length(ns)))
end

@testset "Henke f1, f2 -> δ, β against CXRO's calculator at 13.5 nm" begin
    r = GET("/api/euv/materials")
    rows = Dict(m["name"] => m for m in r["materials"])
    # gui/data/euv/cxro_reference_13p5nm.txt (getdb.pl, same densities). Measured max |rel| 6.8e-4 (Si δ: δ_Si ≈ 1e-3 sits
    # next to the L2,3 edge, so interpolation detail shows); the brief asks ~1 %, we hold 2e-3.
    for name in ("Mo", "Si", "MoS2", "Ru", "B4C", "C", "MoSi2", "SiO2", "S")
        m = rows[name]
        @test haskey(m, "cxro_delta")
        @test abs(m["err_delta"]) < 2e-3
        @test abs(m["err_beta"]) < 2e-3
    end
    @test rows["Mo"]["delta"] ≈ 0.0762064755 rtol = 2e-3                    # CXRO Mo 13.5 nm
    @test rows["Si"]["beta"] ≈ 0.00182646094 rtol = 2e-3
    @test rows["MoS2"]["delta"] ≈ 0.0372495875 rtol = 2e-3
    @test all(m["beta"] > 0 for m in r["materials"])                         # passive (e^{-iωt}: Im n ≥ 0)
    # also the numbers used by src/euv_fdtd.jl (N_Mo = 0.9238 + 0.0064i, N_Si = 0.9990 + 0.0018i)
    @test EM.index_henke("Mo", 10.22, 13.5) ≈ 0.9238 + 0.0064im atol = 1e-4
    @test EM.index_henke("Si", 2.33, 13.5) ≈ 0.9990 + 0.0018im atol = 1e-4
end

@testset "density and formula: δ, β ∝ ρ; compound = sum of its atoms" begin
    n1 = EM.index_henke("MoS2", 5.06, 13.5); n2 = EM.index_henke("MoS2", 2 * 5.06, 13.5)
    @test (1 - real(n2)) ≈ 2 * (1 - real(n1)) rtol = 1e-12
    @test imag(n2) ≈ 2 * imag(n1) rtol = 1e-12
    # MoS2 at ρ = (mixture of 1 Mo + 2 S formula units): δ(MoS2) = δ_Mo(ρ_Mo') + δ_S(ρ_S') with partial densities
    ρ = 5.06; M = EM.MASS["Mo"] + 2EM.MASS["S"]
    nMo = EM.index_henke("Mo", ρ * EM.MASS["Mo"] / M, 13.5); nS = EM.index_henke("S", ρ * 2EM.MASS["S"] / M, 13.5)
    @test (1 - real(n1)) ≈ (1 - real(nMo)) + (1 - real(nS)) rtol = 1e-12
    @test imag(n1) ≈ imag(nMo) + imag(nS) rtol = 1e-12
    # absolute: far above every edge f1 → Z (free electrons): δ = r_e λ² n_e / 2π for C at λ = 0.2 nm (6.2 keV), within 1 %
    nC = EM.index_henke("C", 2.2, 0.2)
    ne = 2.2 / 12.011 * 6.02214076e23 * 1e-21 * 6
    @test (1 - real(nC)) ≈ 2.8179403262e-6 * 0.2^2 / (2π) * ne rtol = 0.01
    @test EM.parse_formula("Si3N4") == [("Si", 3.0), ("N", 4.0)]
    @test_throws ArgumentError EM.parse_formula("Xx2")
    @test_throws ArgumentError EM.parse_formula("mo")
    @test_throws ArgumentError EM.index_henke("Mo", -1.0, 13.5)
end

@testset "Fresnel single interface (s and p), oblique, against closed forms" begin
    n = 0.9238 + 0.0064im
    for θ in (0.0, 6.0, 45.0, 80.0)
        st = EM.Stack(ComplexF64[1, n], Float64[], [0.0], ["vacuum", "x"])
        c = cosd(θ); w = sqrt(n^2 - sind(θ)^2)
        @test EM.parratt(st, 13.5, θ, :s)[1] ≈ (c - w) / (c + w) rtol = 1e-13
        @test EM.parratt(st, 13.5, θ, :p)[1] ≈ (n^2 * c - w) / (n^2 * c + w) rtol = 1e-13
        @test EM.tmm(st, 13.5, θ, :p).r ≈ (n^2 * c - w) / (n^2 * c + w) rtol = 1e-13
    end
end

@testset "roughness: Névot–Croce / Debye–Waller closed forms at 60°, σ → 0 limit, σ² scaling" begin
    n = 0.9238 + 0.0064im; λ = 13.5; k0 = 2π / λ; θ = 60.0; σ = 1.5
    c = cosd(θ); w = sqrt(n^2 - sind(θ)^2)
    r0 = (c - w) / (c + w)
    kz1 = k0 * c; kz2 = k0 * w
    st = EM.Stack(ComplexF64[1, n], Float64[], [σ], ["vacuum", "x"])
    @test EM.parratt(st, λ, θ, :s; model = :nc)[1] ≈ r0 * exp(-2 * kz1 * kz2 * σ^2) rtol = 1e-13
    @test EM.parratt(st, λ, θ, :s; model = :dw)[1] ≈ r0 * exp(-2 * kz1^2 * σ^2) rtol = 1e-13
    @test abs(exp(-2 * kz1 * kz2 * σ^2)) < 0.9                     # a visible effect: the test can see a wrong kz (cos² 60° = 1/4)
    @test_throws ArgumentError EM.parratt(st, λ, θ, :s; model = :foo)
    # σ → 0: continuous; the specular loss grows as σ²
    d = euv_preset("Mo/Si ideal (Ru cap)")
    R0 = EM.refl(d, 13.5, 6.0, :u)
    @test EM.refl(d, 13.5, 6.0, :u; sigma_override = 1e-7) ≈ R0 rtol = 1e-12
    l1 = R0 - EM.refl(d, 13.5, 6.0, :u; sigma_override = 0.02); l2 = R0 - EM.refl(d, 13.5, 6.0, :u; sigma_override = 0.01)
    @test l1 > 0 && l2 > 0
    @test l1 / l2 ≈ 4 rtol = 0.01
    # Névot–Croce is the small-σ limit of an erf-graded interface: slice the graded ε(z) of the whole stack (0.01 nm) and
    # solve it with sharp Parratt. Measured |R_NC − R_graded| = 8e-6 (σ 0.2), 3e-5 (0.3), 7e-5 (0.4 nm), Mo/Si at 6°, s.
    st0 = EM.build(d, 13.5; sigma_override = 0.0)
    for σ in (0.2, 0.3, 0.4)
        g = euv_graded(st0, σ)
        Rg = abs2(EM.parratt(g, 13.5, 6.0, :s)[1])
        Rn = abs2(EM.parratt(EM.build(d, 13.5; sigma_override = σ), 13.5, 6.0, :s; model = :nc)[1])
        @test abs(Rn - Rg) < 2e-4
        @test Rg < abs2(EM.parratt(st0, 13.5, 6.0, :s)[1]) - 0.004            # and the loss is real (≥ 0.5 % at σ ≥ 0.2)
    end
end

@testset "Parratt == transfer matrix == Abelès == independent characteristic matrix (random stacks)" begin
    rng = MersenneTwister(7)
    worst_tmm = 0.0; worst_ab = 0.0; worst_cm = 0.0
    for trial in 1:40
        L = rand(rng, 1:30)
        ns = ComplexF64[1.0; [complex(0.85 + 0.15rand(rng), 0.02rand(rng)) for _ in 1:L]; complex(0.97, 0.01)]
        ds = [0.5 + 6rand(rng) for _ in 1:L]
        σ = [0.6rand(rng) for _ in 1:L+1]
        st = EM.Stack(ns, ds, σ, fill("x", L + 2)); st0 = EM.Stack(ns, ds, zeros(L + 1), fill("x", L + 2))
        θ = 40rand(rng); λ = 11 + 4rand(rng)
        for pol in (:s, :p), model in (:nc, :dw)
            worst_tmm = max(worst_tmm, abs(EM.parratt(st, λ, θ, pol; model = model)[1] - EM.tmm(st, λ, θ, pol; model = model).r))
        end
        for pol in (:s, :p)
            r = EM.parratt(st0, λ, θ, pol)[1]
            worst_ab = max(worst_ab, abs(r - EM.abeles(st0, λ, θ, pol)))
            worst_cm = max(worst_cm, abs(r - euv_charmat(ns, ds, λ, θ, pol)))
        end
    end
    @test worst_tmm < 1e-12
    @test worst_ab < 1e-12
    @test worst_cm < 1e-12
    # and through the route on every preset
    for p in euv_presets_()
        c = POST("/api/euv/reflect", Dict("stack" => p, "nl" => 21, "ntheta" => 11))["checks"]
        @test c["parratt_vs_tmm"] < 1e-12 && c["parratt_vs_abeles_sharp"] < 1e-12 && c["energy_balance_sharp"] < 1e-10
    end
end

@testset "energy: R + T + Σ k0 Im ε ∫|E|² / cos θ = 1 (σ = 0); lossless stack has A = 0; roughness only removes" begin
    rng = MersenneTwister(11)
    for trial in 1:20
        L = rand(rng, 1:25)
        ns = ComplexF64[1.0; [complex(0.85 + 0.15rand(rng), 0.03rand(rng)) for _ in 1:L]; complex(0.97, 0.01)]
        st = EM.Stack(ns, [0.3 + 5rand(rng) for _ in 1:L], zeros(L + 1), fill("x", L + 2))
        θ = 50rand(rng)
        for pol in (:s, :p)
            e = EM.energy(st, 13.5, θ, pol)
            @test abs(e.R + e.T + sum(e.A) - 1) < 1e-10
            @test all(>=(0), e.A)
            @test e.R ≈ abs2(EM.parratt(st, 13.5, θ, pol)[1]) rtol = 1e-12
            @test e.T ≈ EM.tmm(st, 13.5, θ, pol).T rtol = 1e-10
        end
    end
    lossless = EM.Stack(ComplexF64[1, 0.95, 0.99, 0.95, 0.98], [3.0, 4.0, 3.0], zeros(4), fill("x", 5))
    for pol in (:s, :p)
        e = EM.energy(lossless, 13.5, 20.0, pol)
        @test maximum(abs, e.A) < 1e-15 && abs(e.R + e.T - 1) < 1e-13
    end
    d = euv_preset("Mo/Si realistic (MoSi2 interlayers, σ = 0.3 nm)")
    st = EM.build(d, 13.5)
    for pol in (:s, :p)
        t = EM.tmm(st, 13.5, 6.0, pol); t0 = EM.tmm(EM.build(d, 13.5; sigma_override = 0.0), 13.5, 6.0, pol)
        @test t.R + t.T <= 1 && t.R < t0.R
    end
end

@testset "|E|² profile: incident normalisation, E_y continuity, standing wave peaks off the Mo" begin
    d = euv_preset("Mo/Si ideal (Ru cap)")
    st = EM.build(d, 13.5)
    zs, I, tops = EM.field_profile(st, 13.5, 0.0, :s; zabove = 10.0, zmax = 40.0, npts = 4001)
    r = EM.parratt(st, 13.5, 0.0, :s)[1]; k0 = 2π / 13.5
    i = 1
    @test I[i] ≈ abs2(exp(im * k0 * zs[i]) + r * exp(-im * k0 * zs[i])) rtol = 1e-12
    # continuity of E_y across every interface (s): evaluate just above / below
    for zt in tops[1:6]
        Ia = EM.field_profile(st, 13.5, 0.0, :s; zabove = 0.0, zmax = zt - 1e-9, npts = 2)[2][end]
        Ib = EM.field_profile(st, 13.5, 0.0, :s; zabove = 0.0, zmax = zt + 1e-9, npts = 2)[2][end]
        @test Ia ≈ Ib rtol = 1e-6
    end
    # standing wave at the design point (6°): in every period (periods 3..6) the |E|² minimum sits within 0.4 nm of the
    # bottom of the Mo layer (Mo-on-Si interface) and the maximum inside the Si; the contrast is strong (min < 0.1 max)
    zs, I, tops = EM.field_profile(st, 13.5, 6.0, :s; zabove = 0.0, zmax = 50.0, npts = 5001)
    for p in 3:6
        zt = tops[2 + 2(p - 1)]                          # top of the Si of period p (media: vac, Ru, Si, Mo, Si, Mo ...)
        zb = tops[2 + 2p]                                # bottom of that period's Mo
        sel = findall(z -> zt <= z < zb, zs)
        jmin = sel[argmin(I[sel])]; jmax = sel[argmax(I[sel])]
        @test abs(zs[jmin] - zb) < 0.4 || abs(zs[jmin] - zt) < 0.4
        @test st.name[searchsortedlast(tops, zs[jmax]) + 1] == "Si"
        @test I[jmin] < 0.1 * I[jmax]
    end
end

@testset "Bragg peak vs the refraction-corrected Bragg law" begin
    # weak-contrast, nearly lossless stack: the modified Bragg law is accurate
    doc = Dict{String,Any}("lambda_nm" => 13.5, "theta_deg" => 10.0, "pol" => "s", "N" => 200, "cap" => Any[],
        "period" => Any[Dict("material" => Dict("n" => [0.99, 1e-5]), "d_nm" => 4.0), Dict("material" => Dict("n" => [0.98, 1e-5]), "d_nm" => 3.0)],
        "substrate" => Dict("n" => [0.99, 1e-5]))
    λB = EM.bragg_peak(doc, 10.0)
    @test λB ≈ 2 * 7.0 * cosd(10) * sqrt(1 - 2 * (4 * 0.01 + 3 * 0.02) / 7 / cosd(10)^2) rtol = 1e-12
    λs = collect(range(λB - 0.2, λB + 0.2, length = 4001))
    Rl = [EM.refl(doc, λ, 10.0, :s) for λ in λs]
    @test abs(λs[argmax(Rl)] - λB) / λB < 2e-4
    # second order sits at half the wavelength (Γ = 3/7 ≠ 1/2, so it is allowed)
    λ2 = EM.bragg_lambda(7.0, 10.0, (4 * 0.01 + 3 * 0.02) / 7; m = 2)
    @test λ2 ≈ λB / 2 rtol = 1e-12
    l2 = collect(range(λ2 - 0.1, λ2 + 0.1, length = 2001))
    @test abs(l2[argmax([EM.refl(doc, λ, 10.0, :s) for λ in l2])] - λ2) / λ2 < 1e-3
    # real Mo/Si: absorption + standing-wave weighting move the peak; measured +0.72 % (13.490 vs 13.393 nm)
    m = POST("/api/euv/reflect", Dict("stack" => euv_preset("Mo/Si ideal (Ru cap)")))["metrics"]
    @test 0 < (m["lambda_peak_nm"] - m["lambda_bragg_nm"]) / m["lambda_bragg_nm"] < 0.01
end

@testset "N → ∞: R(N) saturates at the Bloch-eigenvector R∞" begin
    for name in ("Mo/Si ideal (Ru cap)", "MoS2/Si (Ru cap)", "Mo/Si realistic (MoSi2 interlayers, σ = 0.3 nm)")
        d = euv_preset(name)
        Rinf = abs2(EM.r_infinite(d, 13.5, 6.0, :s))
        @test EM.refl(merge(d, Dict("N" => 500)), 13.5, 6.0, :s) ≈ Rinf rtol = 1e-9
        RN = [EM.refl(merge(d, Dict("N" => n)), 13.5, 6.0, :s) for n in (5, 10, 20, 40, 80)]
        @test issorted(RN) && RN[end] < Rinf + 1e-12
    end
    m = POST("/api/euv/reflect", Dict("stack" => euv_preset("Mo/Si ideal (Ru cap)")))["metrics"]
    @test 35 <= m["N99"] <= 50                                         # Mo/Si saturates in ~40 periods (measured 41)
    m2 = POST("/api/euv/reflect", Dict("stack" => euv_preset("MoS2/Si (Ru cap)")))["metrics"]
    @test m2["N99"] > 1.5 * m["N99"]                                  # weaker contrast: about twice the periods (76)
end

@testset "optimiser: (d, Γ) of Mo/Si, robust to the start point" begin
    d = euv_preset("Mo/Si ideal (Ru cap)")
    o = POST("/api/euv/optimize", Dict("stack" => d))
    @test 6.90 < o["d_nm"] < 7.00 && 0.38 < o["gamma"] < 0.44
    @test o["R"] >= o["before"]["R"] - 1e-12
    @test o["R"] ≈ 0.73845 atol = 5e-5
    # start far away: period 7.4 nm, Γ = 0.55 -> same optimum
    far = deepcopy(d); far["period"][1]["d_nm"] = 4.2; far["period"][2]["d_nm"] = 3.2
    o2 = POST("/api/euv/optimize", Dict("stack" => far))
    @test o2["R"] ≈ o["R"] atol = 1e-6
    @test o2["d_nm"] ≈ o["d_nm"] atol = 2e-3
    # the Bragg estimate the grid is centred on is within 1 % of the optimum period
    @test abs(o["d_bragg_nm"] / o["d_nm"] - 1) < 0.015
end

@testset "designs: golden numbers and the published Mo/Si range" begin
    rows = POST("/api/euv/compare", Dict("stacks" => euv_presets_()))["rows"]
    g = Dict(r["name"] => Dict("R" => r["R"], "R_peak" => r["R_peak"], "fwhm_nm" => r["fwhm_nm"], "R_inf" => r["R_inf"],
                               "R_sigma03" => r["R_sigma03"], "N99" => r["N99"], "theta_half_hi_deg" => r["theta_half_hi_deg"]) for r in rows)
    golden("euv_presets", g; rtol = 1e-6)
    R(n) = g[n]["R"]
    # ideal Mo/Si with a Ru cap: theory 73-75 % (Louis et al. 2011); as-deposited Mo/Si ~68.7-70 % (Bajt et al. 2001, Braun 2002)
    @test 0.72 < R("Mo/Si ideal (Ru cap)") < 0.76
    @test 0.67 < R("Mo/Si realistic (MoSi2 interlayers, σ = 0.3 nm)") < 0.71
    # MoS2 does not help as the reflector layer: halved δ contrast, similar β
    @test R("MoS2/Si (Ru cap)") < R("Mo/Si ideal (Ru cap)") - 0.15
    # as a barrier MoS2 is optically equivalent to B4C (|ΔR| < 0.2 %) and beats silicide interlayers at equal σ
    @test abs(R("Mo/MoS2/Si barriers (Ru cap)") - R("Mo/B4C/Si barriers (Ru cap)")) < 0.002
    @test g["Mo/MoS2/Si barriers (Ru cap)"]["R_sigma03"] > R("Mo/Si realistic (MoSi2 interlayers, σ = 0.3 nm)")
    @test R("Mo/MoS2 (MoS2 as spacer)") < 0.45
end

@testset "sensitivity route: σ scan starts at the design, Monte Carlo reproducible" begin
    d = euv_preset("Mo/Si ideal (Ru cap)")
    s1 = POST("/api/euv/sensitivity", Dict("stack" => d, "nmc" => 50))
    s2 = POST("/api/euv/sensitivity", Dict("stack" => d, "nmc" => 50))
    @test s1["sigma"]["R"][1] ≈ s1["R0"] rtol = 1e-12
    @test issorted(s1["sigma"]["R"]; rev = true)
    @test s1["monte_carlo"] == s2["monte_carlo"]
    @test all(m -> m["mean"] < s1["R0"], s1["monte_carlo"])
    @test s1["cap"]["material"] == "Ru" && 0 < s1["cap"]["best_d_nm"] < 4
    @test s1["period_error"]["tol_pct_1pt"] > 0
end

@testset "fdtd_params: the gridded layer list is the stack" begin
    d = euv_preset("Mo/Si ideal (Ru cap)")
    p = POST("/api/euv/fdtd_params", Dict("stack" => d))
    @test length(p["layers"]) == 1 + 2 * 40
    @test p["layers"][1][3] ≈ 2.0 && p["layers"][2][3] ≈ 4.10
    m = POST("/api/euv/reflect", Dict("stack" => d))["metrics"]
    @test p["parratt"]["Rs"] ≈ m["Rs"] rtol = 1e-12
    @test haskey(SOLVERS, "euv_ml_fdtd") && isfile(joinpath(GUI_ROOT, "jobs", SOLVERS["euv_ml_fdtd"]["script"]))
end

@testset "EUV: invalid input is 4xx, never 500" begin
    good = euv_preset("Mo/Si ideal (Ru cap)")
    bad(f) = (s = deepcopy(good); f(s); status_of(() -> POST("/api/euv/reflect", Dict("stack" => s))))
    @test status_of(() -> POST("/api/euv/reflect", Dict())) == 400
    @test status_of(() -> POST("/api/euv/reflect", nothing)) == 400
    @test bad(s -> s["period"][1]["d_nm"] = -1) == 400
    @test bad(s -> s["period"][1]["material"] = "unobtainium") == 400
    @test bad(s -> s["period"][1]["material"] = Dict("formula" => "MoS2", "density" => -5.06)) == 400
    @test bad(s -> s["period"][1]["material"] = Dict("formula" => "Qq2", "density" => 2)) == 400
    @test bad(s -> s["period"][1]["material"] = Dict("n" => [0.9, -0.01])) == 400       # gain
    @test bad(s -> s["N"] = 0) == 400
    @test bad(s -> s["N"] = 2.5) == 400
    @test bad(s -> s["lambda_nm"] = -13.5) == 400
    @test bad(s -> s["theta_deg"] = 95) == 400
    @test bad(s -> s["sigma_nm"] = -0.3) == 400
    @test bad(s -> s["roughness"] = "foo") == 400
    @test bad(s -> s["pol"] = "q") == 400
    @test bad(s -> s["period"] = Any[]) == 400
    @test bad(s -> s["cap"] = "Ru") == 400
    @test bad(s -> s["lambda_nm"] = 0.5) == 400
    noroles = deepcopy(good); foreach(l -> delete!(l, "role"), noroles["period"])
    @test status_of(() -> POST("/api/euv/optimize", Dict("stack" => noroles))) == 400
    @test status_of(() -> POST("/api/euv/compare", Dict("stacks" => "x"))) == 400
    @test status_of(() -> POST("/api/euv/fdtd_params", Dict("stack" => good, "h_nm" => [-1]))) == 400
    @test status_of(() -> POST("/api/euv/constants", Dict("lmin" => 15, "lmax" => 11))) == 400
    @test status_of(() -> POST("/api/euv/constants", Dict("materials" => ["Kryptonite"]))) == 400
    @test status_of(() -> GET("/api/euv/materials"; lambda_nm = "-3")) == 400
end

# Measured FDTD agreement, ideal Mo/Si (81 gridded layers, compact4, F64, 2026-12-18 validation run):
#   h = 0.5 : |Δr| = 4.96e-3, ΔR_s = −3.29e-3, ΔR_p = −3.39e-3   (612 s single-threaded on a loaded Mac)
#   h = 0.25: |Δr| = 1.03e-3, ΔR_s = −7.2e-4,  ΔR_p = −7.4e-4    (1849 s), observed order 2.26, Richardson |Δr| = 2.8e-4
# The full tier runs h = 0.5 only (cost); the bounds are the measured values with ~1.5x head-room.
const EUV_FDTD_TOL = 7.5e-3
const EUV_FDTD_RTOL = 5e-3
if tier_on(:full)
    @testset "full: gridded FDTD (euv_ml_fdtd job) vs Parratt on the ideal Mo/Si design" begin
        d = euv_preset("Mo/Si ideal (Ru cap)")
        p = POST("/api/euv/fdtd_params", Dict("stack" => d, "h_nm" => [0.5]))
        j = POST("/api/jobs", Dict("solver" => "euv_ml_fdtd", "node" => "local", "structure" => Dict(), "params" => p))
        id = j["jobs"][1]["id"]
        r = nothing
        for _ in 1:3600
            r = GET("/api/job"; id = id)
            r["status"]["state"] in ("done", "failed", "cancelled", "interrupted") && break
            sleep(1.0)
        end
        @test r["status"]["state"] == "done"
        if r["status"]["state"] == "done"
            m = r["result"]["metrics"]
            @test m["parratt_vs_euvtmm"] < 1e-12                       # third TMM implementation (src/euv_fdtd.jl)
            # FDTD discretisation error, O(h²) interface-limited (see the measured values above)
            @test m["err_r_max"] < EUV_FDTD_TOL
            @test abs(m["R_s_fdtd"] - m["R_s_parratt"]) < EUV_FDTD_RTOL
            @test abs(m["R_p_fdtd"] - m["R_p_parratt"]) < EUV_FDTD_RTOL
            @test m["R_s_fdtd"] < m["R_s_parratt"]                     # the h = 0.5 grid under-reflects (measured −3.3e-3)
            # deterministic: reproduces the pinned validation run (gui/test/golden/euv_fdtd_validation.json, row h = 0.5)
            v = JSON.parsefile(joinpath(GOLDEN_DIR, "euv_fdtd_validation.json"))["rows"][1]
            @test m["R_s_fdtd"] ≈ v["Rs"] rtol = 1e-6
            @test m["R_p_fdtd"] ≈ v["Rp"] rtol = 1e-6
        end
    end
end
