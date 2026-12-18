# Wave & SHG (server/wave.jl): SHG efficiency by reciprocity against results/ln_design, golden values, field symmetry,
# resonance tuning with the period, negative inputs.

wv_default() = JSON.parse(JSON.json(DEFAULT_STRUCTURE))
wv_dimer(α, Λ; Q = 2000) = (s = wv_default(); s["pattern"]["alpha"] = α; s["pattern"]["period_um"] = [Λ, Λ]; s["loss_Q"] = Q; s)

@testset "unpatterned film η/I = 4.6249e-16 cm²/W (results/ln_design, FDTD-validated)" begin
    s = SR.film_twin(wv_default()); s["loss_Q"] = nothing
    m = SR.rcwa_model(s)
    η, ch = SR.shg_eff(m.S, m.o, 1.55, m.χ; M = m.M, pol = m.pol)
    @test abs(η / 4.6249e-16 - 1) < 0.01
    # reflected / transmitted split as in shg_validation.txt (1.53926e-17 / 4.47094e-16)
    ηr = sum(c.ηI for c in ch if c.side === :top); ηt = sum(c.ηI for c in ch if c.side === :bottom)
    @test abs(ηr / 1.53926e-17 - 1) < 0.01 && abs(ηt / 4.47094e-16 - 1) < 0.01
    # sign-flipped χ2 gives the same |amplitude|; zero χ2 must give zero (the overlap really uses χ)
    @test SR.shg_eff(m.S, m.o, 1.55, -m.χ; M = 0, pol = m.pol)[1] ≈ η
    @test SR.shg_eff(m.S, m.o, 1.55, 0 .* m.χ; M = 0, pol = m.pol)[1] == 0
    # η ∝ d33²: doubling d33 alone (y-pol, X-cut uses χ_yyy) gives 4x up to the small d31/d22 cross terms
    s2 = deepcopy(s); s2["crystal"]["d33_pm_V"] = 50.4
    m2 = SR.rcwa_model(s2)
    @test abs(SR.shg_eff(m2.S, m2.o, 1.55, m2.χ; M = 0, pol = m2.pol)[1] / η - 4) < 0.05
end

@testset "fast overlap == SPDC.overlap_gamma" begin
    m = SR.rcwa_model(wv_default())
    sp = SP.pump_solution(m.S, m.o, 1.55, :top, m.pol)
    les = [SP.layer_eps(L, m.S, m.o, 0.775) for L in m.S.layers]
    rs = SP.reverse_solution(m.S, m.o, 0.775, :top, 2π / m.S.Lx, 0.0, 1; les)[1]
    g1 = SP.overlap_gamma(rs, sp, sp, m.χ; nx = 248, ny = 1, nz = 20)
    g2 = SR.overlap_fast(rs, sp, sp, m.χ; nx = 248, ny = 1, nz = 20)
    @test abs(g1 - g2) / abs(g1) < 1e-12
end

@testset "wave/compute: metrics and maps" begin
    r = POST("/api/wave/compute", Dict("structure" => wv_default()))
    mt = r["metrics"]
    @test abs(mt["eta_shg_cm2_W"] / 1.104e-10 - 1) < 0.01        # 1.55 µm is within 0.02 nm of the Qm = 2e3 peak
    @test abs(mt["R"] + mt["T"] + mt["A"] - 1) < 1e-12 && mt["A"] > 0
    @test abs(mt["eta_shg_top_cm2_W"] + mt["eta_shg_bottom_cm2_W"] - mt["eta_shg_cm2_W"]) < 1e-12 * mt["eta_shg_cm2_W"]
    @test abs(sum(c["eta_cm2_W"] for c in r["channels"]) / mt["eta_shg_cm2_W"] - 1) < 1e-9
    @test 2.2e5 < mt["enhancement"] < 2.6e5                       # summary: Qm=2e3 film-enh 2.39e+05
    g = r["grid"]; n = g["nx"] * g["nz"]
    @test length(r["ff"]["Ey"]["re"]) == n && length(r["sh"]["Ey"]["im"]) == n && length(r["region"]) == n
    for f in ("ff", "sh"), c in ("Ex", "Ey", "Ez")       # (regression: denormal rounding gave NaN / 1e19)
        @test r[f][c]["nonfinite"] == 0
        @test all(x -> x isa Real && isfinite(x), r[f][c]["re"]) && all(x -> x isa Real && isfinite(x), r[f][c]["im"])
    end
    out = [abs(complex(r["sh"]["Ey"]["re"][p], r["sh"]["Ey"]["im"][p])) for p in 1:n if r["region"][p] == 0]
    # radiated SH amplitude = |C| E0² of the strongest channels (~2e4 V/m at 1 MW/cm²)
    C0 = maximum(c["amp_m_V"] for c in r["channels"]) * mt["E0_V_m"]^2
    @test 0.3C0 < maximum(out) < 3C0
    @test r["notes"][end] |> x -> occursin("approximate", x)           # honest label present
end

@testset "symmetric geometry -> symmetric |E|; dimer breaks it" begin
    function asym(s)
        m = SR.rcwa_model(s)
        sp = SP.pump_solution(m.S, m.o, m.λ, :top, m.pol)
        nx = 64; xs = [(i - 0.5) * m.S.Lx / nx for i in 1:nx]
        zb = layer_bounds(m.S); zs = collect(range(-0.5, zb[end] + 0.5, length = 41))
        Ex, Ey, Ez = ff_maps(sp, xs, zs, 0.0, zb)
        A = abs.(Ey); maximum(abs.(A .- reverse(A; dims = 2))) / maximum(A)
    end
    s = wv_default(); s["pattern"]["type"] = "grating"; s["pattern"]["fill"] = 0.5
    @test asym(s) < 1e-8
    @test asym(wv_default()) > 1e-3                                # the dimer is asymmetric: the check must fire
end

@testset "reproducible: spectrum bit-identical on repeat (threaded physics, t_determinism.jl)" begin
    s = wv_dimer(0.15, 0.91659)
    a = wave_spectrum(s, 1.548, 1.552; n = 21, levels = 2)
    b = wave_spectrum(s, 1.548, 1.552; n = 21, levels = 2)
    @test a["x"] == b["x"] && a["series"]["eta_shg_cm2_W"] == b["series"]["eta_shg_cm2_W"]
    @test a["metrics"]["Q"] == b["metrics"]["Q"]
end

@testset "golden: recommended and SPDC-best dimers (Qm = 2e3)" begin
    for (name, α, Λ, ref) in (("wave_dimer_recommended", 0.15, 0.91659, 1.104e-10), ("wave_dimer_spdc_best", 0.10, 0.91246, 7.558e-11))
        r = POST("/api/wave/spectrum", Dict("structure" => wv_dimer(α, Λ), "lo" => 1.54, "hi" => 1.56, "n" => 41))
        m = r["metrics"]
        @test abs(m["eta_peak_cm2_W"] / ref - 1) < 0.01           # results/ln_design/summary.txt, shg_design.txt
        @test abs(m["lambda_res_um"] - 1.55) < 1e-4                # period tuned to 1550.00 nm (±0.1 nm)
        @test !m["peak_at_edge"]
        golden(name, Dict("eta_peak_cm2_W" => m["eta_peak_cm2_W"], "lambda_res_um" => m["lambda_res_um"], "Q" => m["Q"]); rtol = 1e-4)
    end
end

@testset "period sweep moves the resonance monotonically" begin
    Λs = [0.905, 0.9166, 0.928]
    pk = tmap(Λs) do Λ
        m = SR.rcwa_model(wv_dimer(0.15, Λ))
        λ, v = peak_serial(x -> eval_point(m, x; only0 = true), 1.50, 1.60; nc = 41, nf = 21, levels = 3)
        λ[argmax([x[1] for x in v])]
    end
    @test issorted(pk) && pk[1] < pk[2] < pk[3]
    @test abs(pk[2] - 1.55) < 5e-4
    @test 0.5 < (pk[3] - pk[1]) / (Λs[3] - Λs[1]) < 3                # dλ/dΛ of a guided-mode resonance ~ n_eff ≈ 1.7
end

@testset "wave routes: invalid input is 4xx" begin
    base = wv_default()
    w(s; kw...) = status_of(() -> POST("/api/wave/compute", Dict("structure" => s, kw...)))
    @test status_of(() -> POST("/api/wave/compute", Dict())) == 400
    @test status_of(() -> POST("/api/wave/spectrum", Dict())) == 400
    @test w((s = deepcopy(base); s["layers"][1]["thickness_um"] = -1; s)) == 400
    @test w((s = deepcopy(base); s["pattern"]["period_um"] = [0.0, 0.0]; s)) == 400
    @test w((s = deepcopy(base); s["source"]["lambda_um"] = -1; s)) == 400
    @test w((s = deepcopy(base); s["layers"][1]["material"] = "unobtainium"; s)) == 400
    @test w(base; M = 1e9) == 400
    @test w(base; nper = 100) == 400
    @test status_of(() -> POST("/api/wave/spectrum", Dict("structure" => base, "lo" => 1.6, "hi" => 1.5))) == 400
    @test status_of(() -> POST("/api/wave/spectrum", Dict("structure" => base, "n" => 1e6))) == 400
end

if tier_on(:full)
    @testset "full: lossless quasi-BIC lines (narrow, resolved by refinement)" begin
        for (α, Λ, ηref, Qref) in ((0.15, 0.91659, 1.489e-9, 2.26e3), (0.10, 0.91246, 9.685e-9, 5.65e3))
            r = POST("/api/wave/spectrum", Dict("structure" => wv_dimer(α, Λ; Q = nothing), "lo" => 1.545, "hi" => 1.555, "n" => 61, "levels" => 8))
            m = r["metrics"]
            @test abs(m["eta_peak_cm2_W"] / ηref - 1) < 0.02
            @test abs(m["Q"] / Qref - 1) < 0.08
        end
    end
end
