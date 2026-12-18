# Guide chapter 01_cloak.md: replays the Cloaking page calls of the chapter and checks every number it quotes, to the
# precision quoted. Fast tier: designs A and B, the counter-examples, the Alù–Engheta and TO reference problems (exact
# series, a few seconds each). Remote tier: the MEEP full-wave check of design A at 400 px/µm on spark (~3 min), i.e. the
# 400 px/µm row of the chapter's MEEP table. The 200 and 800 px/µm rows were measured once with the same job (2026-12-17;
# 800 px/µm takes ~20 min) and are not replayed.

gc_P() = Dict(p["id"] => p["spec"] for p in GET("/api/cloak/presets")["presets"])
gc_nm(s, kv...) = merge(s, Dict{String,Any}("maps" => false), Dict{String,Any}(kv...))
gc_r(x, d) = round(x; digits = d)
gc_db(x, y) = 10 * log10(x / y)
const GC = Dict{String,Any}()
const GC_MD = read(joinpath(GUI_ROOT, "static", "guide", "01_cloak.md"), String)

@testset "chapter 01: links and presets named in the text" begin
    P = gc_P()
    for id in ("ag_tm", "mantle_mw", "ae_sphere", "to_cummer")
        @test haskey(P, id) && occursin("#/cloak?preset=$(id)", GC_MD)
    end
    A = P["ag_tm"]
    @test A["pol"] == "TM" && A["kind"] == "shell" && A["lambda_um"] == 0.5 && A["band"] == [0.4, 0.7]
    @test A["core"]["eps"][1] == 4 && A["core"]["radius_um"] == 0.05 && A["shell"]["material"] == "Ag" && A["shell"]["radius_um"] == 0.0615
    B = P["mantle_mw"]
    @test B["core"]["eps"][1] == 3
    @test gc_r(299792.458 / B["lambda_um"], 3) == 3.0                      # 3 GHz (c / λ in GHz with λ in µm: 299792.458/λ)
    @test gc_r(B["lambda_um"] / 1000, 2) == 99.93 && gc_r(2B["core"]["radius_um"] / 1000, 2) == 19.99
    @test gc_r(2B["core"]["radius_um"] / B["lambda_um"], 6) == 0.2 && B["mantle"]["radius_um"] == 11000
    for img in ("01_cloak_spectrum", "01_cloak_orders", "01_cloak_fields", "01_cloak_far", "01_cloak_mantle")
        @test isfile(joinpath(GUI_ROOT, "static", "guide", "img", img * ".png"))
    end
end

@testset "chapter 01: design A (Ag shell, 500 nm)" begin
    P = gc_P(); A = P["ag_tm"]
    r = POST("/api/cloak/solve", gc_nm(A)); m = r["metrics"]; GC["A"] = r
    q = r["quasi_static"]
    @test gc_r(q["eps_shell"][1], 3) == -7.632 && gc_r(q["eps_shell"][2], 3) == 0.731
    @test gc_r(q["gamma"], 4) == 0.8615 && gc_r(1000q["radius_um"], 2) == 58.04
    rq = POST("/api/cloak/solve", gc_nm(A, "shell" => Dict("material" => "Ag", "radius_um" => q["radius_um"])))
    @test gc_r(rq["metrics"]["reduction_dB"], 2) == 7.78
    @test gc_r(2π / 0.5 * 0.05, 2) == 0.63                                      # ka
    d = POST("/api/cloak/design", gc_nm(A, "goal" => "point"))
    @test gc_r(1000d["design"]["value"], 2) == 61.45 && gc_r(d["metrics"]["reduction_dB"], 2) == 15.26
    @test gc_r(m["reduction_dB"], 2) == 15.26                                    # rounded to b = 61.5 nm
    @test gc_r(m["sca_bare"] / 0.1, 3) == 2.198 && gc_r(m["sca_cloak"] / 0.1, 4) == 0.0655
    b10 = m["band10"]
    @test gc_r(1000b10["lo_um"], 1) == 475.3 && gc_r(1000b10["hi_um"], 1) == 536.4 && gc_r(b10["frac_pct"], 1) == 12.2
    @test round(Int, 1000m["band3"]["lo_um"]) == 429 && round(Int, 1000m["band3"]["hi_um"]) == 625
    @test gc_r(m["abs_cloak"] / 0.1, 3) == 0.303 && gc_r(100m["abs_over_bare_sca"], 1) == 13.8
    @test gc_r(m["ext_reduction_dB"], 2) == 7.76
    o = r["orders"]
    @test o["n"][1] == 0 && o["n"][2] == 1
    @test gc_r(o["bare"][1], 4) == 0.2178 && round(o["cloak"][1]; sigdigits = 3) == 0.00257 && gc_r(gc_db(o["bare"][1], o["cloak"][1]), 1) == 19.3
    @test round(o["bare"][2]; sigdigits = 3) == 0.00196 && round(o["cloak"][2]; sigdigits = 3) == 0.00398
    @test o["cloak"][2] == maximum(o["cloak"][2:end]) && o["cloak"][2] > o["cloak"][1]   # n = ±1 is the largest residual
    F = r["farfield"]; dd = 10 .* log10.(F["bare"] ./ F["cloak"])
    @test gc_r(minimum(dd), 1) == 12.7 && gc_r(maximum(dd), 1) == 19.3
    T = Dict(t["case"] => t["reduction_dB"] for t in r["tolerance"])
    tv(k) = gc_r(T[k], 2)
    @test tv("core radius −5 %") == 14.41 && tv("core radius +5 %") == 12.58
    @test tv("shell / gap thickness −5 %") == 14.81 && tv("shell / gap thickness +5 %") == 14.65
    @test tv("all radii −5 %") == 15.96 && tv("all radii +5 %") == 13.54
    @test minimum(values(T)) == T["core radius +5 %"]                            # the worst case
    # near field: the scattered field of the cloaked rod is a few times weaker
    z = POST("/api/cloak/solve", merge(A, Dict("maps" => true, "map_n" => 61, "npts" => 21)))
    mx(v) = maximum(x for x in v if x !== nothing)
    @test 3 < mx(z["maps"]["bare_scat"]) / mx(z["maps"]["cloak_scat"]) < 6
end

@testset "chapter 01: what does not work" begin
    P = gc_P(); A = P["ag_tm"]
    t = POST("/api/cloak/solve", gc_nm(A, "pol" => "TE"))
    @test gc_r(t["metrics"]["reduction_dB"], 2) == -4.03
    g = POST("/api/cloak/solve", gc_nm(A, "shell" => Dict("material" => "Au", "radius_um" => 0.0615)))
    @test gc_r(g["metrics"]["reduction_dB"], 2) == 4.15
    @test round(Int, real(CK.rakic_eps("Au", 0.5))) == -3 && round(Int, imag(CK.rakic_eps("Au", 0.5))) == 3
    b = POST("/api/cloak/design", gc_nm(A, "goal" => "band"))
    @test gc_r(1000b["design"]["value"], 2) == 57.21 && gc_r(b["design"]["objective_dB"], 2) == 5.80
    @test gc_r(b["metrics"]["reduction_dB"], 2) == 6.25 && b["metrics"]["band10"] === nothing
    l = POST("/api/cloak/design", gc_nm(A, "goal" => "point", "shell" => Dict("material" => Dict("eps" => [-7.632398917126993, 0.0]), "radius_um" => 0.0615)))
    @test gc_r(l["metrics"]["reduction_dB"], 2) == 17.26 && round(Int, l["metrics"]["band10"]["frac_pct"]) == 51
    @test gc_r(l["metrics"]["reduction_dB"] - 15.26, 0) == 2                     # loss costs 2 dB at λ0
end

@testset "chapter 01: design B (mantle, 3 GHz)" begin
    P = gc_P(); B = P["mantle_mw"]
    r = POST("/api/cloak/solve", gc_nm(B)); m = r["metrics"]
    @test gc_r(r["quasi_static"]["X_ohm"], 1) == 660.0
    d = POST("/api/cloak/design", gc_nm(B, "goal" => "point"))
    @test gc_r(d["design"]["value"], 1) == 487.1 && gc_r(d["metrics"]["reduction_dB"], 2) == 18.95
    @test B["mantle"]["X_ohm"] == 487 && gc_r(m["reduction_dB"], 2) == 18.95
    a2 = 2B["core"]["radius_um"]
    @test gc_r(m["sca_bare"] / a2, 3) == 1.218 && gc_r(m["sca_cloak"] / a2, 4) == 0.0155
    ghz(λ) = 299792.458 / λ
    @test gc_r(ghz(m["band10"]["hi_um"]), 3) == 2.688 && gc_r(ghz(m["band10"]["lo_um"]), 3) == 3.299 && gc_r(m["band10"]["frac_pct"], 1) == 20.7
    @test abs(m["abs_cloak"]) < 1e-10 * m["sca_bare"]
    T = Dict(t["case"] => t["reduction_dB"] for t in r["tolerance"])
    @test gc_r(T["core radius −5 %"], 2) == 17.47 && gc_r(T["core radius +5 %"], 2) == 16.04
    @test gc_r(T["shell / gap thickness −5 %"], 2) == 18.95 && gc_r(T["shell / gap thickness +5 %"], 2) == 18.95
    @test gc_r(T["all radii −5 %"], 2) == 17.47 && gc_r(T["all radii +5 %"], 2) == 16.04
    rr = POST("/api/cloak/solve", gc_nm(B, "mantle" => Dict("radius_um" => 11000.0, "X_ohm" => 487.0, "R_ohm" => 20.0, "dispersion" => "inductive")))
    @test gc_r(rr["metrics"]["reduction_dB"], 2) == 18.39 && gc_r(rr["metrics"]["ext_reduction_dB"], 2) == 10.22
    GC["B"] = r
end

@testset "chapter 01: verification checks quoted" begin
    for k in ("A", "B")
        haskey(GC, k) || continue
        for c in GC[k]["checks"]
            @test c["ok"]
            occursin("optical theorem", c["check"]) && @test c["value"] < 1e-14
            occursin("scattered-field flux", c["check"]) && @test c["value"] < 1e-14
            occursin("convergence", c["check"]) && @test c["value"] < 1e-14
        end
    end
    P = gc_P()
    for id in ("mantle_mw", "ae_sphere", "to_cummer")
        r = POST("/api/cloak/solve", gc_nm(P[id]))
        e = [c for c in r["checks"] if occursin("energy conservation", c["check"])]
        @test length(e) == 2 && all(c -> c["value"] < 1e-10, e)
    end
    # Alù & Engheta 2005 quoted numbers
    @test gc_r(CK.qs_sph_shell_gamma(4, -3), 2) == 0.61
    @test abs(CK.qs_sph_shell_gamma(-3, 10) - 0.825) < 1e-3                  # 0.8245; the paper quotes ≈ 0.825
    @test gc_r(1 / CK.qs_sph_shell_gamma(-3, 10), 2) == 1.21
    @test gc_r(1 / CK.qs_sph_resonance_gamma(-3, 10; n = 2), 2) == 1.05
    k0 = 2π
    γs = range(0.55, 0.67, length = 1201)
    g1 = γs[argmin([CK.sph_cross(CK.sph_coeffs(k0, [γ * 0.01, 0.01], [4.0, -3.0])..., k0).sca for γ in γs])]
    @test gc_r(g1, 3) == 0.611
    rs = range(0.215, 0.235, length = 2001)
    b1 = [abs(CK.sph_coeffs(k0, [0.2, r], [10.0, 0.1], [1.0, 0.025])[2][1]) for r in rs]
    @test gc_r(rs[argmin(b1)] / 0.2, 2) == 1.12
    d = POST("/api/cloak/design", gc_nm(P["ae_sphere"], "goal" => "point"))
    @test gc_r(d["design"]["value"] / 0.2, 3) == 1.130 && gc_r(d["metrics"]["reduction_dB"], 2) == 7.39
end

@testset "chapter 01: reduced TO cloak" begin
    P = gc_P(); T = P["to_cummer"]
    @test T["to"]["R2_um"] == 2e5 && T["core"]["radius_um"] == 1e5 && gc_r(299792.458 / T["lambda_um"], 3) == 2.0
    r = POST("/api/cloak/solve", gc_nm(T))
    @test gc_r(r["metrics"]["reduction_dB"], 2) == 5.96
    l = POST("/api/cloak/solve", gc_nm(T, "to" => Dict("R2_um" => 2e5, "loss_tan" => 0.1)))
    @test gc_r(l["metrics"]["reduction_dB"], 2) == 2.10 && gc_r(l["metrics"]["ext_reduction_dB"], 2) == -1.25
    i = POST("/api/cloak/solve", gc_nm(T, "to" => Dict("R2_um" => 2e5, "loss_tan" => 0, "ideal" => true)))
    @test i["metrics"]["reduction_dB"] > 200
end

if tier_on(:remote)
    @testset "chapter 01: MEEP full-wave check of design A (spark, 400 px/µm)" begin
        A = gc_nm(gc_P()["ag_tm"])
        r = POST("/api/cloak/solve", A)
        mie = Dict("lambda_um" => r["lambda_um"], "sca_bare" => r["bare"]["sca"], "sca_cloak" => r["cloak"]["sca"])
        j = POST("/api/jobs", Dict("solver" => "meep_cloak", "node" => "spark", "structure" => Dict("name" => "guide cloak"),
                                   "params" => Dict("cloak" => A, "mie" => mie, "resolution" => 400, "npts" => 61)))
        id = j["jobs"][1]["id"]; t0 = time(); st = ""
        while time() - t0 < 2400
            st = GET("/api/job"; id = id)["status"]["state"]
            st in ("done", "failed", "cancelled") && break
            sleep(20)
        end
        @test st == "done"
        if st == "done"
            m = GET("/api/job"; id = id)["result"]["metrics"]
            # chapter table, 400 px/µm row (MEEP 1.36.0)
            @test gc_r(m["sca_bare"], 5) == 0.21975 && gc_r(m["reduction_dB"], 2) == 15.27
            @test gc_r(1000m["band10_lo_um"], 1) == 475.4 && gc_r(1000m["band10_hi_um"], 1) == 536.7
            @test gc_r(100m["err_bare_rel_max"], 2) == 0.02 && gc_r(100m["err_cloak_rel_max"], 2) == 0.21
            @test m["err_abs_bare_max"] < 7e-5 && abs(m["dB_diff_lambda0"]) < 0.02
        end
    end
end
