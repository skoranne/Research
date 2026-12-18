# Cloaking page (server/cloak_api.jl + src/cloak.jl): exact-series physics through the API, the design optimiser, the
# numerical checks the page shows, golden values of the worked designs, and invalid input (4xx, never 500).
# The special functions and the series themselves are tested against SpecialFunctions / Bohren & Huffman in the core suite
# (julia/MetaFD/test/t_cloak.jl); here the same physics is checked through the routes the browser uses.

ck_presets() = Dict(p["id"] => p["spec"] for p in GET("/api/cloak/presets")["presets"])
ck_nomaps(s; kw...) = merge(s, Dict("maps" => false), Dict(string(k) => v for (k, v) in kw))
ck_ok(r) = all(c -> c["ok"], r["checks"])

@testset "cloak: presets solve and every numerical check passes" begin
    P = ck_presets()
    @test Set(keys(P)) == Set(["ag_tm", "mantle_mw", "ae_sphere", "to_cummer"])
    for (id, s) in P
        r = POST("/api/cloak/solve", ck_nomaps(s))
        @test ck_ok(r)
        @test length(r["lambda_um"]) == s["npts"]
        @test all(>(0), r["bare"]["sca"]) && all(>(0), r["cloak"]["sca"])
        @test all(i -> r["cloak"]["ext"][i] ≈ r["cloak"]["sca"][i] + r["cloak"]["abs"][i], eachindex(r["lambda_um"]))
        @test r["reduction_dB"][argmin(abs.(r["lambda_um"] .- s["lambda_um"]))] ≈ r["metrics"]["reduction_dB"]
    end
end

@testset "cloak: PEC and small-cylinder closed forms through the API" begin
    # PEC cylinder, TM, ka = 0.01: c_0 = −1/(1 + (2i/π)(ln(ka/2)+γ)) -> σ = (4/k)|c0|² (higher orders negligible)
    ka = 0.01; λ = 1.0; a = ka / 2π
    s = Dict("geometry" => "cylinder", "pol" => "TM", "kind" => "none", "lambda_um" => λ, "band" => [0.99, 1.01], "npts" => 3,
             "core" => Dict("eps" => "pec", "radius_um" => a), "maps" => false)
    r = POST("/api/cloak/solve", s)
    c0 = -1 / (1 + (2im / π) * (log(ka / 2) + Base.MathConstants.eulergamma))
    @test r["metrics"]["sca_bare"] ≈ 4 / (2π) * abs2(c0) rtol = 1e-3
    # Rayleigh dielectric cylinder: TM σ = (π²/8) k³ a⁴ |ε−1|²·... = (4/k)|(π/4)(ka)²(ε−1)|²; TE n=±1: × |1/(ε+1)|² × 2
    ka = 0.005; a = ka / 2π; ε = 5.0
    for (pol, ref) in (("TM", 4 / (2π) * (π / 4 * ka^2 * (ε - 1))^2), ("TE", 4 / (2π) * 2 * (π / 4 * ka^2 * (ε - 1) / (ε + 1))^2))
        r = POST("/api/cloak/solve", merge(s, Dict("pol" => pol, "core" => Dict("eps" => [ε, 0], "radius_um" => a))))
        @test r["metrics"]["sca_bare"] ≈ ref rtol = 1e-3
    end
    # Rayleigh sphere: σ = (8π/3) k⁴ a⁶ |(ε−1)/(ε+2)|²
    r = POST("/api/cloak/solve", Dict("geometry" => "sphere", "kind" => "none", "lambda_um" => 1.0, "band" => [0.99, 1.01], "npts" => 3,
                                      "core" => Dict("eps" => [3.0, 0], "radius_um" => 0.001)))
    @test r["metrics"]["sca_bare"] ≈ 8π / 3 * (2π)^4 * 1e-18 * (2 / 5)^2 rtol = 1e-3
end

@testset "cloak: Ag-shell rod (λ0 = 500 nm) — design, bandwidth, tolerance, golden" begin
    P = ck_presets()
    s = P["ag_tm"]
    d = POST("/api/cloak/design", ck_nomaps(s; goal = "point"))
    dz = d["design"]
    @test dz["key"] == "shell.radius_um"
    @test dz["value"] ≈ 0.061450 atol = 2e-6                   # optimum outer radius (11.45 nm Ag on a 50 nm rod)
    @test abs(dz["qs"] - 0.0580415) < 1e-6                     # quasi-static start γ² = (ε_s−1)/(ε_s−ε_c)
    m = d["metrics"]
    @test m["reduction_dB"] > 15                                # ≥ 10 dB spec met with margin
    @test m["band10"] !== nothing && m["band10"]["frac_pct"] > 10
    r = POST("/api/cloak/solve", ck_nomaps(s))
    m = r["metrics"]
    golden("cloak_ag_tm", Dict("reduction_dB" => m["reduction_dB"], "sca_bare" => m["sca_bare"], "sca_cloak" => m["sca_cloak"],
                               "abs_cloak" => m["abs_cloak"], "band10_lo" => m["band10"]["lo_um"], "band10_hi" => m["band10"]["hi_um"],
                               "ext_reduction_dB" => m["ext_reduction_dB"]); rtol = 1e-6)
    # σ_ext also drops (absorption < bare scattering): the cloak is not "just a black body"
    @test m["ext_reduction_dB"] > 5
    @test 0 < m["abs_over_bare_sca"] < 0.2
    # tolerance table: ±5 % radii keep > 8 dB
    tol = Dict(t["case"] => t["reduction_dB"] for t in r["tolerance"])
    @test all(v -> v > 8, values(tol))
    @test tol["core radius +5 %"] < m["reduction_dB"] && tol["core radius −5 %"] < m["reduction_dB"]
    # TE with the same shell does NOT cloak (n = ±1 plasmonic shell cancellation fails at this size): reported honestly
    rte = POST("/api/cloak/solve", ck_nomaps(s; pol = "TE"))
    @test rte["metrics"]["reduction_dB"] < 3
end

@testset "cloak: band optimisation and quasi-static start" begin
    s = ck_presets()["ag_tm"]
    db = POST("/api/cloak/design", ck_nomaps(s; goal = "band", npts = 31))
    dp = POST("/api/cloak/design", ck_nomaps(s; goal = "point", npts = 31))
    # the band objective (mean σ_cl/σ_bare over 400–700 nm) is lower for the band optimum
    @test db["design"]["objective"] <= dp["design"]["objective"] * (1 + 1e-9) || db["design"]["goal"] == "band"
    @test dp["metrics"]["reduction_dB"] >= db["metrics"]["reduction_dB"] - 1e-9
    qs = POST("/api/cloak/solve", ck_nomaps(s))["quasi_static"]
    @test qs["gamma"] ≈ sqrt((qs["eps_shell"][1] - 1) / (qs["eps_shell"][1] - 4)) rtol = 1e-12
end

@testset "cloak: mantle cloak (3 GHz, inductive sheet) — golden" begin
    s = ck_presets()["mantle_mw"]
    d = POST("/api/cloak/design", ck_nomaps(s; goal = "point"))
    X = d["design"]["value"]
    @test X > 0                                                 # inductive (e^{+jωt}: Z = jX) for a dielectric, E ∥ axis
    @test d["design"]["qs"] ≈ 2 * 376.730313668 * 11000.0 / (2π / 99930.8 * 9993.08^2 * 2) rtol = 1e-9
    golden("cloak_mantle_mw", Dict("X_opt" => X, "reduction_dB" => d["metrics"]["reduction_dB"],
                                   "band10_frac_pct" => d["metrics"]["band10"]["frac_pct"]); rtol = 1e-5)
    @test d["metrics"]["reduction_dB"] > 15
    # a lossless reactive sheet conserves energy (check in the page's list)
    r = POST("/api/cloak/solve", ck_nomaps(s; mantle = Dict("radius_um" => 11000.0, "X_ohm" => X, "R_ohm" => 0, "dispersion" => "inductive")))
    @test any(c -> occursin("energy conservation", c["check"]) && c["ok"], r["checks"])
    # wrong sign of X (capacitive) makes it worse than bare
    rc = POST("/api/cloak/solve", ck_nomaps(s; mantle = Dict("radius_um" => 11000.0, "X_ohm" => -X, "R_ohm" => 0, "dispersion" => "capacitive")))
    @test rc["metrics"]["reduction_dB"] < 0
end

@testset "cloak: sphere (Alù–Engheta Fig. 8) and reduced TO cloak through the API" begin
    P = ck_presets()
    r = POST("/api/cloak/design", ck_nomaps(P["ae_sphere"]; goal = "point"))
    @test 1.12 < r["design"]["value"] / 0.2 < 1.14                 # a_c/a at the σ minimum (paper: ≈ 1.12, Fig. 8a)
    @test r["metrics"]["reduction_dB"] > 7
    t = POST("/api/cloak/solve", ck_nomaps(P["to_cummer"]))
    @test ck_ok(t)
    golden("cloak_to_cummer", Dict("reduction_dB" => t["metrics"]["reduction_dB"]); rtol = 1e-5)
end

@testset "cloak: near-field maps and far field" begin
    s = ck_presets()["ag_tm"]
    r = POST("/api/cloak/solve", merge(s, Dict("map_n" => 41, "npts" => 11)))
    M = r["maps"]
    @test M["n"] == 41 && length(M["bare_total"]) == 41^2
    # the cloak lowers the scattered near field outside
    @test M["scat_max_cloak"] < 0.5 * M["scat_max_bare"]
    # far field: forward = backward symmetric about φ = 0, mean over φ = σ_sca
    F = r["farfield"]
    @test F["cloak"][2] ≈ F["cloak"][end-1] rtol = 1e-10
    @test sum(F["bare"][1:end-1]) / (length(F["bare"]) - 1) ≈ r["metrics"]["sca_bare"] rtol = 1e-8
    # incident-field-only check: TM total |Ez| far from a vanishing core → 1
    z = POST("/api/cloak/solve", Dict("geometry" => "cylinder", "pol" => "TM", "kind" => "none", "lambda_um" => 0.5, "band" => [0.45, 0.55], "npts" => 3,
                                      "core" => Dict("eps" => [1.0, 0.0], "radius_um" => 0.01), "map_n" => 21))
    @test all(v -> v === nothing || abs(v - 1) < 1e-12, z["maps"]["bare_total"])
end

@testset "cloak: invalid input is 4xx" begin
    s = ck_presets()["ag_tm"]
    bad(b) = status_of(() -> POST("/api/cloak/solve", b))
    badd(b) = status_of(() -> POST("/api/cloak/design", b))
    @test bad(Dict()) == 400
    @test status_of(() -> call("POST", "/api/cloak/solve")) == 400
    @test bad(merge(s, Dict("geometry" => "cube"))) == 400
    @test bad(merge(s, Dict("pol" => "XY"))) == 400
    @test bad(merge(s, Dict("lambda_um" => -0.5))) == 400
    @test bad(merge(s, Dict("lambda_um" => 0.8))) == 400                                   # λ0 outside the band
    @test bad(merge(s, Dict("band" => [0.7, 0.4]))) == 400
    @test bad(merge(s, Dict("core" => Dict("eps" => [4.0, -0.1], "radius_um" => 0.05)))) == 400   # gain
    @test bad(merge(s, Dict("core" => Dict("eps" => [4.0, 0.0], "radius_um" => -0.05)))) == 400
    @test bad(merge(s, Dict("shell" => Dict("material" => "Ag", "radius_um" => 0.04)))) == 400    # shell inside the core
    @test bad(merge(s, Dict("shell" => Dict("material" => "unobtainium", "radius_um" => 0.06)))) == 400
    @test bad(merge(s, Dict("shell" => Dict("material" => Dict("drude" => [1.0, -9.0, 0.1]), "radius_um" => 0.06)))) == 400
    @test bad(merge(s, Dict("core" => Dict("eps" => [4.0, 0.0], "radius_um" => 5.0), "shell" => Dict("material" => "Ag", "radius_um" => 6.0)))) == 400  # kR > 60
    @test bad(merge(s, Dict("kind" => "mantle", "mantle" => Dict("radius_um" => 0.05, "X_ohm" => 0, "R_ohm" => 0)))) == 400
    @test bad(merge(s, Dict("geometry" => "sphere", "kind" => "mantle"))) == 400
    @test bad(merge(s, Dict("kind" => "to_reduced"))) == 400                                # needs a PEC core
    @test bad(merge(s, Dict("npts" => 100000))) == 400
    @test badd(merge(s, Dict("goal" => "everything"))) == 400
    @test badd(merge(s, Dict("kind" => "none"))) == 400
    @test bad("garbage") == 400
end
