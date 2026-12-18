# Guide chapter gui/static/guide/03_euv_mirror.md: replays the tutorial's API calls and asserts every number the chapter
# quotes, to the precision it is quoted (percentages to 0.01 %, lengths to the printed digits). If a number here has to
# change, change the chapter in the same commit.
#   fast : steps 1–7, the design table, the optical-constant table
#   full : step 8 (sensitivity, Monte Carlo) and the FDTD verification table (t_euv.jl runs the job)

gpre(name) = (ps = GET("/api/euv/presets")["presets"]; ps[findfirst(p -> p["name"] == name, ps)])
p2(x) = round(100x; digits = 2)          # "73.82 %"
const G_IDEAL = "Mo/Si ideal (Ru cap)"

@testset "guide 03: chapter file is listed and links the EUV page" begin
    txt = read(joinpath(GUI_ROOT, "static", "guide", "03_euv_mirror.md"), String)
    @test occursin("](#/euv)", txt)
    for img in eachmatch(r"\]\((img/[^)]+)\)", txt)
        @test isfile(joinpath(GUI_ROOT, "static", "guide", img[1]))
    end
    @test any(c -> c["id"] == "03_euv_mirror", GET("/api/guide/list")["chapters"])
end

@testset "guide 03 steps 1–5: ideal Mo/Si" begin
    d = gpre(G_IDEAL)
    @test d["N"] == 40 && d["cap"][1]["material"] == "Ru" && d["cap"][1]["d_nm"] == 2.0
    @test [l["d_nm"] for l in d["period"]] == [4.10, 2.86] && d["substrate"] == "SiO2"
    o = POST("/api/euv/optimize", Dict("stack" => d))
    @test round(o["d_nm"]; digits = 3) == 6.954
    @test round(o["gamma"]; digits = 3) == 0.411
    @test p2(o["R"]) == 73.84
    @test round(o["d_bragg_nm"]; digits = 3) == 7.017
    @test round(100 * (o["d_bragg_nm"] / o["d_nm"] - 1); digits = 1) == 0.9
    @test [round(l["d_nm"]; digits = 2) for l in o["stack"]["period"]] == [4.10, 2.86]       # preset = optimum rounded
    r = POST("/api/euv/reflect", Dict("stack" => d)); m = r["metrics"]
    @test p2(m["R"]) == 73.82 && p2(m["R_peak"]) == 73.83
    @test round(m["lambda_peak_nm"]; digits = 3) == 13.508
    @test round(m["fwhm_nm"]; digits = 3) == 0.630
    @test round(m["lambda_peak_nm"] - m["lambda_bragg_nm"]; digits = 1) == 0.1
    @test round(m["theta_half_hi_deg"]; digits = 1) == 12.6
    @test p2(m["Rs"]) == 74.21 && p2(m["Rp"]) == 73.43
    A = m["absorbed_by_material_sharp"]
    @test round(100A["Mo"]; digits = 1) == 13.9 && round(100A["Si"]; digits = 1) == 9.2 && round(100A["Ru"]; digits = 1) == 2.2
    @test p2(m["R_inf"]) == 74.56 && m["N99"] == 40
    c = r["checks"]
    @test c["parratt_vs_tmm"] < 1e-13 && c["parratt_vs_abeles_sharp"] < 1e-13 && c["energy_balance_sharp"] < 1e-13
end

@testset "guide 03 step 6: optical constants table" begin
    ms = Dict(m["name"] => m for m in GET("/api/euv/materials")["materials"])
    tab = [("Mo", 0.07620, 0.00644), ("Si", 0.00100, 0.00183), ("MoS2", 0.03725, 0.00542), ("S", 0.01495, 0.00359),
           ("B4C", 0.03623, 0.00515), ("Ru", 0.11364, 0.01707)]
    for (n, δ, β) in tab
        @test round(ms[n]["delta"]; digits = 5) == δ
        @test round(ms[n]["beta"]; digits = 5) == β
    end
    @test maximum(max(abs(m["err_delta"]), abs(m["err_beta"])) for m in values(ms) if haskey(m, "err_delta")) <= 7e-4
    @test round(1 - ms["MoS2"]["beta"] / ms["Mo"]["beta"]; digits = 2) == 0.16           # "β drops by only 16 %"
end

@testset "guide 03 step 7 and results table" begin
    rows = Dict(r["name"] => r for r in POST("/api/euv/compare", Dict("stacks" => GET("/api/euv/presets")["presets"]))["rows"])
    # (name, d, Γ, R %, FWHM, θ½, R∞ %, N99, R(σ=0.3) %)
    tab = [(G_IDEAL, 6.960, 0.411, 73.82, 0.630, 12.60, 74.56, 40, 72.71),
           ("Mo/Si realistic (MoSi2 interlayers, σ = 0.3 nm)", 6.970, 0.308, 69.87, 0.573, 12.53, 71.08, 45, 69.87),
           ("Mo/B4C/Si barriers (Ru cap)", 6.950, 0.358, 73.01, 0.622, 12.26, 73.89, 42, 71.79),
           ("Mo/MoS2/Si barriers (Ru cap)", 6.960, 0.358, 72.95, 0.623, 12.59, 73.75, 41, 71.78),
           ("Mo/Si with MoS2 cap", 6.950, 0.410, 73.06, 0.630, 12.36, 73.94, 42, 71.93),
           ("MoS2/Si (Ru cap)", 6.900, 0.441, 51.15, 0.401, 11.55, 58.48, 74, 49.31),
           ("MoS2/Si, N = 80 (Ru cap)", 6.870, 0.399, 59.05, 0.308, 9.75, 59.67, 81, 57.53),
           ("Mo/MoS2 (MoS2 as spacer)", 7.200, 0.476, 39.08, 0.398, 11.58, 41.55, 60, 37.64)]
    for (n, d, Γ, R, fw, th, Ri, N99, R3) in tab
        r = rows[n]
        @test round(r["period_nm"]; digits = 3) == d
        @test round(r["gamma"]; digits = 3) == Γ
        @test p2(r["R"]) == R
        @test round(r["fwhm_nm"]; digits = 3) == fw
        @test round(r["theta_half_hi_deg"]; digits = 2) == th
        @test p2(r["R_inf"]) == Ri
        @test r["N99"] == N99
        @test p2(r["R_sigma03"]) == R3
    end
    # step 7 MoS2/Si optimum: d = 6.90 nm, Γ = 0.44
    o = POST("/api/euv/optimize", Dict("stack" => gpre("MoS2/Si (Ru cap)")))
    @test round(o["d_nm"]; digits = 2) == 6.89
    @test round(o["gamma"]; digits = 2) == 0.44
    # prose claims
    @test rows["Mo/MoS2/Si barriers (Ru cap)"]["R"] - rows["Mo/B4C/Si barriers (Ru cap)"]["R"] > -0.001     # "within 0.1 %"
    @test round(100 * (rows[G_IDEAL]["R"] - rows["Mo/Si with MoS2 cap"]["R"]); digits = 1) == 0.8              # "costs 0.8 %"
    @test 100 * (rows[G_IDEAL]["R"] - rows["MoS2/Si, N = 80 (Ru cap)"]["R"]) > 14.5                           # "15 points below"
end

@testset "guide 03 verification: FDTD table = pinned validation run" begin
    v = JSON.parsefile(joinpath(GOLDEN_DIR, "euv_fdtd_validation.json"))
    r1, r2 = v["rows"]; m = v["metrics"]
    @test r1["h_nm"] == 0.5 && r2["h_nm"] == 0.25 && r1["nz"] == 613 && r2["nz"] == 1174
    @test round(Int, r1["periods"]) == 377 && round(Int, r2["periods"]) == 380
    @test round(100r1["Rs"]; digits = 3) == 73.885 && round(100r1["Rp"]; digits = 3) == 73.094
    @test round(100r2["Rs"]; digits = 3) == 74.143 && round(100r2["Rp"]; digits = 3) == 73.358
    @test round(100r1["err_Rs"]; digits = 3) == -0.329 && round(100r1["err_Rp"]; digits = 3) == -0.339
    @test round(100r2["err_Rs"]; digits = 3) == -0.072 && round(100r2["err_Rp"]; digits = 3) == -0.074
    @test round(max(r1["err_rs"], r1["err_rp"]); sigdigits = 3) == 4.96e-3 && round(m["err_r_max"]; sigdigits = 3) == 1.03e-3
    @test round(m["order"]; digits = 2) == 2.26 && round(m["err_r_richardson"]; sigdigits = 2) == 2.8e-4
    @test round(Int, r1["wall_s"]) == 612 && round(Int, r2["wall_s"]) == 1849
    # TMM row = what the page computes now (so the pinned run still describes the current preset)
    d = gpre(G_IDEAL); mm = POST("/api/euv/reflect", Dict("stack" => d))["metrics"]
    @test m["R_s_tmm"] ≈ mm["Rs"] rtol = 1e-12
    @test m["R_p_tmm"] ≈ mm["Rp"] rtol = 1e-12
    @test round(100mm["Rs"]; digits = 3) == 74.215 && round(100mm["Rp"]; digits = 3) == 73.432
end

if tier_on(:full)
    @testset "guide 03 step 8: sensitivity (full tier)" begin
        s = POST("/api/euv/sensitivity", Dict("stack" => gpre(G_IDEAL)))
        Rσ = Dict(round(a; digits = 2) => b for (a, b) in zip(s["sigma"]["sigma_nm"], s["sigma"]["R"]))
        @test p2(Rσ[0.3]) == 72.71 && p2(Rσ[0.4]) == 71.80 && p2(Rσ[0.7]) == 67.09
        @test p2(Rσ[0.6]) == 69.04                                                            # "an effective σ ≈ 0.6 nm (69.04 %)"
        @test s["period_error"]["tol_pct_1pt"] ≈ 0.5
        mc = Dict(m["tau_nm"] => m for m in s["monte_carlo"])
        @test p2(mc[0.1]["mean"]) == 72.97 && p2(mc[0.1]["std"]) == 0.65
        @test p2(mc[0.2]["mean"]) == 68.59
        @test round(s["cap"]["best_d_nm"]; digits = 1) == 1.8 && p2(s["cap"]["best_R"]) == 73.84
        s2 = POST("/api/euv/sensitivity", Dict("stack" => gpre("MoS2/Si (Ru cap)"), "nmc" => 10))
        @test s2["period_error"]["tol_pct_1pt"] ≈ 0.2
    end
end
