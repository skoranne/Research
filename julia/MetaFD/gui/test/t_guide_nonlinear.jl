# Guide chapter 05_nonlinear_metasurfaces.md: replays the chapter's studio calls and checks every number it quotes, to
# the precision quoted. Fast tier: Wave & SHG of the dimer (compute + λ sweep) and of the pillar array, the nanodisk
# compute. Full tier: the nanodisk and pillar (M = 4, 5) sweeps, the DOE study, the local solver jobs (film trio and
# the dimer rcwa_jl). Remote tier: fmmax (dimer) and metafd_fdtd3d (suspended twin) on spark.

const GN_MD = read(joinpath(GUI_ROOT, "static", "guide", "05_nonlinear_metasurfaces.md"), String)
gn_card(k) = JSON.parse(collect(eachmatch(r"```studio-structure \w+\n(.*?)\n\s*```"s, GN_MD))[k][1])
gn_sig(x, q, n) = round(x; sigdigits = n) == q
gn_r(x, d) = round(x; digits = d)
gn_film(t) = (s = gn_card(1); s["layers"] = [Dict("name" => "LN film", "material" => "LiNbO3", "thickness_um" => t, "patterned" => false, "nonlinear" => true)];
              s["pattern"]["type"] = "none"; s["loss_Q"] = nothing; s["name"] = "film $(t)"; s)
"Preset of the Structure page that the chapter names (static/views/structure.js), parsed from the JS source."
gn_preset_has(text) = occursin(text, read(joinpath(GUI_ROOT, "static", "views", "structure.js"), String))

@testset "chapter 05: design cards match the Structure presets / validated twin" begin
    d = gn_card(1); tw = gn_card(2); pl = gn_card(3)
    @test d["pattern"]["alpha"] == 0.15 && d["pattern"]["period_um"][1] == 0.91659 && d["loss_Q"] == 2000 && d["layers"][1]["thickness_um"] == 0.3
    @test gn_preset_has("'Recommended dimer quasi-BIC (α=0.15, Λ=0.91659)'") && gn_preset_has("'Square LN pillars (t=0.6, Λ=0.92, w=0.828)'")
    Λ = 0.95928
    @test tw["pattern"]["period_um"][1] == Λ && isapprox(tw["layers"][1]["thickness_um"], 13Λ / 40; atol = 1e-6) && tw["pattern"]["alpha"] ≈ 1 - 10 / 14
    @test tw["substrate"] == "air" && tw["superstrate"] == "air" && tw["loss_Q"] === nothing
    @test pl["pattern"]["type"] == "pillar_array" && pl["pattern"]["w_um"] == 0.828 && pl["layers"][1]["thickness_um"] == 0.6
    @test round(Int, 1 / (1 / 2260 + 1 / 2000)) == 1061                              # loaded-Q estimate quoted in step 3
end

@testset "chapter 05: numbers quoted from results/ln_design" begin
    d = read(joinpath(METAFD_ROOT, "results", "ln_design", "shg_design.txt"), String)
    @test occursin("α=0.150 Λ=0.91659 λr=1.54998 Q=2.26e+03  η/I: lossless 1.489e-09 | Qm=1e4 7.597e-10 | 2e3 1.104e-10", d)
    # best α at Qm = 1e4 among the full-etch f0.7 rows is 0.075 (2.678e-9)
    sec = split(split(d, "## dimer t0.3 full f0.7 on SiO2")[2], "##")[1]
    rows = [(parse(Float64, m[1]), parse(Float64, m[2])) for m in eachmatch(r"α=([\d.]+) .*?Qm=1e4 ([\d.e+-]+)", sec)]
    @test length(rows) == 7 && first(rows[argmax(last.(rows))]) == 0.075 && gn_sig(maximum(last.(rows)), 2.68e-9, 3)
    f = read(joinpath(METAFD_ROOT, "results", "ln_design", "shg_fdtd.txt"), String)
    @test occursin("FDTD λr = 1.55116 um (RCWA 1.54990, Δ = 1.26 nm), Q = 479.4", f) && occursin("η/I = 7.5513e-11 cm^2/W", f)
    v = read(joinpath(METAFD_ROOT, "results", "ln_design", "shg_validation.txt"), String)
    r = [parse(Float64, m[1]) for m in eachmatch(r"ratio ([\d.]+)", v)]
    @test length(r) == 6 && maximum(abs.(r .- 1)) < 0.007
end

@testset "chapter 05: dimer on the Wave & SHG page" begin
    r = POST("/api/wave/compute", Dict("structure" => gn_card(1)))
    m = r["metrics"]
    @test gn_r(m["R"], 4) == 0.2318 && gn_r(m["T"], 4) == 0.2264 && gn_r(m["A"], 3) == 0.542
    @test gn_sig(m["eta_shg_cm2_W"], 1.103e-10, 4) && gn_sig(m["eta_shg_top_cm2_W"], 4.12e-11, 3) && gn_sig(m["eta_shg_bottom_cm2_W"], 6.91e-11, 3)
    @test gn_sig(m["conversion"], 1.10e-4, 3) && gn_sig(m["enhancement"], 2.39e5, 3) && gn_sig(m["eta_film_cm2_W"], 4.62e-16, 3)
    @test m["enhancement"] >= 1e5                                                # specification met
    sw = POST("/api/wave/spectrum", Dict("structure" => gn_card(1), "lo" => 1.5, "hi" => 1.6, "n" => 61))["metrics"]
    @test gn_r(sw["lambda_res_um"], 4) == 1.5500 && gn_sig(sw["eta_peak_cm2_W"], 1.103e-10, 4)
    @test gn_r(sw["fwhm_eta_nm"], 3) == 0.838 && round(Int, sw["Q"]) == 1191
    @test abs(sw["lambda_res_um"] - 1.55) * 1e3 <= 1                              # specification ± 1 nm
    @test gn_sig(1.103e-10 / 1.94e-12, 57, 2)                                    # dimer / pillar peak ratio quoted
end

@testset "chapter 05: pillar array (M = 3)" begin
    pl = gn_card(3)
    m = POST("/api/wave/compute", Dict("structure" => pl))["metrics"]
    @test gn_sig(m["eta_shg_cm2_W"], 8.24e-14, 3) && round(Int, m["enhancement"]) == 49 && m["M"] == 3 && m["orders"] == 49
    if tier_on(:full)                                                         # the resonance sweep is ~1 min
        sw = POST("/api/wave/spectrum", Dict("structure" => pl, "lo" => 1.5, "hi" => 1.6, "n" => 61))["metrics"]
        @test gn_r(sw["lambda_res_um"], 4) == 1.5438 && round(Int, sw["Q"]) == 285 && gn_sig(sw["eta_peak_cm2_W"], 1.94e-12, 3)
        p2 = deepcopy(pl); p2["source"]["lambda_um"] = 1.54378
        m2 = POST("/api/wave/compute", Dict("structure" => p2))["metrics"]
        @test round(Int, m2["enhancement"]) == 1158 && gn_sig(m2["eta_film_cm2_W"], 1.68e-15, 3)
        @test gn_r(m2["R"], 3) == 0.786 && gn_r(m2["T"], 3) == 0.042 && gn_r(m2["A"], 3) == 0.172
    end
end

@testset "chapter 05: nanodisk preset at 1.55 µm" begin
    nd = gn_card(3); nd["pattern"]["type"] = "nanodisk_array"; nd["pattern"]["period_um"] = [0.85, 0.85]
    nd["pattern"]["shape"] = "circle"; nd["pattern"]["w_um"] = 0.55; nd["pattern"]["d_um"] = 0.55
    @test gn_preset_has("'LN nanodisk array (t=0.6, Λ=0.85, d=0.55)'")
    m = POST("/api/wave/compute", Dict("structure" => nd))["metrics"]
    @test gn_sig(m["eta_shg_cm2_W"], 1.73e-15, 3) && gn_r(m["enhancement"], 2) == 1.03
    if tier_on(:full)
        sw = POST("/api/wave/spectrum", Dict("structure" => nd, "lo" => 1.5, "hi" => 1.6, "n" => 61))["metrics"]
        @test sw["peak_at_edge"]                                                   # no resonance in 1.5–1.6 µm
    end
end

function gn_jobs(structure, runs; timeout = 3600)
    r = POST("/api/jobs", Dict("structure" => structure, "runs" => [Dict("solver" => s, "node" => n, "params" => p) for (s, n, p) in runs]))
    out = Dict{String,Any}()
    for j in r["jobs"]
        t = time(); res = nothing
        while time() - t < timeout
            res = GET("/api/job"; id = j["id"])
            res["status"]["state"] in ("done", "failed", "cancelled", "interrupted") && break
            sleep(2)
        end
        out[j["solver"]] = res
    end
    out
end
gn_m(r, k) = r["result"]["metrics"][k]

if tier_on(:full)
    @testset "chapter 05: pillar Fourier check (M = 4, 5)" begin
        pl = gn_card(3)
        s4 = POST("/api/wave/spectrum", Dict("structure" => pl, "lo" => 1.5, "hi" => 1.6, "n" => 61, "M" => 4))["metrics"]
        @test gn_r(s4["lambda_res_um"], 4) == 1.5460 && gn_sig(s4["eta_peak_cm2_W"], 1.62e-12, 3) && round(Int, s4["Q"]) == 288
        @test round(Int, 100 * (s4["eta_peak_cm2_W"] / 1.9445e-12 - 1)) == -16
        s5 = POST("/api/wave/spectrum", Dict("structure" => pl, "lo" => 1.5, "hi" => 1.6, "n" => 61, "M" => 5))["metrics"]
        @test gn_r(s5["lambda_res_um"], 4) == 1.5467 && gn_sig(s5["eta_peak_cm2_W"], 1.19e-12, 3) && round(Int, s5["Q"]) == 286
        @test round(Int, 100 * (s5["eta_peak_cm2_W"] / 1.9445e-12 - 1)) == -39 && round(Int, 1.103e-10 / s5["eta_peak_cm2_W"]) == 92
    end

    @testset "chapter 05: DOE Latin hypercube over α and Λ" begin
        b = Dict("structure" => gn_card(1), "params" => [Dict("name" => "alpha", "lo" => 0.08, "hi" => 0.25, "levels" => 3),
                                                         Dict("name" => "period", "lo" => 0.905, "hi" => 0.925, "levels" => 3)],
                 "design" => "lhs", "n" => 16, "evaluator" => Dict("mode" => "peak", "window_nm" => 15, "tolerance_dnm" => 0),
                 "objective" => Dict("key" => "eta", "sense" => "max", "tol_nm" => 2))
        id = POST("/api/doe/start", b)["id"]
        st = nothing; t = time()
        while time() - t < 5400
            st = GET("/api/doe/status"; id = id); st["state"] == "running" || break; sleep(5)
        end
        @test st["state"] == "done"
        # row "i" is completion order (parallel evaluation); the 16 LHS points are fixed, so rows are keyed by α
        @test length(st["rows"]) == 16 && st["pareto_keys"] == ["eta", "fwhm_nm"]
        rows = Dict(round(r["alpha"]; digits = 3) => r for r in st["rows"])
        @test length(rows) == 16
        front = Set(round(r["alpha"]; digits = 3) for r in st["rows"] if r["i"] in st["pareto"])
        @test front == Set([0.150, 0.164, 0.175, 0.177, 0.207, 0.218, 0.220, 0.245, 0.235])
        @test rows[0.245]["peak_at_edge"] && rows[0.235]["peak_at_edge"] && rows[0.188]["peak_at_edge"] && !(0.188 in front)
        @test gn_r(rows[0.245]["period"], 3) == 0.906 && gn_r(rows[0.235]["period"], 3) == 0.908 && gn_r(rows[0.188]["period"], 5) == 0.90675
        q = [(0.150, 0.91254, 1.5444, 1.092e-10, 1191, 0.834, 4), (0.164, 0.92091, 1.5541, 1.070e-10, 1055, 0.948, 4),
             (0.175, 0.92350, 1.5563, 1.021e-10, 965, 1.038, 4), (0.177, 0.91861, 1.5491, 9.92e-11, 941, 1.060, 3),
             (0.207, 0.91249, 1.5365, 7.81e-11, 734, 1.348, 3), (0.218, 0.91704, 1.5410, 7.07e-11, 668, 1.485, 3),
             (0.220, 0.91936, 1.5439, 6.95e-11, 656, 1.514, 3)]
        for (a, L, lr, η, Q, fw, nd) in q
            r = rows[a]
            @test gn_r(r["period"], 5) == L && abs(r["lam_res_um"] - lr) <= 0.51e-4      # quoted to 4 decimals (1.53650 is a tie)
            @test gn_sig(r["eta"], η, nd) && round(Int, r["Q"]) == Q && gn_r(r["fwhm_nm"], 3) == fw
        end
        low = [a for a in keys(rows) if a <= 0.14]
        @test length(low) == 6 && isempty(intersect(Set(low), front))
        @test round(st["best"]["alpha"]; digits = 3) == 0.177 && count(r -> !r["peak_at_edge"] && r["lam_err_nm"] <= 2, st["rows"]) == 1
        @test argmax(a -> rows[a]["eta"], collect(keys(rows))) == 0.150
    end

    @testset "chapter 05: local solver jobs (film trio, dimer rcwa_jl)" begin
        res = gn_jobs(gn_film(0.3), [("tmm", "local", Dict()), ("metafd_nl1d", "local", Dict()), ("rcwa_jl", "local", Dict("points" => 11))])
        @test all(r -> r["status"]["state"] == "done", values(res))
        for id in ("tmm", "rcwa_jl", "metafd_nl1d")
            @test gn_sig(gn_m(res[id], "eta_shg_cm2_W"), 4.62486e-16, 6)
        end
        @test gn_sig(gn_m(res["tmm"], "eta_shg_top_cm2_W"), 1.5393e-17, 5) && gn_sig(gn_m(res["rcwa_jl"], "eta_shg_top_cm2_W"), 1.5393e-17, 5)
        @test gn_sig(gn_m(res["metafd_nl1d"], "eta_shg_top_cm2_W"), 1.5370e-17, 5)
        @test round(100 * (gn_m(res["metafd_nl1d"], "eta_shg_top_cm2_W") / gn_m(res["tmm"], "eta_shg_top_cm2_W") - 1); digits = 2) == -0.15
        @test gn_r(gn_m(res["tmm"], "R"), 6) == 0.109967 && gn_r(gn_m(res["rcwa_jl"], "R"), 6) == 0.109967 && gn_r(gn_m(res["metafd_nl1d"], "R"), 6) == 0.110008
        @test round(100 * (gn_m(res["metafd_nl1d"], "R") / gn_m(res["tmm"], "R") - 1); digits = 2) == 0.04
        r = gn_jobs(gn_card(1), [("rcwa_jl", "local", Dict("points" => 21))])["rcwa_jl"]
        @test r["status"]["state"] == "done"
        @test gn_sig(gn_m(r, "eta_shg_peak_cm2_W"), 1.103e-10, 4) && gn_r(gn_m(r, "lambda_res_um"), 4) == 1.5500 && round(Int, gn_m(r, "Q")) == 1192
        @test gn_r(gn_m(r, "R"), 6) == 0.231847 && gn_r(gn_m(r, "T"), 6) == 0.226362
        @test round(1000 * abs(gn_m(r, "eta_shg_peak_cm2_W") / 1.104e-10 - 1)) == 1        # 0.1 % from shg_design.txt
    end
end

if tier_on(:remote)
    @testset "chapter 05: spark solvers (fmmax on the dimer, metafd_fdtd3d on the twin)" begin
        r = gn_jobs(gn_card(1), [("fmmax", "spark", Dict("points" => 21))])["fmmax"]
        @test r["status"]["state"] == "done"
        @test gn_r(gn_m(r, "R"), 6) == 0.231867 && gn_r(gn_m(r, "T"), 6) == 0.226344
        res = gn_jobs(gn_card(2), [("metafd_fdtd3d", "spark", Dict("lambda_um" => 1.55116, "Q" => 479.4, "frames" => 4, "cpu" => true)),
                                   ("rcwa_jl", "local", Dict("points" => 21))]; timeout = 7200)
        f = res["metafd_fdtd3d"]; c = res["rcwa_jl"]
        @test f["status"]["state"] == "done" && c["status"]["state"] == "done"
        @test gn_sig(gn_m(f, "eta_shg_cm2_W"), 7.556e-11, 4) && gn_r(gn_m(f, "steady_state_ratio"), 4) == 0.9999
        @test gn_r(gn_m(f, "R") + gn_m(f, "T"), 4) == 1.0044 && gn_m(f, "fdtd_steps") == 177109
        @test gn_sig(gn_m(c, "eta_shg_peak_cm2_W"), 7.572e-11, 4) && gn_r(gn_m(c, "lambda_res_um"), 4) == 1.5499 && round(Int, gn_m(c, "Q")) == 476
        @test round(100 * (gn_m(f, "eta_shg_cm2_W") / gn_m(c, "eta_shg_peak_cm2_W") - 1); digits = 2) == -0.21
    end
end
