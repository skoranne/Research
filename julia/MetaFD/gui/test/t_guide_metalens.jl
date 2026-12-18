# Guide chapter 02_metalens.md: replays the Metalens page calls of the chapter and checks every number it quotes, to
# the precision quoted. Fast tier: lens A (SH, P 0.4, H 0.8), the first try (H 0.6) and lens B (FF, P 0.6, H 1.5)
# by in-process RCWA + angular spectrum (~1 min each on a loaded machine). Full tier: the metafd_lens2d full-wave jobs
# of both lenses on the local CPU (~10–40 min each).

gm_card() = JSON.parse(match(r"```studio-structure metalens\n(.*?)\n\s*```"s, read(joinpath(GUI_ROOT, "static", "guide", "02_metalens.md"), String))[1])
gm_design(P, H, harm) = POST("/api/metalens/design", Dict("structure" => gm_card(), "P_um" => P, "H_um" => H, "material" => "LiNbO3",
                                                         "geometry" => "ridges", "D_um" => 20, "f_um" => 10, "harmonic" => harm, "nw" => 41))
gm_r(x, d) = round(x; digits = d)
const GM = Dict{String,Any}()

@testset "chapter 02: design card = SH metalens preset with lens A settings" begin
    s = gm_card()
    L = s["pattern"]["lens"]
    @test s["pattern"]["type"] == "metalens" && L["harmonic"] == "SH" && L["P_um"] == 0.4 && L["H_um"] == 0.8
    @test L["D_um"] == 20 && L["f_um"] == 10 && L["geometry"] == "ridges" && L["material"] == "LiNbO3"
    @test s["source"]["lambda_um"] == 1.55 && s["substrate"] == "SiO2" && s["superstrate"] == "air"
end

@testset "chapter 02: first try, H = 0.6 µm" begin
    r = gm_design(0.4, 0.6, "SH"); m = r["metrics"]
    @test gm_r(r["library"]["sh"]["coverage_rad"] / π, 2) == 1.61
    @test gm_r(r["phase_err_rms_rad"], 3) == 0.623
    @test gm_r(m["focal_um"], 2) == 10.15 && gm_r(m["focal_shift_pct"], 2) == 1.45 && gm_r(m["fwhm_um"], 3) == 0.484
end

@testset "chapter 02: lens A (SH lens, P 0.4, H 0.8)" begin
    r = gm_design(0.4, 0.8, "SH"); m = r["metrics"]; L = r["library"]
    GM["A"] = r
    @test r["lambda_design_um"] == 0.775 && r["n_atoms"] == 50 && r["D_um"] ≈ 20
    @test gm_r(L["sh"]["coverage_rad"] / π, 2) == 2.14 && gm_r(L["ff"]["coverage_rad"] / π, 2) == 1.03
    @test gm_r(r["phase_err_rms_rad"], 3) == 0.249
    w = r["widths_um"]
    @test length(unique(w)) == 18 && gm_r(minimum(w), 3) == 0.086 && gm_r(maximum(w), 3) == 0.376
    @test round(Int, 1000 * (0.4 - maximum(w))) == 24                         # narrowest gap 24 nm
    @test gm_r(m["focal_um"], 3) == 9.964 && gm_r(m["focal_shift_pct"], 2) == -0.36
    @test gm_r(m["fwhm_um"], 3) == 0.461 && gm_r(m["fwhm_dl_um"], 3) == 0.486 && gm_r(m["fwhm_ratio"], 3) == 0.950
    @test gm_r(m["NA"], 3) == 0.707 && gm_r(100m["eff_focus"], 1) == 66.3
    η = [L["sh"]["eta0_cm2_W"][findfirst(==(x), L["w"])] for x in w]       # SH efficiency of the selected ridges
    @test round(minimum(η); sigdigits = 2) == 2.4e-15 && round(maximum(η); sigdigits = 2) == 5.9e-15
    # the diffraction limit is the 1D one, 0.886 λ / (2 NA)
    @test m["fwhm_dl_um"] ≈ 0.886 * 0.775 / (2 * sin(atan(10 / 10)))
end

@testset "chapter 02: lens B (FF lens, P 0.6, H 1.5)" begin
    r = gm_design(0.6, 1.5, "FF"); m = r["metrics"]; L = r["library"]
    GM["B"] = r
    @test r["n_atoms"] == 33 && gm_r(r["D_um"], 1) == 19.8
    @test gm_r(L["ff"]["coverage_rad"] / π, 2) == 1.90 && gm_r(r["phase_err_rms_rad"], 3) == 0.087
    w = r["widths_um"]
    @test gm_r(minimum(w), 3) == 0.049 && gm_r(maximum(w), 3) == 0.564 && round(Int, 1000 * (0.6 - maximum(w))) == 36
    @test gm_r(m["focal_um"], 3) == 9.874 && gm_r(m["focal_shift_pct"], 2) == -1.26
    @test gm_r(m["fwhm_um"], 3) == 0.927 && gm_r(m["fwhm_dl_um"], 3) == 0.976 && gm_r(m["fwhm_ratio"], 3) == 0.950
    @test gm_r(m["NA"], 3) == 0.704 && gm_r(100m["eff_focus"], 1) == 77.3
end

if tier_on(:full)
    @testset "chapter 02: arg C(w) vs the linear phase arg t(w) at 0.775 µm (what the FDTD tests)" begin
        haskey(GM, "A") || (GM["A"] = gm_design(0.4, 0.8, "SH"))
        s = gm_card(); s["source"]["lambda_um"] = 0.775
        b = POST("/api/metalens/design", Dict("structure" => s, "P_um" => 0.4, "H_um" => 0.8, "material" => "LiNbO3",
                                               "geometry" => "ridges", "D_um" => 20, "f_um" => 10, "harmonic" => "FF", "nw" => 41))
        A = GM["A"]; w = A["library"]["w"]
        @test b["library"]["w"] == w && gm_r(b["library"]["ff"]["coverage_rad"] / π, 2) == 2.10
        sel = [findfirst(==(x), w) for x in A["widths_um"]]
        d = angle.(cis.(Float64.(A["library"]["sh"]["phase"][sel]) .- Float64.(b["library"]["ff"]["phase"][sel])))
        r = angle.(cis.(d .- angle(sum(cis.(d)))))
        @test gm_r(sqrt(sum(abs2, r) / length(r)), 3) == 0.199 && gm_r(maximum(abs.(r)), 3) == 0.381
    end

    "Start the metafd_lens2d job (local CPU) of a design response, as the page's Verify full-wave button does."
    function gm_job(r, harm, P, H)
        s = gm_card(); L = s["pattern"]["lens"]
        merge!(L, Dict("harmonic" => harm, "P_um" => P, "H_um" => H, "widths_um" => r["widths_um"]))
        s["pattern"]["period_um"] = [P, P]; s["pattern"]["etch_um"] = H; s["layers"][1]["thickness_um"] = H
        POST("/api/jobs", Dict("solver" => "metafd_lens2d", "node" => "local", "structure" => s,
                               "params" => Dict("cpu" => true, "predicted" => r["metrics"])))["jobs"][1]["id"]
    end
    function gm_wait(id; timeout = 4 * 3600)
        t = time(); res = nothing
        while time() - t < timeout
            res = GET("/api/job"; id = id)
            res["status"]["state"] in ("done", "failed", "cancelled", "interrupted") && break
            sleep(10)
        end
        res
    end

    @testset "chapter 02: full-wave metafd_lens2d of lens A and lens B (local CPU)" begin
        haskey(GM, "A") || (GM["A"] = gm_design(0.4, 0.8, "SH"))
        haskey(GM, "B") || (GM["B"] = gm_design(0.6, 1.5, "FF"))
        ia = gm_job(GM["A"], "SH", 0.4, 0.8); ib = gm_job(GM["B"], "FF", 0.6, 1.5)
        a = gm_wait(ia); b = gm_wait(ib)
        @test a["status"]["state"] == "done" && b["status"]["state"] == "done"
        m = a["result"]["metrics"]
        @test m["lambda_run_um"] == 0.775 && occursin("grid 1560 × 1056", a["log"]) && occursin("4098 steps", a["log"])
        @test gm_r(m["focal_um"], 3) == 9.833 && gm_r(100 * (m["focal_um"] / 10 - 1), 2) == -1.67
        @test gm_r(m["fwhm_um"], 3) == 0.464 && gm_r(m["fwhm_ratio"], 3) == 0.955
        @test gm_r(100m["eff_focus"], 1) == 52.6 && gm_r(100m["T"], 1) == 82.6 && gm_r(100 * m["eff_focus"] / m["T"], 1) == 63.7
        @test gm_r(m["focal_um"] - GM["A"]["metrics"]["focal_um"], 2) == -0.13
        n = b["result"]["metrics"]
        @test n["lambda_run_um"] == 1.55
        @test occursin("grid 1548 × 1098", b["log"]) && occursin("6118 steps", b["log"])
        @test gm_r(n["focal_um"], 3) == 9.300 && gm_r(100 * (n["focal_um"] / 10 - 1), 1) == -7.0
        @test gm_r(n["fwhm_um"], 3) == 0.898 && gm_r(n["fwhm_ratio"], 3) == 0.921
        @test gm_r(100n["eff_focus"], 1) == 73.8 && gm_r(100n["T"], 1) == 90.0 && gm_r(100 * n["eff_focus"] / n["T"], 1) == 82.0
        @test gm_r(n["focal_um"] - GM["B"]["metrics"]["focal_um"], 2) == -0.57
        @test abs(n["focal_um"] / 10 - 1) > 0.02                                 # the chapter says lens B misses the 2 % target
    end
end
