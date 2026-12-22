# Guide chapter 07_nesl_fdtd.md: replays the NESL FDTD page calls of the chapter and checks every number it quotes, to
# the precision quoted. No NESL run is needed: the chapter's numbers come from the preflight and the reference kernel.
gn_pre(; kw...) = POST("/api/yee3d/preflight", Dict("cfg" => Dict(string(k) => v for (k, v) in kw)))
gn_lv(pf, id) = only(filter(c -> c["id"] == id, pf["checks"]))
gn_text() = read(joinpath(GUI_ROOT, "static", "guide", "07_nesl_fdtd.md"), String)

@testset "chapter 07: verification grids" begin
    t = gn_text()
    @test occursin("12×10×8, 24×20×16, 48×40×36", t) && occursin("24 rows", t) && occursin("4096", t)
    run = read(joinpath(GUI_ROOT, "jobs", "run_nesl_yee3d.jl"), String)
    @test occursin("((12, 10, 8), (24, 20, 16), (48, 40, 36))", run)            # 3 grids x 2 precisions x 2 variants x 2 media
    @test yee_facts()["node"]["gpu_threshold_elements"] == 4096 && 12 * 10 * 8 < 4096 < 24 * 20 * 16
end

@testset "chapter 07: default preflight table" begin
    d = gn_pre()["derived"]
    @test round(d["cfl_limit"]; digits = 3) == 0.577
    @test d["ppw"] == 31
    @test round(100 * d["vp_error_axis"]; digits = 3) == -0.128
    @test round(100 * d["vp_error_diag"]; digits = 4) == -0.0143
    @test ceil(Int, d["ppw_for_1e-3"]) == 36
end

@testset "chapter 07: the three edits" begin
    pf = gn_pre(S = 0.6)
    @test pf["verdict"] == "blocked" && gn_lv(pf, "cfl")["level"] == "error" && gn_lv(pf, "cfl")["fix"]["S"] == 0.548
    @test 0.548 ≈ floor(0.95 / sqrt(3); digits = 3)
    @test status_of(() -> POST("/api/yee3d/start", Dict("cfg" => Dict("S" => 0.6, "node" => "local")))) == 400
    si = gn_pre(n_max = 3.5); d = si["derived"]
    @test round(d["ppw"]; digits = 2) == 8.86 && round(100 * d["vp_error_axis"]; digits = 2) == -2.04
    @test gn_lv(si, "resolution")["level"] == "warn" && gn_lv(si, "resolution")["fix"]["h_nm"] == 22.1
    @test 1550 / (3.5 * 22.1) ≈ 20 atol = 0.05
    @test ceil(Int, d["ppw_for_1e-3"]) == 41
    d10 = gn_pre(n_max = 3.5, h_nm = 10)["derived"]
    @test round(d10["ppw"]; digits = 1) == 44.3 && round(100 * d10["vp_error_axis"]; digits = 3) == -0.082
    big = gn_pre(nx = 512, ny = 512, nz = 512, steps = 64, mem_avail_gb = 40)
    @test round(big["derived"]["memory_gb"]; digits = 1) == 36.8 && gn_lv(big, "memory")["level"] == "error"
    @test gn_lv(big, "memory")["fix"] == Dict("prec" => "fp32") && yee_facts()["node"]["guard_gb"] == 25
    mid = gn_pre(nx = 256, ny = 256, nz = 256, steps = 256, mem_avail_gb = 40)
    @test round(mid["derived"]["memory_gb"]; digits = 2) == 5.91 && gn_lv(mid, "memory")["level"] == "ok"
    @test gn_lv(gn_pre(nx = 64, ny = 64, nz = 64), "cache")["level"] == "warn"
end

@testset "chapter 07: plane-wave table" begin
    w(m) = POST("/api/yee3d/wave_local", Dict("cfg" => Dict("mode" => "wave", "nx" => 64, "ny" => 8, "nz" => 8, "periods" => m, "eps" => 2.25, "steps" => 200)))
    a = w(4); b = w(2)
    @test a["points_per_wavelength"] == 16 && b["points_per_wavelength"] == 32
    @test round(100 * a["vp_error_measured"]; digits = 4) == -0.5712 == round(100 * a["vp_error_yee"]; digits = 4)
    @test round(100 * b["vp_error_measured"]; digits = 4) == -0.1428 == round(100 * b["vp_error_yee"]; digits = 4)
    @test round(a["phase_lag_rad"]; digits = 3) == 0.150 && round(b["phase_lag_rad"]; digits = 4) == 0.0187
    @test a["vp_error_yee"] / b["vp_error_yee"] ≈ 4 rtol = 0.01
end
