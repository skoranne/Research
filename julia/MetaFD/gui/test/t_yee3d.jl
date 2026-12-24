# NESL FDTD page: the Julia reference kernel (jobs/lib/yee3d_ref.jl), the numerics behind the preflight, every
# preflight rule, and the routes. The NESL/VCODE runs themselves need spark (remote tier).
using .Yee3DRef

const YC = Yee3DRef
ycfg(; kw...) = yee_cfg(Dict("cfg" => Dict(string(k) => v for (k, v) in kw)))
levels(pf) = Dict(x["id"] => x["level"] for x in pf["checks"])
"the kernel written a second time, with whole-array shifts, in the order of nesl/src/yee3d.nesl"
function shift_step!(st, ce, c)
    ex, ey, ez, hx, hy, hz = st; cx, cy, cz = ce; sh = circshift
    hx .-= c .* ((sh(ez, (0, -1, 0)) .- ez) .- (sh(ey, (0, 0, -1)) .- ey))
    hy .-= c .* ((sh(ex, (0, 0, -1)) .- ex) .- (sh(ez, (-1, 0, 0)) .- ez))
    hz .-= c .* ((sh(ey, (-1, 0, 0)) .- ey) .- (sh(ex, (0, -1, 0)) .- ex))
    ex .+= cx .* ((hz .- sh(hz, (0, 1, 0))) .- (hy .- sh(hy, (0, 0, 1))))
    ey .+= cy .* ((hx .- sh(hx, (0, 0, 1))) .- (hz .- sh(hz, (1, 0, 0))))
    ez .+= cz .* ((hy .- sh(hy, (1, 0, 0))) .- (hx .- sh(hx, (0, 1, 0))))
    st
end

@testset "hrand is the NESL hash" begin
    # values of nesl/scripts/common.jl hrand (and src/yee3d.nesl); the NESL side generates its inputs with it
    @test YC.hrand(0, 1) ≈ mod(mod(mod(mod(7, 46337) * 7919 + 13, 46337)^2 + 17, 46337)^2 + 31, 46337) / 46337 - 0.5
    @test all(-0.5 <= YC.hrand(i, s) < 0.5 for i in 0:500, s in 1:16)
    @test length(unique(YC.hrand(i, 3) for i in 0:999)) > 950
    common = joinpath(REPO_ROOT, "nesl", "scripts", "common.jl")
    if isfile(common)        # the formula text is the same in both files
        f(s) = match(r"u = mod\(mod\(i \+ 7s, 46337\) \* 7919 \+ 13, 46337\)\s+v = mod\(u \* u \+ 17, 46337\)\s+w = mod\(v \* v \+ 31, 46337\)\s+w / 46337.0 - 0.5", s)
        @test f(read(common, String)) !== nothing
        @test f(read(joinpath(GUI_ROOT, "jobs", "lib", "yee3d_ref.jl"), String)) !== nothing
    end
end

@testset "reference kernel = shifted-array transcription, bit for bit" begin
    for T in (Float64, Float32), vac in (1, 0)
        a, ce = YC.yee_inputs(T, 9, 7, 5, 0.5, vac); b = deepcopy(a)
        YC.yee_run!(a, ce, T(0.5), 7)
        for _ in 1:7
            shift_step!(b, ce, T(0.5))
        end
        @test all(a[i] == b[i] for i in 1:6)
        @test eltype(a[1]) == T
    end
    st, ce = YC.yee_inputs(Float64, 6, 5, 4, 0.5, 0)
    @test all(x -> 0.5 / 4 - 1e-12 <= x <= 0.5 / 1 + 1e-12, ce[1])          # eps in 1..4
    @test ce[1] != ce[2]
end

@testset "energy and projections" begin
    st, ce = YC.yee_inputs(Float64, 12, 10, 8, 0.5, 0)
    e0 = YC.yee_energy(st, ce, 0.5)
    YC.yee_run!(st, ce, 0.5, 300)
    @test abs(YC.yee_energy(st, ce, 0.5) / e0 - 1) < 0.5               # leapfrog energy oscillates, it does not drift away
    p, s = YC.yee_proj(st)
    @test length(p) == 6 && all(abs.(p) .<= s)
    st2 = deepcopy(st); st2[3][2, 3, 4] += 1e-6                        # one value changed: a projection must move
    @test YC.yee_proj(st2)[1] != p
end

@testset "stability limit is where the kernel blows up" begin
    @test yee_cfl_limit((64, 64, 64), 1.0) ≈ 1 / sqrt(3)
    @test yee_cfl_limit((64, 64, 1), 1.0) ≈ 1 / sqrt(2)
    @test yee_cfl_limit((64, 1, 1), 1.5) ≈ 1.5
    grow(S) = begin
        st, _ = YC.yee_inputs(Float64, 8, 8, 8, S, 1); ce = ntuple(_ -> fill(S, 8, 8, 8), 3)
        e0 = YC.yee_energy(st, ce, S); YC.yee_run!(st, ce, S, 400); YC.yee_energy(st, ce, S) / e0
    end
    lim = yee_cfl_limit((8, 8, 8), 1.0)
    @test grow(0.98lim) < 50
    @test grow(1.03lim) > 1e6
end

@testset "dispersion relation" begin
    @test yee_w((0.3, 0.0, 0.0), 1.0, 1.0) ≈ 0.3                        # the magic time step in 1D: no dispersion
    @test isnan(yee_w((π, π, π), 0.6, 1.0))                             # above the 3D limit
    for (N, S, n) in ((200.0, 0.5, 1.0), (300.0, 0.4, 1.5))
        @test yee_vp_error(N, S, n) ≈ -(π^2 / 6) * (1 - (S / n)^2) / N^2 rtol = 2e-3
    end
    @test yee_vp_error(20.0, 0.5, 1.0) < yee_vp_error(20.0, 0.5, 1.0; dir = (1.0, 1.0, 1.0)) < 0     # the axis is the worst direction
    @test abs(yee_vp_error(yee_ppw_for(1e-3, 0.5, 1.0), 0.5, 1.0)) ≈ 1e-3 rtol = 0.02
    # the kernel itself: a plane-wave eigenmode advances by exactly w per step and keeps its shape
    for (T, tol) in ((Float64, 1e-11), (Float32, 2e-4)), eps in (1.0, 2.25)
        nx, m, S, k = 40, 2, 0.5, 60
        st, ce, c, w = YC.plane_wave(T, nx, 4, 3, m, eps, S)
        @test w ≈ yee_w((2π * m / nx, 0.0, 0.0), S, sqrt(eps))
        YC.yee_run!(st, ce, c, k)
        @test maximum(abs(st[2][i, 2, 2] - cos(2π * m * (i - 1) / nx - k * w)) for i in 1:nx) < tol
        @test maximum(abs, st[1]) < tol && maximum(abs, st[3]) < tol
        ph = -YC.mode_phase(st[2], m); ph += 2π * round((k * w - ph) / 2π)
        @test ph / k ≈ w rtol = (T == Float64 ? 1e-12 : 1e-5)
    end
end

@testset "preflight: a sound run is ready" begin
    pf = yee_preflight(ycfg(mem_avail_gb = 60.0); rows = Dict{String,Any}[])
    @test pf["verdict"] == "ready" && pf["n_error"] == 0 && pf["n_warn"] == 0
    L = levels(pf)
    @test L["build"] == "ok" && L["cfl"] == "ok" && L["resolution"] == "ok" && L["memory"] == "ok" && L["timing"] == "ok"
    d = pf["derived"]
    @test d["cells"] == 128^3 && d["cell_steps"] == 128^3 * 2048
    @test d["ppw"] ≈ 31 && d["cfl_limit"] ≈ 1 / sqrt(3)
    @test d["dt_fs"] ≈ 0.5 * 0.05 / 0.299792458
    @test length(pf["curve"]["N"]) == length(pf["curve"]["axis"]) && all(pf["curve"]["axis"] .>= pf["curve"]["diag"])
    @test wire(pf)["verdict"] == "ready"
end

@testset "preflight: each rule" begin
    rows = Dict{String,Any}[]
    pre(; kw...) = yee_preflight(ycfg(; kw...); rows = rows)
    # stability, and the fix it offers removes the error
    pf = pre(S = 0.6); x = only(filter(c -> c["id"] == "cfl", pf["checks"]))
    @test x["level"] == "error" && pf["verdict"] == "blocked" && x["fix"]["S"] < 1 / sqrt(3)
    @test levels(pre(S = x["fix"]["S"]))["cfl"] == "ok"
    @test levels(pre(S = 0.575))["cfl"] == "warn"
    @test levels(pre(S = 0.69, nz = 1))["cfl"] == "ok"                      # a 2D sheet may go to 1/sqrt(2)
    @test levels(pre(mode = "wave", S = 1.4, eps = 9.0, nx = 64, ny = 1, nz = 1))["cfl"] == "ok"   # n = 3 in 1D: limit 3
    # builds
    @test levels(pre(build = "main-19dec"))["build"] == "error"
    @test levels(pre(build = "nope"))["build"] == "error"
    unv = merge(yee_facts(), Dict("builds" => Any[Dict("id" => "x9", "label" => "new", "nesl_home" => "/x", "status" => "unverified", "evidence" => "none yet")]))
    @test levels(yee_preflight(ycfg(build = "x9"); rows = rows, facts = unv))["build"] == "warn"
    @test levels(yee_preflight(ycfg(build = "x9", mode = "verify"); rows = rows, facts = unv))["build"] == "info"
    # resolution of the planned grid
    @test levels(pre(h_nm = 200.0))["resolution"] == "warn"                 # 7.75 points per wavelength
    @test levels(pre(h_nm = 50.0, n_max = 3.5))["resolution"] == "warn"     # 8.9 points in silicon
    @test levels(pre(h_nm = 1000.0))["resolution"] == "error"               # 1.55 points: below sampling
    @test !haskey(levels(pre(mode = "verify")), "resolution")
    # memory against the node
    @test levels(pre(nx = 512, ny = 512, nz = 512, steps = 64, mem_avail_gb = 40.0))["memory"] == "error"
    @test levels(pre(mem_avail_gb = 27.5))["memory"] == "warn"
    @test levels(pre())["memory"] == "info"                                 # node not probed
    @test yee_memory_gb(10^7, "fp32", 0, true, yee_facts()) < yee_memory_gb(10^7, "fp64", 0, true, yee_facts())
    @test yee_memory_gb(10^7, "fp64", 1, true, yee_facts()) < yee_memory_gb(10^7, "fp64", 0, true, yee_facts())
    @test yee_memory_gb(10^7, "fp64", 0, false, yee_facts()) < yee_memory_gb(10^7, "fp64", 0, true, yee_facts())
    # device thresholds
    L = levels(pre(nx = 12, ny = 10, nz = 8, steps = 64))
    @test L["gpu_threshold"] == "warn" && L["cache"] == "warn"
    @test !haskey(levels(pre(nx = 12, ny = 10, nz = 8, backend = "cpu")), "gpu_threshold")
    @test !haskey(levels(pre()), "cache")                                   # 128^3 is the smallest quotable size
    @test levels(pre(nx = 64, ny = 64, nz = 64))["cache"] == "warn"
    # a busy GPU: the job would queue
    @test levels(pre(gpu_lock = "held"))["queue"] == "warn"
    @test !haskey(levels(pre(gpu_lock = "held", backend = "cpu")), "queue") && !haskey(levels(pre(gpu_lock = "free")), "queue")
    # precision
    @test levels(pre(prec = "fp32"))["fp32"] == "info"
    @test levels(pre(prec = "fp32", steps = 2_000_000, nx = 16, ny = 16, nz = 16))["fp32"] == "error"
    @test levels(pre(variant = 1))["variant"] == "info"
    # timing
    @test levels(pre(steps = 8))["timing"] == "error"
    @test levels(pre(steps = 32, nx = 32, ny = 32, nz = 32))["timing"] == "warn"
    @test levels(pre(validate = false))["validate"] == "warn"
    @test levels(pre(nx = 256, ny = 256, nz = 256, steps = 20000))["timeout"] == "error"
    # plane-wave mode
    @test levels(pre(mode = "wave", nx = 64, ny = 8, nz = 8, periods = 40))["wave_periods"] == "error"
    @test levels(pre(mode = "wave", nx = 256, ny = 128, nz = 128))["wave_io"] == "error"
    pw = pre(mode = "wave", nx = 64, ny = 8, nz = 8, periods = 4, steps = 200)
    @test pw["verdict"] != "blocked" && pw["derived"]["ppw"] == 16
    # every check has a text, every fix names configuration keys
    for kw in ((;), (S = 0.9,), (mode = "wave",), (mode = "verify",), (prec = "fp32", variant = 1))
        for c in pre(; kw...)["checks"]
            @test c["level"] in ("error", "warn", "ok", "info") && !isempty(c["title"]) && length(c["detail"]) > 20
            c["fix"] === nothing || @test all(k -> haskey(YEE_DEFAULT, k), keys(c["fix"]))
        end
    end
end

@testset "configuration is validated" begin
    @test status_of(() -> POST("/api/yee3d/preflight", Dict("cfg" => Dict("mode" => "fly")))) == 400
    @test status_of(() -> POST("/api/yee3d/preflight", Dict("cfg" => Dict("nx" => 0)))) == 400
    @test status_of(() -> POST("/api/yee3d/preflight", Dict("cfg" => Dict("S" => -1)))) == 400
    @test POST("/api/yee3d/preflight", Dict())["cfg"]["nx"] == 128
    @test POST("/api/yee3d/preflight", Dict("cfg" => Dict("nx" => "64")))["cfg"]["nx"] == 64
end

@testset "a blocked run is refused by the server, not only by the page" begin
    # node "local" cannot run this solver, so even a broken refusal starts nothing; the message tells the two apart
    msg(cfg) = try POST("/api/yee3d/start", Dict("cfg" => merge(cfg, Dict("node" => "local")))); "started" catch e; e isa ApiError ? e.msg : rethrow() end
    @test occursin("preflight", msg(Dict("S" => 0.9))) && occursin("Unstable", msg(Dict("S" => 0.9)))
    @test occursin("preflight", msg(Dict("build" => "main-19dec")))
    @test occursin("not on local", msg(Dict()))                           # a sound run passes the preflight and reaches the job system
    pf = yee_preflight(ycfg(S = 0.9); rows = Dict{String,Any}[])
    @test occursin("1 error", yee_refusal(pf))
    @test yee_refusal(yee_preflight(ycfg(); rows = Dict{String,Any}[])) === nothing
end

@testset "defaults and job parameters" begin
    D = GET("/api/yee3d/defaults")
    @test any(b -> b["id"] == D["default_build"] && b["status"] == "validated", D["builds"])
    @test any(b -> b["status"] == "bad", D["builds"]) && all(b -> !isempty(b["evidence"]), D["builds"])
    @test [m["id"] for m in D["modes"]] == ["verify", "wave", "run"]
    sv = GET("/api/solvers")["solvers"]
    @test any(s -> s["name"] == "nesl_yee3d" && s["gpu"], sv) && any(s -> s["name"] == "nesl_yee3d_cpu" && !s["gpu"], sv)
    if isdir(NESL_ROOT)
        @test all(s -> s["present"], D["sources"])
        p = yee_job_params(ycfg(), yee_facts())
        @test p["nesl_home"] == "/scratch1/skoranne/fdtdopt_builds/r4"
        @test Set(keys(p["sources"])) == Set(YEE_SOURCES) && occursin("yee_run", p["sources"]["src/yee3d.nesl"])
        @test p["mode"] == "run" && p["validate"] == true
    end
end

@testset "plane-wave test on the reference kernel (route)" begin
    r = POST("/api/yee3d/wave_local", Dict("cfg" => Dict("mode" => "wave", "nx" => 64, "ny" => 4, "nz" => 4, "periods" => 4, "steps" => 200, "eps" => 2.25)))
    @test r["points_per_wavelength"] == 16
    @test r["vp_error_measured"] ≈ r["vp_error_yee"] atol = 1e-10
    @test r["vp_error_yee"] ≈ yee_vp_error(16.0, 0.5, 1.5)
    @test -0.01 < r["vp_error_yee"] < 0 && r["phase_lag_rad"] > 0
    @test length(r["ey"]) == 64 == length(r["ey_exact"]) && abs(r["energy_drift"]) < 1e-9
    @test status_of(() -> POST("/api/yee3d/wave_local", Dict("cfg" => Dict("nx" => 512, "ny" => 512, "nz" => 512, "steps" => 100)))) == 400
    @test status_of(() -> POST("/api/yee3d/wave_local", Dict("cfg" => Dict("nx" => 32, "ny" => 4, "nz" => 4, "steps" => 10, "S" => 1.2, "eps" => 1.0)))) == 400
    @test status_of(() -> POST("/api/yee3d/wave_local", Dict("cfg" => Dict("nx" => 32, "ny" => 4, "nz" => 4, "steps" => 10, "periods" => 20)))) == 400
end

@testset "measured rates" begin
    rows = [Dict{String,Any}("runtime" => "cpp_gpu_x", "prec" => "fp64", "variant" => "0", "medium" => "vacuum", "cells" => c, "rate_gcs" => r,
                             "valid" => v, "nx" => 1, "ny" => 1, "nz" => c) for (c, r, v) in ((64^3, 1.7, true), (128^3, 0.64, true), (256^3, 9.9, false))]
    f = yee_facts()
    @test yee_rate(rows, "gpu", "fp64", 0, "vacuum", 100^3, f)[1] == 0.64          # nearest valid row, never an invalid one
    @test yee_rate(rows, "gpu", "fp64", 0, "vacuum", 300^3, f)[1] == 0.64
    @test yee_rate(rows, "cpu", "fp64", 0, "vacuum", 64^3, f)[1] == f["rates_fallback_gcs"]["cpu"]
    @test yee_label("cpp_gpu_r2") == "NESL/VCODE (GPU)" && yee_label("khronos_gpu") == "Khronos.jl (GPU)" && yee_label("zzz") == "zzz"
    # a row counts only when its wall-clock rate agrees with the program timer (another job on the GPU stretches a run)
    dir = mktempdir()
    write(joinpath(dir, "yee3d_bench_t.csv"), "h\ncpp_gpu_t,fp64,0,vacuum,8,8,8,64,512,0,0,1,1000,1e-15,ok,980\n" *
          "cpp_gpu_t,fp64,0,eps,8,8,8,64,512,0,0,1,1206,1e-15,ok,720\ncpp_gpu_t,fp64,1,eps,8,8,8,64,512,0,0,1,500,1e-15,ok,700\n" *
          "cpp_gpu_t,fp32,0,eps,8,8,8,64,512,0,0,1,900,0.5,WRONG,900\nkhronos_gpu,fp32,-,eps,8,8,8,64,512,0,0,1,2000,0,ok,-\n")
    rr = yee_bench_rows(dir)
    @test [r["valid"] for r in rr] == [true, false, false, false, true]
    @test [r["noisy"] for r in rr] == [false, true, true, false, false]
    @test rr[1]["timer_gcs"] ≈ 0.98 && rr[5]["timer_gcs"] === nothing
    b = GET("/api/yee3d/bench")
    @test b["parity_gcs"][1] ≈ 61.6 / 7.7 * 0.273 && b["parity_gcs"][2] ≈ 29.4 / 3.35 * 0.273
    if isdir(joinpath(NESL_ROOT, "results"))
        @test !isempty(b["rows"]) && all(r -> r["rate_gcs"] > 0 && r["cells"] == r["nx"] * r["ny"] * r["nz"], b["rows"])
        @test any(r -> r["label"] == "NESL/VCODE (GPU)" && r["valid"], b["rows"])
    end
end

if tier_on(:remote)
    function yee_wait(id; timeout = 1500)
        t = time()
        while time() - t < timeout
            r = GET("/api/job"; id = id)
            r["status"]["state"] in ("done", "failed", "cancelled", "interrupted") && return r
            sleep(2)
        end
        error("job $(id) did not finish in $(timeout) s")
    end
    @testset "verify and plane-wave jobs on spark (NESL/VCODE, CPU backend)" begin
        for (cfg, key) in ((Dict("mode" => "verify", "backend" => "cpu"), "failed"),
                           (Dict("mode" => "wave", "backend" => "cpu", "nx" => 40, "ny" => 6, "nz" => 6, "periods" => 2, "steps" => 50), "max_abs_err"))
            r = POST("/api/yee3d/start", Dict("cfg" => cfg))
            res = yee_wait(r["job"]["id"])
            @test res["status"]["state"] == "done"
            @test res["result"]["metrics"][key] < 1e-9
        end
    end
end
