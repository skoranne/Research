# Solvers & compare (gui/server/solvers.jl, gui/jobs/run_*.{jl,py}, gui/jobs/lib/solver_common.{jl,py}).
#   fast   : registry ↔ runner files, runner syntax + every declared parameter is read, MiniJSON ↔ JSON.jl round trip,
#            structure -> solver geometry (Julia StructureRCWA and the Python mirror used by FMMAX / MEEP / Palace).
#   full   : real local jobs through POST /api/jobs: 0.3 µm LN film η/I (tmm, metafd_nl1d, rcwa_jl), the default dimer
#            (rcwa_jl, golden), a grouped comparison, negative tests (unsupported structure, runner crash).
#   remote : spark jobs: fmmax vs rcwa_jl, metafd_fdtd3d vs its RCWA twin, meep, palace, nesl_vcode.
# Tolerances are the measured agreement (2026-12-17 validation runs) with head-room; each has a comment saying where it
# comes from.
using Random

const SV_IDS = ["rcwa_jl", "rcwa_gpu", "fmmax", "meep", "palace", "metafd_fdtd3d", "metafd_nl1d", "metafd_lens2d", "tmm", "nesl_vcode"]
const JOBS_LIB = joinpath(GUI_ROOT, "jobs", "lib")

"0.3 µm unpatterned LN film on SiO2 (y-pol, λ = 1.55 µm): the cross-solver reference structure."
function film_structure()
    s = deepcopy(DEFAULT_STRUCTURE)
    s["name"] = "film 0.3"
    s["layers"] = [Dict{String,Any}("name" => "LN film", "material" => "LiNbO3", "thickness_um" => 0.3, "patterned" => false, "nonlinear" => true)]
    s["pattern"]["type"] = "none"
    delete!(s, "loss_Q")
    s
end
"Suspended twin grating of scripts/81 (w2c = 10): dimer, Λ = 0.95928, f = 0.7, α = 1 - 10/14, t = etch = 13Λ/40, air both sides."
function twin_structure()
    s = deepcopy(DEFAULT_STRUCTURE)
    Λ = 0.95928
    s["name"] = "suspended twin w2c=10"
    s["substrate"] = "air"; s["superstrate"] = "air"
    s["layers"] = [Dict{String,Any}("name" => "LN", "material" => "LiNbO3", "thickness_um" => 13Λ / 40, "patterned" => true, "nonlinear" => true)]
    p = s["pattern"]; p["type"] = "dimer_grating"; p["period_um"] = [Λ, Λ]; p["fill"] = 0.7; p["alpha"] = 1 - 10 / 14; p["etch_um"] = 13Λ / 40
    delete!(s, "loss_Q")
    s
end

function sv_wait(id; timeout = 900)
    t = time()
    while time() - t < timeout
        r = GET("/api/job"; id = id)
        r["status"]["state"] in ("done", "failed", "cancelled", "interrupted") && return r
        sleep(1.0)
    end
    error("job $(id) did not finish in $(timeout) s")
end
"Start runs [(solver, node, params)] on one structure as a group; wait; Dict solver => /api/job answer."
function sv_run(structure, runs; timeout = 900)
    r = POST("/api/jobs", Dict("structure" => structure,
                               "runs" => [Dict("solver" => s, "node" => n, "params" => p) for (s, n, p) in runs]))
    out = Dict{String,Any}()
    for j in r["jobs"]
        res = sv_wait(j["id"]; timeout = timeout)
        res["status"]["state"] == "done" || @info "job $(j["solver"]) $(res["status"]["state"])" log = last(res["log"], 3000)
        out[j["solver"]] = res
    end
    out, r["group"]
end
metric(res, k) = res["result"]["metrics"][k]
"linear interpolation of (xs, ys) at x (xs ascending)"
function SVLinInterp(xs, ys, x)
    i = clamp(searchsortedlast(xs, x), 1, length(xs) - 1)
    ys[i] + (ys[i + 1] - ys[i]) * (x - xs[i]) / (xs[i + 1] - xs[i])
end
const SV_RESULTS = Dict{String,Any}()       # results shared between the full and remote tiers
# ---- measured remote tolerances (spark validation runs, 2026-12-17)
const FDTD_TWIN_RTOL = 0.01      # fdtd3d twin w2c=10: measured -0.05 % vs scripts/81, -0.16 % vs RCWA
const FDTD_LOWQ_RTOL = 0.20      # fdtd3d α = 0.6 twin at fixed λ: measured -15 % vs RCWA of the same node-aligned twin
const FDTD_RT_ATOL = 0.01        # lossless twin: measured R + T = 1.0015
const NESL_ETA_RTOL = 0.01       # nesl_vcode pulsed η: measured 4.6432e-16 vs 4.6249e-16 (+0.40 %)
const PALACE_R_ATOL = 2e-3       # palace film R spectrum vs tmm: measured max 5e-4 (ε frozen at λ0 in the FEM)

# ================================================================== fast tier
@testset "registry: the ten solvers, runner files, nodes, params" begin
    for id in SV_IDS
        @test haskey(SOLVERS, id)
        haskey(SOLVERS, id) || continue
        s = SOLVERS[id]
        f = joinpath(GUI_ROOT, "jobs", s["script"])
        @test isfile(f)
        @test !isempty(s["nodes"]) && all(n -> n in ("local", "spark"), s["nodes"])
        @test haskey(s, "params") && haskey(s, "applies")
        for p in s["params"]
            @test p["type"] in ("int", "num", "bool", "select")
        end
    end
    # GPU solvers declare gpu = true so 01_jobs.jl wraps them in flock + guard.sh + timeout on spark
    @test SOLVERS["rcwa_gpu"]["gpu"] && SOLVERS["metafd_fdtd3d"]["gpu"] && SOLVERS["metafd_lens2d"]["gpu"]
    @test SOLVERS["fmmax"]["python"] == "fmmax"           # spark's ~/venvs/fmmax interpreter via compute.json
end

@testset "runners parse, and read every declared parameter" begin
    for id in SV_IDS
        haskey(SOLVERS, id) || continue
        s = SOLVERS[id]; f = joinpath(GUI_ROOT, "jobs", s["script"]); src = read(f, String)
        if endswith(f, ".jl")
            ex = Meta.parseall(src; filename = f)
            bad = [a for a in ex.args if a isa Expr && a.head in (:error, :incomplete)]
            @test isempty(bad)
            @test occursin("load_job()", src) && occursin("run_job(", src)
        else
            code = "import ast,sys; ast.parse(open(sys.argv[1]).read(), sys.argv[1])"
            @test success(`python3 -c $(code) $(f)`)
            @test occursin("run_job(", src)
        end
        for p in s["params"]
            k = p["k"]
            # λ-grid parameters are read through lambda_grid() (solver_common.py) in the Python runners
            ok = occursin("\"$(k)\"", src) || (k in ("lambda_min", "lambda_max", "points") && occursin("lambda_grid(", src))
            ok || @info "$(id): parameter $(k) is declared but never read by $(s["script"])"
            @test ok
        end
    end
    pyc = "import ast,sys; [ast.parse(open(f).read(), f) for f in sys.argv[1:]]"
    @test success(`python3 -c $(pyc) $(joinpath(JOBS_LIB, "solver_common.py"))`)
end

# MiniJSON lives in jobs/lib/solver_common.jl because the MetaFD project (where runners run) has no JSON package
module SVCommon
include(joinpath(@__DIR__, "..", "jobs", "lib", "solver_common.jl"))
end

function rand_json(rng, depth)
    r = rand(rng)
    if depth <= 0 || r < 0.35
        k = rand(rng, 1:8)
        k == 1 && return nothing
        k == 2 && return rand(rng, Bool)
        k == 3 && return rand(rng, -10^12:10^12)
        k == 4 && return randn(rng) * 10.0^rand(rng, -300:300)
        k == 5 && return rand(rng, [NaN, Inf, -Inf, 0.0, -0.0, 5e-324, 1.7976931348623157e308])
        k == 6 && return String(rand(rng, ['a', 'Z', '"', '\\', '/', '\n', '\t', '\b', '\f', '\r', '\u01', '\u1f', 'λ', 'µ', 'η', '≈', '😀', ' '], rand(rng, 0:12)))
        return join(rand(rng, 'a':'z', rand(rng, 1:6)))
    elseif r < 0.7
        return Any[rand_json(rng, depth - 1) for _ in 1:rand(rng, 0:4)]
    else
        return Dict{String,Any}(String(rand(rng, ['k', 'é', '"', '\\', 'λ', '\n', '1'], rand(rng, 1:5))) => rand_json(rng, depth - 1) for _ in 1:rand(rng, 0:4))
    end
end
"JSON.jl after the server's sanitising (NaN/Inf -> null) is the reference."
_norm(x) = x isa AbstractFloat ? (isfinite(x) ? x : nothing) : x isa AbstractDict ? Dict(k => _norm(v) for (k, v) in x) :
           x isa AbstractVector ? Any[_norm(v) for v in x] : x
_eq(a, b) = a isa AbstractDict ? (b isa AbstractDict && keys(a) == keys(b) && all(_eq(a[k], b[k]) for k in keys(a))) :
            a isa AbstractVector ? (b isa AbstractVector && length(a) == length(b) && all(_eq(x, y) for (x, y) in zip(a, b))) :
            a isa Number && b isa Number ? (a == b && signbit(a) == signbit(b) || (a == b == 0)) : isequal(a, b)

@testset "MiniJSON round trip == JSON.jl (fixed seed, 200 documents)" begin
    rng = MersenneTwister(20261217)
    nbad = 0
    for i in 1:200
        x = rand_json(rng, rand(rng, 1:4))         # ≤ 4^4 nodes: keeps the fast tier fast
        ref = _norm(x)
        s_mini = SVCommon.MiniJSON.json_string(x)
        a = SVCommon.MiniJSON.parse_json(s_mini)          # MiniJSON -> MiniJSON
        b = JSON.parse(s_mini)                              # MiniJSON writer -> JSON.jl reader
        c = SVCommon.MiniJSON.parse_json(JSON.json(ref))   # JSON.jl writer -> MiniJSON reader
        ok = _eq(a, ref) && _eq(b, ref) && _eq(c, ref)
        ok || (nbad += 1; nbad <= 3 && @info "MiniJSON mismatch" x s_mini)
    end
    @test nbad == 0
    # deep nesting and the exact escapes the runners' notes use
    deep = foldl((acc, _) -> Any[Dict{String,Any}("a" => acc)], 1:200; init = Any[1.5])
    @test _eq(SVCommon.MiniJSON.parse_json(SVCommon.MiniJSON.json_string(deep)), deep)
    s = "η/I ≈ 1.1e-10 cm²/W \"quoted\" \\ back\nline\ttab \u01"
    @test SVCommon.MiniJSON.parse_json(SVCommon.MiniJSON.json_string(Dict("n" => s)))["n"] == s
    @test JSON.parse(SVCommon.MiniJSON.json_string(Dict("x" => NaN, "y" => [Inf, 1]))) == Dict("x" => nothing, "y" => Any[nothing, 1])
    @test SVCommon.MiniJSON.parse_json("[1e-3, -2E+2, 0.5, 7, \"\\u00b5\\ud83d\\ude00\"]") == Any[1e-3, -200.0, 0.5, 7, "µ😀"]
end

@testset "structure -> solver geometry (Julia StructureRCWA and its Python mirror)" begin
    SR = StructureRCWA
    d = deepcopy(DEFAULT_STRUCTURE)
    m = SR.rcwa_model(d; M = 0)
    p = d["pattern"]; Λ = Float64(p["period_um"][1]); t = Float64(d["layers"][1]["thickness_um"]); e = Float64(p["etch_um"])
    @test m.S.Lx ≈ Λ
    L1 = m.S.layers[1]
    @test L1.d ≈ e
    @test length(L1.blocks) == 2                                    # dimer: two bars per period
    w = [b.x2 - b.x1 for b in L1.blocks]
    # dimer_grating (StructureRCWA): bar widths f Λ / 2 and f (1 - α) Λ / 2, centred at Λ/4 and 3Λ/4
    f_, α_ = Float64(p["fill"]), Float64(p["alpha"])
    @test w ≈ [f_ * Λ / 2, f_ * (1 - α_) * Λ / 2] rtol = 1e-12
    @test [(b.x1 + b.x2) / 2 for b in L1.blocks] ≈ [Λ / 4, 3Λ / 4] rtol = 1e-12
    @test all(b -> 0 <= b.x1 < b.x2 <= Λ + 1e-12, L1.blocks)
    @test length(m.S.layers) == (t - e > 1e-9 ? 2 : 1)
    # LN y-pol: ε_yy of LN at 1.55 µm (Zelmon, extraordinary for an X-cut with c ∥ y) ≈ 4.569
    @test real(L1.blocks[1].mat(1.55)[2]) ≈ 4.5692 atol = 2e-3
    @test m.χ[2, 2, 2] ≈ 50.4                                      # 2 d33 (pm/V)
    # the film: unpatterned, one layer of 0.3 µm; tmm / nl1d / nesl accept it, the grating is rejected (negative tests)
    mf = SR.rcwa_model(film_structure(); M = 0)
    @test all(L -> isempty(L.blocks), mf.S.layers) && sum(L -> L.d, mf.S.layers) ≈ 0.3
    # Python mirror (FMMAX / MEEP / Palace): same layers, same bars, same ε at λ and λ/2
    py = """
import json, sys
sys.path.insert(0, sys.argv[1])
from solver_common import model
for f in sys.argv[2:]:
    s = json.load(open(f)); m = model(s)
    out = dict(Lx=m["Lx"], dim=m["dim"], lam=m["lam"], patterned=m["patterned"],
               layers=[dict(d=L["d"], rects=[[r[0], r[1]] for r in L["rects"]],
                            eps=[L["bg"](m["lam"])[c].real for c in range(3)],
                            eps2=[(L["rects"][0][4] if L["rects"] else L["bg"])(m["lam"] / 2)[c].real for c in range(3)]) for L in m["layers"]],
               sub=[m["sub"](m["lam"])[c].real for c in range(3)])
    print(json.dumps(out))
"""
    fs = String[]
    for (k, s) in enumerate((d, film_structure(), twin_structure()))
        f = tempname() * "_s$(k).json"; write(f, JSON.json(s)); push!(fs, f)
    end
    out = read(`python3 -c $(py) $(JOBS_LIB) $(fs)`, String)
    for (line, s) in zip(split(strip(out), '\n'), (d, film_structure(), twin_structure()))
        q = JSON.parse(line); mj = SR.rcwa_model(s; M = 0); λ = mj.λ
        @test q["Lx"] ≈ mj.S.Lx || !q["patterned"]
        @test length(q["layers"]) == length(mj.S.layers)
        for (Lp, Lj) in zip(q["layers"], mj.S.layers)
            @test Lp["d"] ≈ Lj.d
            @test length(Lp["rects"]) == length(Lj.blocks)
            for (r, b) in zip(Lp["rects"], Lj.blocks)
                @test r[1] ≈ b.x1 atol = 1e-12
                @test r[2] ≈ b.x2 atol = 1e-12
            end
            @test Lp["eps"] ≈ [real(x) for x in Lj.bg(λ)] rtol = 1e-9
            ej2 = isempty(Lj.blocks) ? Lj.bg(λ / 2) : Lj.blocks[1].mat(λ / 2)
            @test Lp["eps2"] ≈ [real(x) for x in ej2] rtol = 1e-9
        end
        @test q["sub"] ≈ [real(x) for x in mj.S.sub(λ)] rtol = 1e-9
    end
    # metafd_fdtd3d builds a grid-aligned twin: the same bar widths rounded to nodes of h = Λ / nx
    tw = twin_structure(); pt = tw["pattern"]; nx = 40
    n1 = round(Int, pt["fill"] * nx / 2); n2 = round(Int, pt["fill"] * (1 - pt["alpha"]) * nx / 2)
    @test (n1, n2) == (14, 10)                                       # scripts/81: bars 3:16 and 25:34 at nx = 40
    @test round(Int, pt["etch_um"] / (pt["period_um"][1] / nx)) == 13
end

# ================================================================== full tier: local jobs
if tier_on(:full)
    @testset "0.3 µm LN film: tmm, metafd_nl1d, rcwa_jl agree on η/I (and with 4.62e-16)" begin
        t0 = time()
        res, g = sv_run(film_structure(), [("tmm", "local", Dict()), ("metafd_nl1d", "local", Dict()),
                                           ("rcwa_jl", "local", Dict("points" => 11))]; timeout = 1200)
        @info "film jobs: $(round(time() - t0; digits = 1)) s"
        ηs = Dict{String,Float64}()
        for id in ("tmm", "metafd_nl1d", "rcwa_jl")
            @test res[id]["status"]["state"] == "done"
            res[id]["status"]["state"] == "done" || continue
            ηs[id] = metric(res[id], "eta_shg_cm2_W")
            SV_RESULTS["film_" * id] = res[id]["result"]
        end
        # measured: tmm 4.62486e-16, rcwa_jl 4.6249e-16, metafd_nl1d 4.62486e-16 (h = 5 nm): spread < 1e-4
        for (k, v) in ηs
            @test v ≈ 4.62e-16 rtol = 0.01
        end
        if length(ηs) == 3
            v = collect(values(ηs)); @test maximum(v) / minimum(v) - 1 < 0.01
            # top/bottom split: tmm and rcwa_jl are both exact (≤ 1e-4); FDTD top 1.537e-17 vs 1.539e-17 (0.15 %)
            @test metric(res["tmm"], "eta_shg_top_cm2_W") ≈ metric(res["rcwa_jl"], "eta_shg_top_cm2_W") rtol = 1e-3
            @test metric(res["metafd_nl1d"], "eta_shg_top_cm2_W") ≈ metric(res["tmm"], "eta_shg_top_cm2_W") rtol = 0.01
            # linear R: exact solvers to 1e-6, FDTD 0.11001 vs 0.10997 (4e-4 relative)
            @test metric(res["tmm"], "R") ≈ metric(res["rcwa_jl"], "R") rtol = 1e-5
            @test metric(res["metafd_nl1d"], "R") ≈ metric(res["tmm"], "R") rtol = 3e-3
            @test metric(res["tmm"], "R") + metric(res["tmm"], "T") ≈ 1 atol = 1e-9
        end
        # the compare view lines these up: same shared metric keys and the same spectrum key "R"
        shared = ["R", "T", "eta_shg_cm2_W", "eta_shg_top_cm2_W", "eta_shg_bottom_cm2_W"]
        @test !isempty(g)
        @test all(id -> all(k -> haskey(res[id]["result"]["metrics"], k), shared), keys(res))
        js = filter(j -> j["group"] == g, GET("/api/jobs")["jobs"])
        @test length(js) == 3
    end

    @testset "default dimer: rcwa_jl η/I and λ_res (golden)" begin
        t0 = time()
        res, _ = sv_run(deepcopy(DEFAULT_STRUCTURE), [("rcwa_jl", "local", Dict("points" => 21))]; timeout = 1200)
        r = res["rcwa_jl"]
        @test r["status"]["state"] == "done"
        if r["status"]["state"] == "done"
            SV_RESULTS["dimer_rcwa_jl"] = r["result"]
            M = r["result"]["metrics"]
            @info "dimer rcwa_jl: $(round(time() - t0; digits = 1)) s, η peak $(M["eta_shg_peak_cm2_W"]), λ_res $(M["lambda_res_um"])"
            # reference (design study, results/ln_design): η/I ≈ 1.104e-10 cm²/W at λ_res ≈ 1.550 µm; measured 1.1038e-10 / 1.55000
            @test M["eta_shg_peak_cm2_W"] ≈ 1.104e-10 rtol = 0.01
            @test M["lambda_res_um"] ≈ 1.550 atol = 5e-4
            # golden: refinement-grid dependent at the 1e-4 level -> rtol 2e-3 on η, 1e-5 on λ
            golden("solvers_dimer_rcwa_jl", Dict("eta_shg_peak_cm2_W" => M["eta_shg_peak_cm2_W"], "eta_shg_cm2_W" => M["eta_shg_cm2_W"]); rtol = 2e-3)
            golden("solvers_dimer_rcwa_jl_lambda", Dict("lambda_res_um" => M["lambda_res_um"]); rtol = 1e-5)
            @test M["R"] + M["T"] + M["A"] ≈ 1 atol = 1e-9
            sp = r["result"]["spectra"]
            @test length(sp["x"]) == length(sp["series"]["R"]) == length(sp["series"]["eta_shg_cm2_W"])
        end
    end

    @testset "negative: unsupported structure and runner crash fail cleanly" begin
        res, _ = sv_run(deepcopy(DEFAULT_STRUCTURE), [("tmm", "local", Dict()), ("metafd_lens2d", "local", Dict())]; timeout = 600)
        r = res["tmm"]
        @test r["status"]["state"] == "failed"
        @test r["result"] !== nothing && r["result"]["ok"] == false
        @test occursin("unpatterned stacks only", r["result"]["error"])
        @test any(w -> occursin("unpatterned", w), r["result"]["warnings"])
        @test occursin("unpatterned stacks only", r["log"])
        # lens runner on a grating: raises inside the runner -> failed, error in result and log
        r = res["metafd_lens2d"]
        @test r["status"]["state"] == "failed"
        @test occursin("metalens", r["log"])
        # unknown node / solver are 4xx at submission
        @test status_of(() -> POST("/api/jobs", Dict("structure" => DEFAULT_STRUCTURE, "runs" => [Dict("solver" => "tmm", "node" => "nowhere")]))) == 400
    end
end

# ================================================================== remote tier: spark
if tier_on(:remote)
    @testset "spark: fmmax vs rcwa_jl (default dimer, linear R/T)" begin
        res, _ = sv_run(deepcopy(DEFAULT_STRUCTURE), [("fmmax", "spark", Dict("points" => 21)), ("rcwa_jl", "spark", Dict("shg" => false, "points" => 21))]; timeout = 1500)
        @test res["fmmax"]["status"]["state"] == "done" && res["rcwa_jl"]["status"]["state"] == "done"
        if res["fmmax"]["status"]["state"] == "done" && res["rcwa_jl"]["status"]["state"] == "done"
            # measured (31 orders each, FMMAX auto grid 7200 with exact bar edges): R(λ0) 0.231867 vs 0.231847,
            # T 0.226344 vs 0.226362 (≈ 2e-5); spectra max |ΔR| 0.004, |ΔT| 0.009 next to the resonance (1.5525 µm)
            @test metric(res["fmmax"], "R") ≈ metric(res["rcwa_jl"], "R") atol = 1e-3
            @test metric(res["fmmax"], "T") ≈ metric(res["rcwa_jl"], "T") atol = 1e-3
            a = res["fmmax"]["result"]["spectra"]; b = res["rcwa_jl"]["result"]["spectra"]
            if a["x"] == b["x"]
                @test maximum(abs.(Float64.(a["series"]["R"]) .- Float64.(b["series"]["R"]))) < 0.02
            end
        end
    end

    @testset "spark: metafd_fdtd3d vs RCWA (suspended twin, w2c = 10, and a low-Q variant)" begin
        # (a) the validated case of scripts/81 at its FDTD resonance 1.55116 µm, Q = 479.4 (settle 7 τ): ~10 min on 16
        #     spark CPU threads (queued behind the GPU lock: metafd_fdtd3d is a GPU solver for the job system).
        #     Measured 7.5479e-11 vs scripts/81 FDTD 7.5513e-11 (-0.05 %) and RCWA 7.5597e-11 at its own λ_res 1.54990
        #     (-0.16 %); FDTD_TWIN_RTOL = 1 %.
        # (b) α = 0.6 (Q ≈ 45, 3 min): FDTD 4.837e-13 vs RCWA of the same node-aligned twin 5.684e-13 at λ = 1.439 µm
        #     (-15 %: the comparison is at a fixed λ on a low-Q line, not at each method's own peak); FF R + T = 1.0015.
        tl = twin_structure(); tl["pattern"]["alpha"] = 0.6
        res, _ = sv_run(twin_structure(), [("metafd_fdtd3d", "spark", Dict("lambda_um" => 1.55116, "Q" => 479.4, "frames" => 4, "cpu" => true))]; timeout = 5400)
        r = res["metafd_fdtd3d"]
        @test r["status"]["state"] == "done"
        if r["status"]["state"] == "done"
            M = r["result"]["metrics"]
            @test M["eta_shg_cm2_W"] ≈ 7.5513e-11 rtol = FDTD_TWIN_RTOL
            @test M["steady_state_ratio"] ≈ 1 atol = 0.01                 # measured 0.9998
            @test haskey(r["result"], "fields") && haskey(r["result"]["fields"], "Ey_sh")
        end
        res, _ = sv_run(tl, [("metafd_fdtd3d", "spark", Dict("lambda_um" => 1.439, "Q" => 45, "frames" => 4, "cpu" => true))]; timeout = 3600)
        r = res["metafd_fdtd3d"]
        @test r["status"]["state"] == "done"
        if r["status"]["state"] == "done"
            M = r["result"]["metrics"]
            @test M["eta_shg_cm2_W"] ≈ M["eta_rcwa_twin_cm2_W"] rtol = FDTD_LOWQ_RTOL
            @test M["R"] + M["T"] ≈ 1 atol = FDTD_RT_ATOL
        end
    end

    @testset "spark: meep film vs tmm" begin
        res, _ = sv_run(film_structure(), [("meep", "spark", Dict()), ("tmm", "spark", Dict())]; timeout = 900)
        @test res["meep"]["status"]["state"] == "done"
        if res["meep"]["status"]["state"] == "done" && res["tmm"]["status"]["state"] == "done"
            # measured (res 60): η 4.6246e-16 vs 4.62486e-16 (6e-5), top 1.554e-17 vs 1.539e-17 (1 %),
            # R 0.1123 vs 0.10997 (2.1 %, 18 px across the film), T 0.8877 vs 0.8900
            @test metric(res["meep"], "eta_shg_cm2_W") ≈ metric(res["tmm"], "eta_shg_cm2_W") rtol = 0.01
            @test metric(res["meep"], "eta_shg_top_cm2_W") ≈ metric(res["tmm"], "eta_shg_top_cm2_W") rtol = 0.03
            @test metric(res["meep"], "R") ≈ metric(res["tmm"], "R") rtol = 0.04
            @test metric(res["meep"], "T") ≈ metric(res["tmm"], "T") rtol = 0.01
        end
    end

    @testset "spark: palace (FEM, 10.0.0.102) vs tmm, linear R/T of the film" begin
        # Palace runs only when 10.0.0.102 has >= 60 GB free (its guarded.sh policy); the runner waits up to wait_min.
        # measured (order 2, h = 0.04 µm, 3 points 1.45/1.55/1.65 µm): R 0.071024 / 0.109971 / 0.147800 vs tmm
        # 0.070544 / 0.109967 / 0.148119 (Palace uses ε(λ0) at every frequency: 5e-4 off λ0, 4e-6 at λ0);
        # T = |S21|² R2/R1 = 0.8900 at λ0 vs 0.89003
        res, _ = sv_run(film_structure(), [("palace", "spark", Dict("points" => 3, "wait_min" => 45)), ("tmm", "spark", Dict("points" => 3))]; timeout = 4200)
        @test res["palace"]["status"]["state"] == "done"
        if res["palace"]["status"]["state"] == "done" && res["tmm"]["status"]["state"] == "done"
            @test metric(res["palace"], "R") ≈ metric(res["tmm"], "R") atol = 2e-4
            @test metric(res["palace"], "T") ≈ metric(res["tmm"], "T") atol = 2e-3
            a = res["palace"]["result"]["spectra"]; b = res["tmm"]["result"]["spectra"]
            Rt = [SVLinInterp(Float64.(b["x"]), Float64.(b["series"]["R"]), x) for x in Float64.(a["x"])]
            @test maximum(abs.(Float64.(a["series"]["R"]) .- Rt)) < PALACE_R_ATOL
        end
        # default dimer, 1.53:0.01:1.57 µm vs rcwa_jl (31 orders). Measured R: 0.11202 0.10311 0.22714 0.15052 0.14085 vs
        # 0.11236 0.10348 0.23185 0.15007 0.14059 -> |ΔR| <= 5e-4 off resonance, 4.7e-3 at λ0 (ε frozen at λ0 + mesh)
        lam = Dict("points" => 5, "lambda_min" => 1.53, "lambda_max" => 1.57)
        res, _ = sv_run(deepcopy(DEFAULT_STRUCTURE), [("palace", "spark", merge(lam, Dict("wait_min" => 45))),
                                                      ("rcwa_jl", "spark", merge(lam, Dict("shg" => false, "refine" => false)))]; timeout = 4200)
        if res["palace"]["status"]["state"] == "done" && res["rcwa_jl"]["status"]["state"] == "done"
            a = Float64.(res["palace"]["result"]["spectra"]["series"]["R"]); b = Float64.(res["rcwa_jl"]["result"]["spectra"]["series"]["R"])
            @test length(a) == length(b) == 5
            @test maximum(abs.(a[[1, 2, 4, 5]] .- b[[1, 2, 4, 5]])) < 2e-3
            @test abs(a[3] - b[3]) < 1e-2
        else
            @test false
        end
    end

    @testset "spark: nesl_vcode vs metafd_nl1d (film)" begin
        res, _ = sv_run(film_structure(), [("nesl_vcode", "spark", Dict("gpu" => false))]; timeout = 1500)
        r = res["nesl_vcode"]
        @test r["status"]["state"] == "done"
        if r["status"]["state"] == "done"
            M = r["result"]["metrics"]
            # VCODE (vx-cpp cpu) vs MetaFD NLMaxwell1D stepped on identical inputs: measured max|ΔE|/max|E| = 1.1e-13
            @test M["nesl_cpu_rel_err"] < 1e-10
            @test M["eta_shg_cm2_W"] ≈ 4.62e-16 rtol = NESL_ETA_RTOL
        end
    end
end
