# DOE & optimisation (server/doe.jl): sampling designs, optimisers on known functions, Pareto front, a small real study,
# the evaluator against results/ln_design, and invalid / expensive requests.
using Random, Statistics

doe_default() = JSON.parse(JSON.json(DEFAULT_STRUCTURE))

@testset "designs: LHS stratifies, Halton fills, grid and OFAT counts" begin
    for (n, d) in ((10, 3), (37, 5))
        U = design_points("lhs", d, n, fill(3, d); rng = MersenneTwister(3))
        @test length(U) == n && all(u -> all(0 .<= u .< 1), U)
        for k in 1:d                     # exactly one point per stratum [i/n, (i+1)/n) in every coordinate
            @test sort([floor(Int, u[k] * n) for u in U]) == collect(0:n-1)
        end
    end
    H = design_points("halton", 2, 64, [3, 3])
    @test length(unique(H)) == 64 && all(u -> all(0 .< u .< 1), H)
    @test all(abs(mean(getindex.(H, k)) - 0.5) < 0.03 for k in 1:2)          # low discrepancy: mean close to 1/2
    G = design_points("grid", 3, 0, [2, 3, 4])
    @test length(G) == 24 && length(unique(G)) == 24 && all(u -> all(0 .<= u .<= 1), G)
    O = design_points("ofat", 3, 0, [3, 5, 2])
    @test length(O) == 1 + 2 + 4 + 2 && O[1] == fill(0.5, 3)
    @test all(count(!=(0.5), u) <= 1 for u in O)                          # one factor at a time
    @test status_of(() -> design_points("sobol42", 2, 4, [2, 2])) == 400
end

@testset "optimisers find the optimum of a known quadratic" begin
    a = [0.3, 0.72, 0.55]
    q(u) = -sum(abs2, u .- a)
    F(us) = [q(u) for u in us]
    x, fx = nelder_mead_max(F, 3; iters = 200, tol = 1e-6)
    @test maximum(abs.(x .- a)) < 1e-3 && fx > -1e-6
    x2, f2 = es_max(F, 3; iters = 150, λo = 8)
    @test maximum(abs.(x2 .- a)) < 1e-2
    # optimum on the boundary of the cube (clamping)
    b = [1.0, 0.0]
    x3, _ = nelder_mead_max(us -> [-sum(abs2, u .- [1.3, -0.4]) for u in us], 2; iters = 200, tol = 1e-7)
    @test maximum(abs.(x3 .- b)) < 1e-3
end

@testset "Pareto front is exactly the non-dominated set" begin
    rng = MersenneTwister(11)
    rows = [Dict{String,Any}("eta" => rand(rng), "fwhm_nm" => rand(rng)) for _ in 1:200]
    push!(rows, Dict{String,Any}("eta" => NaN, "fwhm_nm" => 2.0), Dict{String,Any}("eta" => 0.5))   # skipped rows
    pf = pareto_front(rows, "eta", "fwhm_nm")
    dom(a, b) = a["eta"] >= b["eta"] && a["fwhm_nm"] >= b["fwhm_nm"] && (a["eta"] > b["eta"] || a["fwhm_nm"] > b["fwhm_nm"])
    valid = [i for i in 1:200]
    for i in valid
        dominated = any(j -> j != i && dom(rows[j], rows[i]), valid)
        @test (i in pf) == !dominated
    end
    @test !(201 in pf) && !(202 in pf)
    # a front of a monotone trade-off is everything
    tr = [Dict{String,Any}("eta" => k, "fwhm_nm" => 10 - k) for k in 1.0:9.0]
    @test pareto_front(tr, "eta", "fwhm_nm") == collect(1:9)
end

@testset "score: log objective, sense, soft λ constraint" begin
    o = Dict("key" => "eta", "sense" => "max")
    @test score(Dict("eta" => 1e-10), o) ≈ -10
    @test score(Dict("eta" => 1e-10), Dict("key" => "eta", "sense" => "min")) ≈ 10
    @test score(Dict("error" => "x"), o) == -Inf
    oc = Dict("key" => "eta", "sense" => "max", "tol_nm" => 1.0)
    @test score(Dict("eta" => 1e-10, "lam_err_nm" => 0.5), oc) ≈ -10
    @test score(Dict("eta" => 1e-10, "lam_err_nm" => 3.0), oc) ≈ -14
    @test k_pair(1.55) ≈ 5.1939e15 rtol = 1e-4                            # results/ln_design/joint.txt
end

@testset "small real study (LHS, fixed λ) end to end" begin
    s = doe_default()
    st = POST("/api/doe/start", Dict("structure" => s, "params" => [Dict("name" => "alpha", "lo" => 0.1, "hi" => 0.3), Dict("name" => "fill", "lo" => 0.6, "hi" => 0.8)],
                                     "design" => "lhs", "n" => 6, "evaluator" => Dict("mode" => "fixed"), "objective" => Dict("key" => "eta", "sense" => "max")))
    id = st["id"]
    r = nothing
    t_end = time() + 1200          # 6 RCWA points; ~35 s each on a loaded machine, so allow 20 min, not 2
    while true
        r = GET("/api/doe/status"; id = id)
        (r["state"] == "running" && time() < t_end) || break
        sleep(1.0)
    end
    (r["state"] == "done" && r["done"] == 6 && length(r["rows"]) == 6) || @info "DOE study not as expected" state = r["state"] done = get(r, "done", nothing) nrows = length(r["rows"]) total = get(r, "total", nothing) error = get(r, "error", nothing) rows = r["rows"]
    @test r["state"] == "done" && r["done"] == 6 && length(r["rows"]) == 6
    @test all(x -> !haskey(x, "error") && x["eta"] > 0 && 0 <= x["R"] <= 1, r["rows"])
    @test all(x -> 0.1 <= x["alpha"] <= 0.3 && 0.6 <= x["fill"] <= 0.8, r["rows"])
    @test r["best"]["eta"] == maximum(x["eta"] for x in r["rows"])
    bs = r["best_structure"]
    @test bs["pattern"]["alpha"] ≈ r["best"]["alpha"] && bs["pattern"]["fill"] ≈ r["best"]["fill"]
    @test !isempty(r["pareto"])
    # an evaluation of the default structure reproduces wave/compute (same evaluator)
    e = evaluate_design(doe_default(), Dict("mode" => "fixed"))
    @test abs(e["eta"] / 1.104e-10 - 1) < 0.01
    # incremental polling
    @test isempty(GET("/api/doe/status"; id = id, since = 6)["rows"])
end

@testset "DOE routes: invalid or expensive requests are 4xx and start nothing" begin
    s = doe_default()
    n0 = length(DOE_RUNS)
    start(b) = status_of(() -> POST("/api/doe/start", b))
    p1 = [Dict("name" => "alpha", "lo" => 0.1, "hi" => 0.2)]
    @test start(Dict()) == 400
    @test start(Dict("params" => p1)) == 400                                       # no structure
    @test start(Dict("structure" => s)) == 400                                     # no parameters
    @test start(Dict("structure" => s, "params" => [Dict("name" => "rm -rf", "lo" => 0, "hi" => 1)])) == 400
    @test start(Dict("structure" => s, "params" => [Dict("name" => "thickness", "lo" => -0.1, "hi" => 0.3)])) == 400
    @test start(Dict("structure" => s, "params" => [Dict("name" => "period", "lo" => 0.0, "hi" => 1.0)])) == 400
    @test start(Dict("structure" => s, "params" => [Dict("name" => "alpha", "lo" => 0.3, "hi" => 0.1)])) == 400
    @test start(Dict("structure" => s, "params" => [Dict("name" => "w", "lo" => 0.3, "hi" => 0.5)])) == 400    # not a pillar structure
    @test start(Dict("structure" => s, "params" => [Dict("name" => "alpha", "lo" => 0.1, "hi" => 0.3, "levels" => 30), Dict("name" => "fill", "lo" => 0.6, "hi" => 0.8, "levels" => 30)], "design" => "grid")) == 400
    @test start(Dict("structure" => s, "params" => p1, "design" => "quantum_annealing")) == 400
    @test start(Dict("structure" => s, "params" => p1, "evaluator" => Dict("mode" => "psychic"))) == 400
    @test start(Dict("structure" => s, "params" => p1, "objective" => Dict("key" => "vibes"))) == 400
    @test length(DOE_RUNS) == n0
    @test status_of(() -> GET("/api/doe/status"; id = "nope")) == 404
    @test status_of(() -> POST("/api/doe/cancel", Dict())) == 404
    DOE_VALID[] === nothing && @test status_of(() -> GET("/api/doe/validate")) == 409      # never runs 30 s implicitly
end

if tier_on(:full)
    @testset "full: evaluator validation vs results/ln_design" begin
        v = GET("/api/doe/validate"; run = "1")
        byc = Dict(r["case"] => r for r in v["rows"])
        for r in v["rows"]
            tol = occursin("Q", r["case"]) ? 0.08 : 0.01
            @test abs(r["ratio"] - 1) < tol
        end
    end
    @testset "full: tuned evaluator puts the resonance at the target" begin
        s = doe_default(); s["pattern"]["period_um"] = [0.93, 0.93]
        e = evaluate_design(s, Dict("mode" => "tuned", "window_nm" => 15))
        @test abs(e["lam_res_um"] - 1.55) < 2e-4
        @test abs(e["period_tuned"] - 0.91659) < 2e-3
    end
end
