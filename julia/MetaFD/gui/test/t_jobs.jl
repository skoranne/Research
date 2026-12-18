# Job system: spawn, result collection, failure, cancel, groups, listing; uses the physics-free selftest solver.
function wait_job(id; timeout = 240)
    t = time()
    while time() - t < timeout
        r = GET("/api/job"; id = id)
        r["status"]["state"] in ("done", "failed", "cancelled", "interrupted") && return r
        sleep(0.5)
    end
    error("job $(id) did not finish in $(timeout) s")
end

@testset "solver registry is well formed" begin
    sv = GET("/api/solvers")["solvers"]
    @test any(s -> s["name"] == "selftest", sv)
    for s in sv
        @test !isempty(s["label"]) && s["lang"] in ("julia", "python")
        @test !isempty(s["nodes"])
        if s["available"]
            @test isfile(joinpath(GUI_ROOT, "jobs", s["script"]))
        end
    end
end

@testset "selftest job end to end (local)" begin
    st = deepcopy(DEFAULT_STRUCTURE); st["source"]["lambda_um"] = 1.234
    r = POST("/api/jobs", Dict("solver" => "selftest", "node" => "local", "structure" => st))
    id = r["jobs"][1]["id"]
    res = wait_job(id)
    @test res["status"]["state"] == "done"
    @test res["result"]["ok"] == true
    @test res["result"]["metrics"]["lambda_um"] ≈ 1.234
    @test res["result"]["metrics"]["R"] + res["result"]["metrics"]["T"] ≈ 1
    @test occursin("selftest: λ = 1.234", res["log"])
    @test any(j -> j["id"] == id, GET("/api/jobs")["jobs"])
end

@testset "failing runner -> failed state, error captured" begin
    r = POST("/api/jobs", Dict("solver" => "selftest", "node" => "local", "structure" => DEFAULT_STRUCTURE, "params" => Dict("fail" => true)))
    res = wait_job(r["jobs"][1]["id"])
    @test res["status"]["state"] == "failed"
    @test occursin("selftest asked to fail", res["log"])
end

@testset "cancel a running job" begin
    r = POST("/api/jobs", Dict("solver" => "selftest", "node" => "local", "structure" => DEFAULT_STRUCTURE, "params" => Dict("sleep_s" => 120)))
    id = r["jobs"][1]["id"]
    sleep(1.0)
    @test POST("/api/job/cancel", Dict("id" => id))["state"] == "cancelled"
    res = wait_job(id; timeout = 30)
    @test res["status"]["state"] == "cancelled"
end

@testset "grouped runs share a group id" begin
    r = POST("/api/jobs", Dict("structure" => DEFAULT_STRUCTURE, "runs" => [Dict("solver" => "selftest", "node" => "local"),
                                                                       Dict("solver" => "selftest", "node" => "local", "label" => "second")]))
    @test length(r["jobs"]) == 2 && !isempty(r["group"])
    @test all(j -> j["group"] == r["group"], r["jobs"])
    foreach(j -> wait_job(j["id"]), r["jobs"])
end

@testset "bad job requests are 4xx" begin
    @test status_of(() -> POST("/api/jobs", Dict("solver" => "no-such-solver"))) == 400
    @test status_of(() -> POST("/api/jobs", Dict("solver" => "selftest", "node" => "no-such-node"))) == 400
    @test status_of(() -> GET("/api/job"; id = "../../etc")) == 400
    @test status_of(() -> GET("/api/job"; id = "20000101-000000-ffffff")) == 404
    @test status_of(() -> POST("/api/job/cancel", Dict("id" => "nope"))) == 404
end

if tier_on(:remote)
    @testset "selftest job on spark (ssh sync + result return)" begin
        r = POST("/api/jobs", Dict("solver" => "selftest", "node" => "spark", "structure" => DEFAULT_STRUCTURE))
        res = wait_job(r["jobs"][1]["id"]; timeout = 900)
        @test res["status"]["state"] == "done"
        @test res["result"]["host"] != gethostname()
    end
end
