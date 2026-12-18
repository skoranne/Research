# Self-test solver: exercises the job pipeline (spawn, job.json, result.json, log, status) without physics.
#   julia --project=julia/MetaFD gui/jobs/run_selftest.jl job.json result.json
# params: {"sleep_s": 0, "fail": false}. Metrics: lambda_um echoed from the structure, R = 0.25, T = 0.75.
include(joinpath(@__DIR__, "lib", "solver_common.jl"))
t0 = time()
job, out = load_job()
R = new_result(job)
s = get(job, "structure", Dict{String,Any}())
λ = Float64(get(get(s, "source", Dict{String,Any}()), "lambda_um", 1.55))
sleep(Float64(param(job, "sleep_s", 0.0)))
param(job, "fail", false) == true && error("selftest asked to fail")
println("selftest: λ = ", λ)
R["metrics"]["lambda_um"] = λ; R["metrics"]["R"] = 0.25; R["metrics"]["T"] = 0.75
R["spectra"] = Dict("x" => collect(range(λ - 0.01, λ + 0.01; length = 5)), "xlabel" => "λ (µm)",
                    "series" => Dict("R" => fill(0.25, 5), "T" => fill(0.75, 5)))
note!(R, "selftest runner: no physics")
finish!(R, out, t0)
