# MetaFD Studio regression suite.
#
#   cd julia/MetaFD && julia -t auto --project=gui gui/test/runtests.jl            # fast tier
#   MS_TEST_TIER=full   julia -t auto --project=gui gui/test/runtests.jl           # + local solver jobs, HTTP, browser
#   MS_TEST_TIER=remote julia -t auto --project=gui gui/test/runtests.jl           # + spark GPU / MEEP / Palace / FMMAX
#   julia --project=gui gui/test/runtests.jl qc vacuum                              # only files t_qc*.jl, t_vacuum*.jl
#   MS_UPDATE_GOLDEN=1 ...                                                          # rewrite golden files (review the diff!)
#
# Every test file is test/t_<area>.jl. The server modules are loaded in-process (serve.jl without serving), so route
# handlers are called directly; HTTP and browser tests start a real server process.

using Test, Sockets
# jobs and saved structures of the tests go to a scratch directory, never into gui/runs
ENV["MS_RUNS_ROOT"] = get(ENV, "MS_TEST_RUNS", mktempdir(; cleanup = get(ENV, "MS_KEEP_RUNS", "") != "1"))
include(joinpath(@__DIR__, "..", "serve.jl"))      # defines ROUTES, handlers, physics modules; does not serve
include(joinpath(@__DIR__, "helpers.jl"))

@info "MetaFD Studio tests: tier $(TIER), $(Threads.nthreads()) threads, $(length(ROUTES)) routes" *
      (isempty(MODULE_ERRORS) ? "" : ", MODULE ERRORS: $(first.(MODULE_ERRORS))")

files = sort!(filter(f -> startswith(f, "t_") && endswith(f, ".jl"), readdir(@__DIR__)))
isempty(ARGS) || filter!(f -> any(a -> startswith(f, "t_" * a), ARGS), files)

t0 = time()
@testset "MetaFD Studio ($(TIER))" begin
    @testset "server modules load" begin
        @test isempty(MODULE_ERRORS)
    end
    for f in files
        t1 = time()
        @testset "$(f)" begin
            include(joinpath(@__DIR__, f))
        end
        @info "$(f): $(round(time() - t1; digits = 1)) s"
    end
end
@info "total $(round(time() - t0; digits = 1)) s"
