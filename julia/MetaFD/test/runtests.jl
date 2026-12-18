# MetaFD core regression suite: accuracy and functionality of the solvers in src/ (the GUI has its own suite in
# gui/test). See test/TESTING.md.
#
#   cd julia/MetaFD
#   julia -t auto --project=. test/runtests.jl                    # fast tier: every change
#   MF_TEST_TIER=full julia -t auto --project=. test/runtests.jl  # + convergence orders on finer grids
#   MF_TEST_TIER=gpu  julia -t auto --project=. test/runtests.jl  # + CUDA kernels (spark, under the GPU lock)
#   julia --project=. test/runtests.jl compact nl1d               # only t_compact*.jl, t_nl1d*.jl
#   MF_UPDATE_GOLDEN=1 julia --project=. test/runtests.jl rcwa    # rewrite golden values; review the diff!
ENV["GKSwstype"] = "100"
include(joinpath(@__DIR__, "helpers.jl"))
using MetaFD

files = sort!(filter(f -> startswith(f, "t_") && endswith(f, ".jl"), readdir(@__DIR__)))
isempty(ARGS) || filter!(f -> any(a -> startswith(f, "t_" * a), ARGS), files)
@info "MetaFD core tests: tier $(TIER), $(Threads.nthreads()) threads, files $(files)"

t0 = time()
@testset "MetaFD core ($(TIER))" begin
    for f in files
        t1 = time()
        @testset "$(f)" begin
            include(joinpath(@__DIR__, f))
        end
        @info @sprintf("%-28s %7.1f s", f, time() - t1)
    end
end
@info @sprintf("total %.1f s", time() - t0)
