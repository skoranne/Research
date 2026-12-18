# Design of experiments + GPU pillar-library generation.
# Training set: Latin hypercube in (w, H); hold-out set: Sobol sequence (different design) in the
# same box.  Every geometry is simulated once with a broadband pulse -> 21 wavelengths each.
#   julia --project=. scripts/04_library_sweep.jl [res] [ntrain] [ntest]
using MetaFD, CUDA, KernelAbstractions, Printf, DelimitedFiles, QuasiMonteCarlo, Random
const OUT = joinpath(@__DIR__, "..", "results", "library"); mkpath(OUT)
res = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 120
ntrain = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 400
ntest = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 100
L = CellLayout(res = res)
lb = [0.04, 0.30]; ub = [0.27, 0.90]                # w (um), H (um); P = 0.3
Random.seed!(20261211)
Xtr = QuasiMonteCarlo.sample(ntrain, lb, ub, LatinHypercubeSample())
Xte = QuasiMonteCarlo.sample(ntest, lb, ub, SobolSample())
λs = collect(0.50:0.01:0.70); fs = 1 ./ λs
be = CUDA.functional() ? CUDABackend() : CPU()
open(joinpath(OUT, "library_res$(res).csv"), "w") do io
    println(io, "split,w,H,lambda,re,im")
    for (split, X) in (("train", Xtr), ("test", Xte))
        r = run_cells(be, Float32, L, X[1, :], X[2, :], fs; scheme = :compact4)
        @printf("%s: %d geometries x %d wavelengths, %d steps, %.1f Mcells, GPU %.1f s (%.0f Mcell-updates/s), tail %.1e\n",
                split, size(X, 2), length(λs), r.nsteps, r.cells / 1e6, r.elapsed, r.cells * r.nsteps / r.elapsed / 1e6, r.tail)
        for k in 1:size(X, 2), m in eachindex(λs)
            @printf(io, "%s,%.6f,%.6f,%.3f,%.8f,%.8f\n", split, X[1, k], X[2, k], λs[m], real(r.t[k, m]), imag(r.t[k, m]))
        end
    end
end
println("wrote ", joinpath(OUT, "library_res$(res).csv"))
