# RCWA timing on the GB10 (our solver), matched to the FMMAX timing runs (euv_bench/run_fmmax_timing.sh).
#   flock /tmp/metafd_gpu.lock scripts/guard.sh 25 timeout 1500 julia -t 16 --project=. scripts/60_rcwa_bench.jl GROUP [methods]
# GROUP: small | big | pupil (same cases/truncations/incidence sets as the FMMAX groups)
# methods (comma list): cpu (threads, eig) | cpu1d (1D block-triangular eig) | gpu_eig (cuSOLVER Xgeev) |
#                       gpu_dbl (eigen-free doubling, FP64-emulated ZGEMM) | hybrid (gpu_dbl task + CPU workers)
# Each (case, form, truncation, method): cold = first call in this process (incl. JIT), warm = min of 2 calls.
# The per-clip setup (Fourier tables, Toeplitz matrices, εz⁻¹, ε_t) is inside the timed region, as in FMMAX.
# Writes results/rcwa/timing_ours.csv (appends) and checks every result against the CPU eig solve.
using LinearAlgebra, Printf, CUDA
const SRC = joinpath(@__DIR__, "..", "src")
include(joinpath(SRC, "rcwa.jl")); include(joinpath(SRC, "rcwa_spec.jl")); include(joinpath(SRC, "rcwa_gpu.jl"))
using .RCWA, .RCWASpec, .RCWAGPU
const OUT = joinpath(@__DIR__, "..", "results", "rcwa"); mkpath(OUT)
const SPEC = load_spec(joinpath(@__DIR__, "..", "euv_bench", "spec.json"))
const ST = spec_stack(SPEC); const Ω = spec_omega(SPEC); const H = spec_h(SPEC)
const GROUP = isempty(ARGS) ? "small" : ARGS[1]
const METHODS = length(ARGS) >= 2 ? Symbol.(split(ARGS[2], ",")) : [:cpu, :gpu_dbl, :hybrid]
const GPU = CUDA.functional()
const NCPU = Threads.nthreads()

# FMMAX form -> our formulation (timing uses the formulation that matches FMMAX's discrete problem size;
# :li has the same cost as FMMAX's FFT/vector forms)
const GROUPS = Dict(
    "small" => [("ls64_13", ["M20", "M40", "M80"], "acc"), ("ls128_11", ["M20", "M40", "M80"], "acc"),
                ("pl128", ["R7", "R11"], "acc2d"), ("ch128", ["R7"], "acc2d")],
    "big"   => [("pl128", ["R15"], "acc2d"), ("clip400", ["R11", "R14"], "acc_clip")],
    "pupil" => [("ls64_13", ["M40"], "pupil32"), ("pl128", ["R7"], "pupil32")])

function run_method(m, cell, o, incs, case)
    L = RCWA.layer_matrices(cell, o; form = :li, coef = :analytic)
    if m === :cpu
        return solve_reflection_batch(L, o, cell, ST, H, Ω, incs)
    elseif m === :cpu1d
        return solve_reflection_batch(L, o, cell, ST, H, Ω, incs; fast1d = true)
    end
    G = GPULayer(L)
    if m === :gpu_eig
        return first(solve_batch_hybrid(L, G, o, cell, ST, H, Ω, incs; gpu_tasks = 1, gpu_method = :eig))
    elseif m === :gpu_dbl
        return first(solve_batch_hybrid(L, G, o, cell, ST, H, Ω, incs; gpu_tasks = 2, gpu_method = :doubling))
    elseif m === :hybrid
        return first(solve_batch_hybrid(L, G, o, cell, ST, H, Ω, incs; gpu_tasks = 2, cpu_workers = max(NCPU - 3, 1),
                                        gpu_method = :doubling, cpu_fast1d = cell.dim == 1))
    end
    error("method $m")
end

csvpath = joinpath(OUT, "timing_ours.csv")
newf = !isfile(csvpath)
csv = open(csvpath, "a")
newf && println(csv, "host,device,threads,case,form,trunc,num_terms,incset,nb,method,cold_s,warm_s,maxreldiff_vs_cpu")
host = gethostname(); devname = GPU ? CUDA.name(CUDA.device()) : "cpu"
BLAS.set_num_threads(1)
for (case, labs, incset) in GROUPS[GROUP], lab in labs
    cell = spec_cell(SPEC, case); o = spec_orders(cell, lab)
    names, incs = spec_incidences(SPEC, incset)
    ref = nothing
    for m in METHODS
        (m in (:gpu_eig, :gpu_dbl, :hybrid) && !GPU) && continue
        (m === :cpu1d && cell.dim != 1) && continue
        r = nothing
        cold = @elapsed (r = run_method(m, cell, o, incs, case))
        warm = minimum(@elapsed(run_method(m, cell, o, incs, case)) for _ in 1:2)
        ref === nothing && (ref = r)
        d = maximum(maximum(abs, a - b) / maximum(abs, b) for (a, b) in zip(r, ref))
        line = @sprintf("%s,%s,%d,%s,li,%s,%d,%s,%d,%s,%.4f,%.5f,%.2e", host, devname, NCPU, case, lab, length(o), incset,
                        length(incs), m, cold, warm, d)
        println(line); println(csv, line); flush(csv)
    end
end
close(csv)
