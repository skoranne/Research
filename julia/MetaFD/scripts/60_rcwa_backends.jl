# Back-end comparison for the RCWA hot kernels (run on spark under the GPU lock):
#   flock /tmp/metafd_gpu.lock scripts/guard.sh 25 timeout 1500 julia -t 8 --project=. scripts/60_rcwa_backends.jl
# Julia side: KernelAbstractions/CUDA.jl Toeplitz assembly (K1) and stack admittance (K2), cuBLAS ZGEMM
# native vs FP64-emulated (K3).  Python/NESL sides are run separately and write euv_bench/timing/backend_*.csv
# (euv_bench/backends/bench_triton.py, bench_cutile.py, euv_bench/nesl/run_nesl_stack.jl); this script
# appends its rows to results/rcwa/backends_julia.csv and prints everything it finds into results/rcwa/backends.txt.
using LinearAlgebra, Printf, CUDA, KernelAbstractions
const SRC = joinpath(@__DIR__, "..", "src")
include(joinpath(SRC, "rcwa.jl")); include(joinpath(SRC, "rcwa_spec.jl")); include(joinpath(SRC, "rcwa_gpu.jl"))
using .RCWA, .RCWASpec, .RCWAGPU
const OUT = joinpath(@__DIR__, "..", "results", "rcwa"); mkpath(OUT)
const TIM = joinpath(@__DIR__, "..", "euv_bench", "timing")
spec = load_spec(joinpath(@__DIR__, "..", "euv_bench", "spec.json")); st = spec_stack(spec); ω = spec_omega(spec)
rows = String[]
rec(k, n, impl, t, err) = (l = @sprintf("%s,%d,%s,%.6g,%.2e", k, n, impl, t, err); println(l); push!(rows, l))
tmin(f; reps = 10) = (f(); CUDA.synchronize(); minimum(CUDA.@elapsed(f()) for _ in 1:reps))
# K1
for M in (15, 25)
    o = orders_rect(M); N = length(o); D = 2M
    T = randn(ComplexF64, 2D + 1, 2D + 1)
    ref = [T[o.G[i, 1] - o.G[j, 1] + D + 1, o.G[i, 2] - o.G[j, 2] + D + 1] for i in 1:N, j in 1:N]
    dT = CuArray(T); gm = CuArray(Int32.(o.G[:, 1])); gn = CuArray(Int32.(o.G[:, 2])); C = CuMatrix{ComplexF64}(undef, N, N)
    t = tmin(() -> toeplitz_dev!(C, dT, gm, gn))
    rec("toeplitz", N, "julia_ka_cuda", t, maximum(abs, Array(C) - ref))
    Ch = similar(ref); th = minimum(@elapsed(toeplitz_dev!(Ch, T, Int32.(o.G[:, 1]), Int32.(o.G[:, 2]))) for _ in 1:3)
    rec("toeplitz", N, "julia_ka_cpu$(Threads.nthreads())", th, maximum(abs, Ch - ref))
end
# K2
cell = spec_cell(spec, "pl128"); o = spec_orders(cell, "R15"); _, incs = spec_incidences(spec, "pupil32")
kr2 = [(inc.kx0 + 2π * o.G[i, 1] / cell.Lx)^2 + (inc.ky0 + 2π * o.G[i, 2] / cell.Ly)^2 for inc in incs for i in 1:length(o)]
ref = [stack_admittance_sp(st, ω, k) for k in kr2]
dk = CuArray(kr2); dYs = CUDA.zeros(ComplexF64, length(kr2)); dYp = similar(dYs)
t = tmin(() -> stack_admittance_dev!(dYs, dYp, dk, CuArray(st.eps), CuArray(st.d), st.eps_sub, ω))
rec("stack", length(kr2), "julia_ka_cuda", t, maximum(abs.(Array(dYs) .- first.(ref)) .+ abs.(Array(dYp) .- last.(ref))))
Ys = zeros(ComplexF64, length(kr2)); Yp = similar(Ys)
th = minimum(@elapsed(stack_admittance_dev!(Ys, Yp, kr2, st.eps, st.d, st.eps_sub, ω)) for _ in 1:3)
rec("stack", length(kr2), "julia_ka_cpu$(Threads.nthreads())", th, maximum(abs.(Ys .- first.(ref))))
# K3
for n in (1024, 2048, 4096)
    A = CUDA.randn(ComplexF64, n, n); B = CUDA.randn(ComplexF64, n, n); C = similar(A)
    set_fp64_emulation!(false); t0 = tmin(() -> mul!(C, A, B); reps = 3); Cr = Array(C)
    set_fp64_emulation!(true); t1 = tmin(() -> mul!(C, A, B); reps = 3)
    e1 = maximum(abs, Array(C) - Cr) / maximum(abs, Cr)
    set_fp64_emulation!(false)
    rec("zgemm", n, "cublas_native", t0, 0.0); rec("zgemm", n, "cublas_fp64_emulated", t1, e1)
end
open(joinpath(OUT, "backends_julia.csv"), "w") do f
    println(f, "# ", CUDA.name(CUDA.device()), " julia ", VERSION, " threads ", Threads.nthreads())
    println(f, "kernel,size,impl,seconds,err"); foreach(l -> println(f, l), rows)
end
open(joinpath(OUT, "backends.txt"), "w") do f
    for p in (joinpath(OUT, "backends_julia.csv"), joinpath(TIM, "backend_triton.csv"), joinpath(TIM, "backend_cutile.csv"),
              joinpath(TIM, "backend_nesl.txt"))
        isfile(p) || continue
        println(f, "== ", basename(p)); print(f, read(p, String)); println(f)
    end
end
