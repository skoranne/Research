# bench_cublas.jl -- the same kernels and inputs as the NESL drivers, on cuBLAS through CUDA.jl:
# native FP64 and FP64 emulated on the tensor cores (CUBLAS_FP64_EMULATED_FIXEDPOINT_MATH, the math
# mode MetaFD's set_fp64_emulation! sets).  Checksums are compared with expected/ (gen_ref.jl, CPU).
#   flock /tmp/metafd_gpu.lock guard.sh 25 timeout 1500 julia --project=$RESEARCH/julia/MetaFD bench_cublas.jl [kernels...]
# Appends to results/cublas_<host>.csv: kernel,n,b,mode,t_ms,gflops,relerr
using LinearAlgebra, Printf, CUDA
include(joinpath(@__DIR__, "gen_ref.jl"))   # generator, checksums, star (its case loop runs only as a script)

mode!(emu) = CUDA.CUBLAS.cublasSetMathMode(CUDA.CUBLAS.handle(),
    emu ? CUDA.CUBLAS.CUBLAS_FP64_EMULATED_FIXEDPOINT_MATH : CUDA.CUBLAS.CUBLAS_DEFAULT_MATH)
tmin(f; r = 5) = (f(); CUDA.synchronize(); minimum(CUDA.@elapsed(f()) for _ in 1:r))
cu(Z) = CuArray(Z)

function gpu_case(kernel, n, b, emu)
    mode!(emu)
    if kernel == "rmm"
        A = cu(gmat(n, n, 1.0, 1)); B = cu(gmat(n, n, 1.0, 2)); C = similar(A)
        t = tmin(() -> mul!(C, A, B)); return t, rchk(Array(C))
    elseif kernel in ("zmulf", "zmul4")
        A = cu(zgen(n, 1.0, 1)); B = cu(zgen(n, 1.0, 3)); C = similar(A)
        t = tmin(() -> mul!(C, A, B)); return t, zchk(Array(C))
    elseif kernel in ("bmm", "bzmul4")
        g = kernel == "bmm" ? (o -> gmat(n, n, 1.0, o)) : (o -> zgen(n, 1.0, o))
        A = cu(cat([g(10t) for t in 0:b-1]...; dims = 3)); B = cu(cat([g(10t + 5) for t in 0:b-1]...; dims = 3))
        C = similar(A)
        t = tmin(() -> CUDA.CUBLAS.gemm_strided_batched!('N', 'N', one(eltype(A)), A, B, zero(eltype(A)), C))
        Ch = Array(C); ck = kernel == "bmm" ? rchk : zchk
        return t, sum(ck(Ch[:, :, i]) for i in 1:b)
    elseif kernel == "star"
        T = cu(zgen(n, 1.0 / n, 5)); R = cu(zgen(n, 0.8 / n, 7)); out = Ref{Any}()
        t = tmin(() -> (out[] = star(T, R)))
        T2, R2, k = out[]; return t, vcat(zchk(Array(T2)), zchk(Array(R2)), k)
    elseif kernel in ("slab", "slabfile")
        if kernel == "slab"
            M = zgen(n, 1.0 / n, 11); P = zgen(n, 1.0 / n, 13); Q = zgen(n, 1.0 / n, 15); Ψ = PSI_I(n)
            h = parse(Float64, split(read(joinpath(DAT, "syn_$(n)_f.txt"), String))[2])
        else
            rd(x) = (v = parse.(Float64, filter(t -> t != "(" && t != ")", split(read(joinpath(DAT, "slab_$(n)_$x.txt"), String)))); v)
            mat(v) = permutedims(reshape(v[1:n*n], n, n)) .+ im .* permutedims(reshape(v[n*n+1:end], n, n))
            M, P, Q = mat(rd("m")), mat(rd("p")), mat(rd("q"))
            pv = rd("psi"); N = n ÷ 2; Ψ = Tuple(complex.(pv[(2c)*N+1:(2c+1)*N], pv[(2c+1)*N+1:(2c+2)*N]) for c in 0:3)
            h = rd("f")[1]
        end
        dM, dP, dQ = cu(M), cu(P), cu(Q); dΨ = Tuple(cu(x) for x in Ψ); out = Ref{Any}()
        t = tmin(() -> (out[] = RCWA.slab_doubling(dM, dP, dQ, dΨ, h)); r = 3)
        T, R, s = out[]; return t, vcat(zchk(Array(T)), zchk(Array(R)), s)
    end
    error("kernel $kernel")
end

function relerr(kernel, got, ref)
    blocks = kernel in ("star", "slab", "slabfile") ? (1:5, 6:10) : (1:5,)
    maximum(maximum(abs(got[i] - ref[i]) for i in bl[1:4]) / ref[bl[5]] for bl in blocks)
end

const OUT = joinpath(W, "results", "cublas_$(gethostname()).csv")
isfile(OUT) || open(io -> println(io, "kernel,n,b,mode,t_ms,gflops,relerr,date"), OUT, "w")
sel = ARGS
for c in cases
    k, n, b = c[1], parse(Int, c[2]), parse(Int, c[3])
    (k == "stack" || k == "zmulf") && continue          # zmulf = zmul4 for cuBLAS (one ZGEMM)
    (isempty(sel) || k in sel) || continue
    ref = parse.(Float64, split(readline(joinpath(EXP, "$(k)_$(n)_$(b).txt"))))
    fl, ref = ref[1], ref[2:end]
    for emu in (false, true)
        t, chk = try gpu_case(k, n, b, emu) catch e; @warn "$k $n $emu" e; (NaN, fill(NaN, length(ref))) end
        e = relerr(k, chk, ref)
        lab = emu ? "cublas-emu" : "cublas-native"
        @printf("%-8s n=%5d b=%3d %-14s %9.3f ms %8.1f GF/s  relerr %.1e\n", k, n, b, lab, 1e3t, fl / t / 1e9, e)
        open(io -> @printf(io, "%s,%d,%d,%s,%.4f,%.2f,%.2e,%s\n", k, n, b, lab, 1e3t, fl / t / 1e9, e, Libc.strftime("%Y-%m-%d %H:%M", time())), OUT, "a")
    end
end
mode!(false)
