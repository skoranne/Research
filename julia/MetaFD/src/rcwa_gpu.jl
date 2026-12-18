# GPU (CUDA.jl) path of the RCWA add-on (include after rcwa.jl):
#   include("rcwa.jl"); include("rcwa_gpu.jl"); using .RCWA, .RCWAGPU
# Same algorithm and formulas as RCWA.solve_reflection; dense steps on the device:
#   M assembly (broadcasts + one 2N×N×N ZGEMM), eig by cuSOLVER Xgeev (non-Hermitian, FP64),
#   Ψ = ΩΦq⁻¹/ω (ZGEMM), Γ = (Ψ+YΦ)⁻¹(Ψ−YΦ) (getrf/getrs), [A; B] = [Φ; Ψ](I ± XΓX) (ZGEMM),
#   final 2-RHS solve.  The per-order 2×2 stack admittance and incident amplitudes are O(N) host work.
# Incidence batches: `solve_batch_hybrid` runs a work queue over incidence directions with one or
# more GPU tasks (each task has its own CUDA stream and cuSOLVER handle) plus CPU worker threads
# (single-threaded LAPACK); whichever is free takes the next direction.
module RCWAGPU
using CUDA, LinearAlgebra, KernelAbstractions
using ..RCWA
import ..RCWA: LayerMatrices, Orders, MaskCell, UniformStack, Incidence, stack_reflection_2x2, psi_uniform,
               kz_vac, m2mul, m2sub, m2add, m2inv, I2, incident_amplitudes

export toeplitz_dev!, solve_reflection_doubling_gpu, set_fp64_emulation!, stack_admittance_dev!, GPULayer, solve_reflection_gpu, solve_batch_hybrid, eig_gpu!

struct GPULayer
    ezinv::CuMatrix{ComplexF64}
    et::CuMatrix{ComplexF64}
    et1::CuMatrix{ComplexF64}      # et[:, 1:N]
    et2::CuMatrix{ComplexF64}      # et[:, N+1:2N]
end
function GPULayer(L::LayerMatrices)
    N = size(L.ezinv, 1)
    GPULayer(CuArray(L.ezinv), CuArray(L.et), CuArray(L.et[:, 1:N]), CuArray(L.et[:, N+1:2N]))
end

# ---------------------------------------------------------------- stack admittance kernel
# One work-item per (order, incidence): the scalar s/p recursion of RCWA.stack_admittance_sp over all
# uniform layers (KernelAbstractions: runs on CUDA or on CPU threads).
@kernel function _stack_adm_kernel!(Ys, Yp, @Const(kr2), @Const(le), @Const(ld), esub, ω)
    i = @index(Global)
    k = kr2[i]
    q = sqrt(complex(real(esub) * ω^2 - k, imag(esub) * ω^2)); imag(q) < 0 && (q = -q)
    ys = ω / q; yp = q / (esub * ω)
    for j in length(le):-1:1
        e = le[j]
        q = sqrt(complex(real(e) * ω^2 - k, imag(e) * ω^2)); imag(q) < 0 && (q = -q)
        zs = ω / q; zp = q / (e * ω)
        ph = cis(2 * q * ld[j])
        rs = (zs - ys) / (zs + ys) * ph; rp = (zp - yp) / (zp + yp) * ph
        ys = zs * (1 - rs) / (1 + rs); yp = zp * (1 - rp) / (1 + rp)
    end
    Ys[i] = ys; Yp[i] = yp
end
"Ys, Yp (device or host vectors) for all kρ² in `kr2` (same backend)."
function stack_admittance_dev!(Ys, Yp, kr2, le, ld, esub, ω)
    be = get_backend(kr2)
    _stack_adm_kernel!(be, 256)(Ys, Yp, kr2, le, ld, ComplexF64(esub), Float64(ω); ndrange = length(kr2))
    KernelAbstractions.synchronize(be)
    Ys, Yp
end

"Convolution-matrix assembly C[i, j] = T[G_i − G_j] on any KernelAbstractions backend (2D NDRange)."
@kernel function _toeplitz_kernel!(C, @Const(T), @Const(gm), @Const(gn), Dm, Dn)
    i, j = @index(Global, NTuple)
    @inbounds C[i, j] = T[gm[i] - gm[j] + Dm + 1, gn[i] - gn[j] + Dn + 1]
end
function toeplitz_dev!(C, T, gm, gn)
    be = get_backend(C)
    Dm = (size(T, 1) - 1) ÷ 2; Dn = (size(T, 2) - 1) ÷ 2
    _toeplitz_kernel!(be, (16, 16))(C, T, gm, gn, Dm, Dn; ndrange = size(C))
    KernelAbstractions.synchronize(be)
    C
end

"Order wavevectors and the per-order host data (stack admittance Y, vacuum Ψ₀) for one incidence."
function order_data(o::Orders, cell::MaskCell, st::UniformStack, ω, inc::Incidence)
    N = length(o)
    kx = [inc.kx0 + 2π * o.G[i, 1] / cell.Lx for i in 1:N]
    ky = [inc.ky0 + 2π * o.G[i, 2] / cell.Ly for i in 1:N]
    Y = Matrix{ComplexF64}(undef, N, 4); P = Matrix{ComplexF64}(undef, N, 4)
    Ψ00 = I2
    for i in 1:N
        Ys, Yp = RCWA.stack_admittance_sp(st, ω, kx[i]^2 + ky[i]^2)
        y = RCWA.admittance_2x2(Ys, Yp, kx[i], ky[i], ω)
        p = psi_uniform(1.0, ω, kx[i], ky[i], kz_vac(1.0, ω, kx[i], ky[i]))
        i == 1 && (Ψ00 = p)
        for k in 1:4
            Y[i, k] = y[k]; P[i, k] = p[k]
        end
    end
    kx, ky, Y, P, Ψ00
end

"Assemble M and Ω on the device (same expressions as RCWA.build_M)."
function build_M_gpu(G::GPULayer, kx::CuVector{Float64}, ky::CuVector{Float64}, ω)
    N = length(kx)
    Ez = G.ezinv
    kxT = transpose(kx); kyT = transpose(ky)
    Ω = CuMatrix{ComplexF64}(undef, 2N, 2N)
    Ω[1:N, 1:N] .= .-(ky .* Ez .* kyT); Ω[1:N, N+1:2N] .= ky .* Ez .* kxT
    Ω[N+1:2N, 1:N] .= kx .* Ez .* kyT;  Ω[N+1:2N, N+1:2N] .= .-(kx .* Ez .* kxT)
    Ω[diagind(Ω)] .+= ω^2
    Lm = G.et1 .* kyT .- G.et2 .* kxT                  # 2N × N
    LE = Lm * Ez
    M = ω^2 .* G.et
    M[:, 1:N] .-= LE .* kyT
    M[:, N+1:2N] .+= LE .* kxT
    # − K (block-diagonal per order)
    d = diagind(M)
    dd = vcat(kx .^ 2, ky .^ 2)
    M[d] .-= dd
    M[diagind(M, N)] .-= kx .* ky
    M[diagind(M, -N)] .-= ky .* kx
    M, Ω
end

"Non-Hermitian complex eig on the device: (λ, V) via cuSOLVER Xgeev (destroys M)."
function eig_gpu!(M::CuMatrix{ComplexF64})
    W, _, VR = CUDA.CUSOLVER.Xgeev!('N', 'V', M)
    W, VR
end

function solve_reflection_gpu(G::GPULayer, o::Orders, cell::MaskCell, st::UniformStack, h, ω, inc::Incidence;
                              eig = :gpu)
    N = length(o)
    kxh, kyh, Yh, Ph, Ψ00 = order_data(o, cell, st, ω, inc)
    kx = CuArray(kxh); ky = CuArray(kyh)
    M, Ω = build_M_gpu(G, kx, ky, ω)
    if eig === :gpu
        λ, Φ = eig_gpu!(M)
    else                                   # host LAPACK eig (small N), device for the rest
        F = eigen!(Array(M)); λ = CuArray(F.values); Φ = CuArray(F.vectors)
    end
    q = sqrt.(λ); q = ifelse.(imag.(q) .< 0, .-q, q)
    Ψ = (Ω * Φ) .* transpose(1 ./ (ω .* q))
    Y = CuArray(Yh); P = CuArray(Ph)
    Φt = view(Φ, 1:N, :); Φb = view(Φ, N+1:2N, :)
    YΦ = vcat(Y[:, 1] .* Φt .+ Y[:, 2] .* Φb, Y[:, 3] .* Φt .+ Y[:, 4] .* Φb)
    Γ = (Ψ .+ YΦ) \ (Ψ .- YΦ)
    X = cis.(q .* h)
    XΓX = X .* Γ .* transpose(X)
    AB = vcat(Φ, Ψ) * XΓX                              # one 4N × 2N × 2N GEMM
    A = Φ .+ view(AB, 1:2N, :)
    B = Ψ .- view(AB, 2N+1:4N, :)
    At = view(A, 1:N, :); Ab = view(A, N+1:2N, :)
    T = vcat(P[:, 1] .* At .+ P[:, 2] .* Ab, P[:, 3] .* At .+ P[:, 4] .* Ab) .+ B
    a0h = incident_amplitudes(kxh[1], kyh[1], ω, Ψ00, N)
    rhsh = similar(a0h)
    for j in 1:2, i in 1:N
        p = (Ph[i, 1], Ph[i, 2], Ph[i, 3], Ph[i, 4])
        rhsh[i, j] = 2 * (p[1] * a0h[i, j] + p[2] * a0h[N+i, j])
        rhsh[N+i, j] = 2 * (p[3] * a0h[i, j] + p[4] * a0h[N+i, j])
    end
    c = T \ CuArray(rhsh)
    Array(A * c) .- a0h
end

"""
    set_fp64_emulation!(on = true)

Switch the task-local cuBLAS handle to FP64 emulation on the tensor cores
(`CUBLAS_FP64_EMULATED_FIXEDPOINT_MATH`, Ozaki-type fixed-point splitting; cuBLAS ≥ 13.0, Blackwell).
On the GB10 ZGEMM goes from ~0.2 to 1–3 TFLOP/s with ~1e-15 relative error.
"""
function set_fp64_emulation!(on::Bool = true)
    CUDA.CUBLAS.cublasSetMathMode(CUDA.CUBLAS.handle(),
        on ? CUDA.CUBLAS.CUBLAS_FP64_EMULATED_FIXEDPOINT_MATH : CUDA.CUBLAS.CUBLAS_DEFAULT_MATH)
    on
end

"""
    solve_reflection_doubling_gpu(G, o, cell, st, h, ω, inc; emulate = true) -> b0

Eigen-free path (RCWA.slab_doubling) on the device: M, P, Q assembled on the GPU, Taylor slice +
Redheffer doublings in ZGEMMs (FP64-emulated by default), matrix-vector top combination.
"""
function solve_reflection_doubling_gpu(G::GPULayer, o::Orders, cell::MaskCell, st::UniformStack, h, ω, inc::Incidence;
                                       emulate::Bool = true)
    set_fp64_emulation!(emulate)
    N = length(o)
    kxh = [inc.kx0 + 2π * o.G[i, 1] / cell.Lx for i in 1:N]
    kyh = [inc.ky0 + 2π * o.G[i, 2] / cell.Ly for i in 1:N]
    kx = CuArray(kxh); ky = CuArray(kyh)
    M, Ω = build_M_gpu(G, kx, ky, ω)
    P = Ω ./ ω
    Q = ω .* G.et
    Q[diagind(Q)] .-= vcat(kx .^ 2, ky .^ 2) ./ ω
    Q[diagind(Q, N)] .-= kx .* ky ./ ω
    Q[diagind(Q, -N)] .-= ky .* kx ./ ω
    Ψ0h, Rvh, a0 = RCWA.vacuum_side(st, kxh, kyh, ω)
    Ψ0 = map(CuArray, Ψ0h); Rv = map(CuArray, Rvh)
    T̂, R̂, _ = RCWA.slab_doubling(M, P, Q, Ψ0, h)
    Array(RCWA.combine_top(T̂, R̂, Rv, a0, N))
end

"""
    solve_batch_hybrid(L, G, o, cell, st, h, ω, incs; gpu_tasks = 2, cpu_workers = 0, eig = :gpu)

Work queue over incidence directions. `gpu_tasks` concurrent device tasks (own streams), plus
`cpu_workers` host tasks using RCWA.solve_reflection with single-threaded LAPACK.
Returns (b0 per incidence, device tag per incidence).
"""
function solve_batch_hybrid(L::LayerMatrices, G::Union{GPULayer,Nothing}, o, cell, st, h, ω, incs::Vector{Incidence};
                            gpu_tasks::Int = 2, cpu_workers::Int = 0, eig = :gpu, gpu_method::Symbol = :doubling,
                            cpu_fast1d::Bool = false)
    nb = length(incs)
    out = Vector{Matrix{ComplexF64}}(undef, nb); dev = fill(:none, nb)
    next = Threads.Atomic{Int}(0)
    nbl = BLAS.get_num_threads()
    cpu_workers > 0 && BLAS.set_num_threads(1)
    try
        @sync begin
            for g in 1:(G === nothing ? 0 : gpu_tasks)
                Threads.@spawn begin
                    while (b = Threads.atomic_add!(next, 1) + 1) <= nb
                        out[b] = gpu_method === :doubling ? solve_reflection_doubling_gpu(G, o, cell, st, h, ω, incs[b]) :
                                 solve_reflection_gpu(G, o, cell, st, h, ω, incs[b]; eig)
                        dev[b] = :gpu
                    end
                end
            end
            for w in 1:cpu_workers
                Threads.@spawn begin
                    while (b = Threads.atomic_add!(next, 1) + 1) <= nb
                        out[b] = cpu_fast1d ? RCWA.solve_reflection_1d(L, o, cell, st, h, ω, incs[b]) :
                                 RCWA.solve_reflection(L, o, cell, st, h, ω, incs[b])
                        dev[b] = :cpu
                    end
                end
            end
        end
    finally
        BLAS.set_num_threads(nbl)
    end
    out, dev
end

end # module
