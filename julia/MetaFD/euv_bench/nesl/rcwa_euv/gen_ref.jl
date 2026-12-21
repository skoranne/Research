# gen_ref.jl -- inputs and reference checksums for the rcwa_euv workload, from MetaFD src/rcwa.jl.
#   julia -t 8 --project=$RESEARCH/julia/MetaFD gen_ref.jl [cases...]     (default: every case in cases.txt)
# Writes data/taylor.txt, data/slab_<2N>_{m,p,q,psi,f}.txt (real absorbers: 162 = ls64_13 M40, 450 = pl128 R7,
# incidence 3 of pupil32; synthetic slabs write only _f, the thickness)
# and expected/<kernel>_<n>_<b>.txt: flops, then the checksums the NESL driver prints after its two timings.
# Synthetic inputs use the same generator as gmat in nesl/rcwa_gemm.nesl.  CPU only.
using LinearAlgebra, Printf
const RESEARCH = get(ENV, "RESEARCH", "/scratch1/skoranne/RESEARCH_MM/Research")
const SRC = joinpath(RESEARCH, "julia", "MetaFD", "src")
include(joinpath(SRC, "rcwa.jl")); include(joinpath(SRC, "rcwa_spec.jl"))
using .RCWA, .RCWASpec
const W = @__DIR__
const DAT = joinpath(W, "data"); const EXP = joinpath(W, "expected"); mkpath(DAT); mkpath(EXP)
wv(p, v) = open(p, "w") do io; print(io, "( "); for x in v; x isa Integer ? print(io, x, " ") : @printf(io, "%.17g ", x); end; println(io, ")"); end

# ---- generator and checksums, identical to rcwa_gemm.nesl ----
gmat(n, m, sc, o) = [((rem(i * 7919 + j * 104729 + o * 7, 65521) / 65521.0 + rem(i * 104729 + j * 7919 + o * 13, 32749) / 2145745229.0) - 0.5) * sc
                     for i in 0:n-1, j in 0:m-1]
zgen(n, sc, o) = complex.(gmat(n, n, sc, o), gmat(n, n, sc, o + 1))
wmat(n, m) = [Float64(rem(i * 7 + j * 13, 11)) - 5.0 for i in 0:n-1, j in 0:m-1]
zchk(Z) = (w = wmat(size(Z)...); [sum(real, Z), sum(imag, Z), sum(real.(Z) .* w), sum(imag.(Z) .* w), sum(abs, Z)])
rchk(A) = (w = wmat(size(A)...); [sum(A), 0.0, sum(A .* w), 0.0, sum(abs, A)])

# Taylor coefficients exactly as slab_doubling computes them
f(k) = factorial(big(k))
const CF = vcat([Float64((-1)^k / f(2k)) for k in 0:7], [Float64((-1)^k / f(2k + 1)) for k in 0:7], [Float64((-1)^k / f(2k)) for k in 1:8])
abspath(PROGRAM_FILE) == (@__FILE__) && wv(joinpath(DAT, "taylor.txt"), CF)
PSI_I(n) = (N = n ÷ 2; (ones(ComplexF64, N), zeros(ComplexF64, N), zeros(ComplexF64, N), ones(ComplexF64, N)))

# star = one iteration of slab_doubling's doubling loop (same expressions)
function star(T̂, R̂)
    R2 = R̂ * R̂
    k = RCWA._nterms(RCWA._opnorm1(R2))
    Xs = RCWA._neumann_solve(R2, T̂, k)
    T̂ * Xs, R̂ .+ T̂ * (R̂ * Xs), k
end
star_flops(n, k) = 8.0 * n^3 * (2k + 3)
# flop count of slab_doubling: replays its norms; the result itself comes from slab_doubling
function slab_flops(M, P, Q, Ψ0, h)
    n = size(M, 1); N = n ÷ 2; μ = RCWA._opnorm1(M); s = max(0, ceil(Int, log2(sqrt(μ / 0.5) * h)))
    # the slice inverse term count k0 from the first-slice E (same expressions as slab_doubling)
    δ = h / 2^s; X = M .* δ^2; Id = Matrix{ComplexF64}(I, n, n)
    X2 = X * X; X3 = X2 * X; X4 = X2 * X2
    poly(c) = (A0 = c[1] .* Id .+ c[2] .* X .+ c[3] .* X2 .+ c[4] .* X3; A1 = c[5] .* Id .+ c[6] .* X .+ c[7] .* X2 .+ c[8] .* X3; A0 .+ X4 * A1)
    Ch = poly(CF[1:8]); Gs = poly(CF[9:16]); G2 = poly(CF[17:24])
    Se = (im * δ) .* (P * Gs); Sh = (im * δ) .* (Gs * Q); Ce = Id .+ δ^2 .* (P * (G2 * Q))
    Pinv = RCWA._m2inv_vec(Ψ0)
    U = RCWA._bl(Pinv, RCWA._br(Ce, Ψ0, N), N); V = RCWA._bl(Pinv, Se, N); W = RCWA._br(Sh, Ψ0, N)
    T22 = 0.5 .* (U .- V .- W .+ Ch); d = T22[diagind(T22)]; E = (1 ./ d) .* T22; E[diagind(E)] .-= 1
    ρ0 = RCWA._opnorm1(E); ρ0 < 0.5 || @warn "slice E norm $ρ0 >= 0.5: slab_doubling inverts directly, NESL uses Neumann"
    k0 = RCWA._nterms(ρ0)
    fl = 8.0 * n^3 * 10 + 8.0 * n^3 * (2 + 3 * (k0 - 1))         # 10 square products, Neumann with n x 2n B
    # doublings 1..s: the loop body depends only on (T̂, R̂), so replay it from the undoubled slice
    ks = Int[]; ρs = Float64[]
    Tz, Rz = slice0(M, P, Q, Ψ0, h, s)
    for j in 1:s
        push!(ρs, RCWA._opnorm1(Rz * Rz))
        Tz, Rz, kj = star(Tz, Rz); push!(ks, kj)
    end
    all(<(0.5), ρs) || @warn "doubling rho(R2) = $ρs >= 0.5: slab_doubling inverts directly, NESL uses Neumann"
    fl += sum(star_flops(n, k) for k in ks; init = 0.0)
    fl, s, k0, ks, ρ0, ρs
end
# the slice S-matrix before any doubling: slab_doubling of thickness h / 2^s has s' = 0
slice0(M, P, Q, Ψ0, h, s) = (r = RCWA.slab_doubling(M, P, Q, Ψ0, h / 2^s); r[3] == 0 || error("slice0 s=$(r[3])"); (r[1], r[2]))

# ---- the real absorber: 2N = 162 ls64_13 M40, 2N = 450 pl128 R7, incidence 3 of pupil32 ----
# thickness: two slices of the production slab_doubling (s = 1: Taylor exp, Neumann, one doubling)
const REAL = Dict(162 => ("ls64_13", "M40"), 450 => ("pl128", "R7"))
function write_real(n)
    spec = load_spec(joinpath(RESEARCH, "julia", "MetaFD", "euv_bench", "spec.json"))
    ω = spec_omega(spec); h = spec_h(spec); st = spec_stack(spec); _, incs = spec_incidences(spec, "pupil32")
    cs, lab = REAL[n]
    cell = spec_cell(spec, cs); o = spec_orders(cell, lab); inc = incs[3]
    L = RCWA.layer_matrices(cell, o; form = :li); N = length(o); 2N == n || error("2N = $(2N) != $n")
    kx = [inc.kx0 + 2π * o.G[i, 1] / cell.Lx for i in 1:N]; ky = [inc.ky0 + 2π * o.G[i, 2] / cell.Ly for i in 1:N]
    M, P, Q = RCWA.pq_matrices(L, kx, ky, ω)
    Ψ0, _, _ = RCWA.vacuum_side(st, kx, ky, ω)
    s = max(0, ceil(Int, log2(sqrt(RCWA._opnorm1(M) / 0.5) * h))); hs = 2h / 2^s
    for (nm, Z) in (("m", M), ("p", P), ("q", Q))
        wv(joinpath(DAT, "slab_$(n)_$nm.txt"), vcat(vec(permutedims(real(Z))), vec(permutedims(imag(Z)))))
    end
    wv(joinpath(DAT, "slab_$(n)_psi.txt"), reduce(vcat, [vcat(real(d), imag(d)) for d in Ψ0]))
    wv(joinpath(DAT, "slab_$(n)_f.txt"), [hs])
    M, P, Q, Ψ0, hs
end

# synthetic slab, Psi0 = I: h chosen so that s = 1 doubling (data/syn_<n>_f.txt)
function synth_slab(n)
    M = zgen(n, 1.0 / n, 11); P = zgen(n, 1.0 / n, 13); Q = zgen(n, 1.0 / n, 15)
    μ = RCWA._opnorm1(M); h = 1.5 / sqrt(μ / 0.5)
    wv(joinpath(DAT, "syn_$(n)_f.txt"), [h])
    M, P, Q, PSI_I(n), h
end

function case(kernel, n, b)
    t = @elapsed begin
    fl = 0.0; chk = Float64[]; extra = ""
    if kernel == "stack"   # per-order s/p admittance, inputs frozen in data/stack_*.txt (pl128 R15 x pupil32)
        spec = load_spec(joinpath(RESEARCH, "julia", "MetaFD", "euv_bench", "spec.json")); st = spec_stack(spec); ω = spec_omega(spec)
        kr2 = parse.(Float64, filter(t -> t != "(" && t != ")", split(read(joinpath(DAT, "stack_k.txt"), String))))
        ref = [stack_admittance_sp(st, ω, k) for k in kr2]
        Ys = first.(ref); Yp = last.(ref)
        chk = [sum(real, Ys), sum(imag, Ys), sum(real, Yp), sum(imag, Yp), real(Ys[1]), imag(Ys[1]), real(Yp[1]), imag(Yp[1])]
        fl = 0.0; extra = "orders=$(length(kr2)) layers=$(length(st.eps))"
    elseif kernel == "rmm"
        A = gmat(n, n, 1.0, 1); B = gmat(n, n, 1.0, 2); chk = rchk(A * B); fl = 2.0n^3
    elseif kernel in ("zmulf", "zmul4")
        A = zgen(n, 1.0, 1); B = zgen(n, 1.0, 3); chk = zchk(A * B); fl = 8.0n^3
    elseif kernel == "bmm"
        chk = sum(rchk(gmat(n, n, 1.0, 10t) * gmat(n, n, 1.0, 10t + 5)) for t in 0:b-1); fl = 2.0n^3 * b
    elseif kernel == "bzmul4"
        chk = sum(zchk(zgen(n, 1.0, 10t) * zgen(n, 1.0, 10t + 5)) for t in 0:b-1); fl = 8.0n^3 * b
    elseif kernel == "star"
        T, R, k = star(zgen(n, 1.0 / n, 5), zgen(n, 0.8 / n, 7)); chk = vcat(zchk(T), zchk(R), k); fl = star_flops(n, k)
        extra = "k=$k"
    elseif kernel in ("slab", "slabfile")
        M, P, Q, Ψ0, h = kernel == "slab" ? synth_slab(n) : write_real(n)
        T, R, s = RCWA.slab_doubling(M, P, Q, Ψ0, h)
        fl, s2, k0, ks, ρ0, ρs = slab_flops(M, P, Q, Ψ0, h)
        chk = vcat(zchk(T), zchk(R), s, k0)
        extra = @sprintf("s=%d k0=%d kdbl=%s rhoE=%.3g rhoR2=%s", s, k0, join(ks, ","), ρ0, join((@sprintf("%.3g", r) for r in ρs), ","))
    else
        error("unknown kernel $kernel")
    end
    open(joinpath(EXP, "$(kernel)_$(n)_$(b).txt"), "w") do io
        @printf(io, "%.6e", fl); for x in chk; @printf(io, " %.17g", x); end; println(io); println(io, extra)
    end
    end
    @printf("%-8s n=%5d b=%3d  %.1f s  %s\n", kernel, n, b, t, extra)
end

BLAS.set_num_threads(min(8, Sys.CPU_THREADS))
cases = [split(l) for l in eachline(joinpath(W, "cases.txt")) if !isempty(strip(l)) && !startswith(l, "#")]
if abspath(PROGRAM_FILE) == (@__FILE__)      # not when bench_cublas.jl includes this file
    for c in cases
        (isempty(ARGS) || c[1] in ARGS) || continue
        case(c[1], parse(Int, c[2]), parse(Int, c[3]))
    end
end
