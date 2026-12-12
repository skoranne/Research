# bench_ka.jl -- hand-written KernelAbstractions baselines (MetaFD's own kernels deriv_x!/tri_x!/
# deriv_y!/tri_y! from src/fdtd2d.jl + a minimal per-node CN/Newton kernel) on the same problems as
# the NESL drivers.  Writes results/ka_<backend>.csv.
#   julia --project=.../MetaFD -t 2 scripts/bench_ka.jl gpu|cpu [quick]
include(joinpath(@__DIR__, "common.jl"))
using KernelAbstractions, CUDA

const BK = get(ARGS, 1, "gpu")
const backend = BK == "gpu" ? CUDABackend() : CPU()
dev(v) = (d = KernelAbstractions.allocate(backend, Float64, size(v)); copyto!(d, Float64.(v)); d)
sync() = KernelAbstractions.synchronize(backend)

@kernel function axpy!(y, @Const(x), c)
    I = @index(Global, Linear)
    @inbounds y[I] += c * x[I]
end

"operator data for a periodic line of length n, Float64 throughout (TriFactor of compact.jl)"
struct Op1
    a::Any; b::Any; lo::Any; cp::Any; inv::Any; z::Any; vn::Float64; den::Float64; n::Int
end
function Op1(n, s::Symbol, h)
    S = STAGGERED[s]; F = TriFactor(n, S.α; periodic = true)
    Op1(dev(fill(S.a / h, n)), dev(fill(S.b / 3 / h, n)), dev(F.lower), dev(F.cprime), dev(F.invden), dev(F.z),
        F.vn, F.den, n)
end
const FWD = (1, 0, 2, -1); const BWD = (0, -1, 1, -2)

"lines along x: arrays (n, L, 1), one work-item per line in the Thomas sweep (strided access)"
function dx!(w, f, op::Op1, o)
    MetaFD.deriv_x!(backend)(w, f, op.a, op.b, op.n, true, o...; ndrange = size(f))
    MetaFD.tri_x!(backend)(w, op.lo, op.cp, op.inv, op.z, op.n, true, op.vn, op.den; ndrange = (size(f, 2), size(f, 3)))
end
"lines along y: arrays (L, n, 1), adjacent work-items walk adjacent lines (coalesced)"
function dy!(w, f, op::Op1, o)
    MetaFD.deriv_y!(backend)(w, f, op.a, op.b, op.n, true, o...; ndrange = size(f))
    MetaFD.tri_y!(backend)(w, op.lo, op.cp, op.inv, op.z, op.n, true, op.vn, op.den; ndrange = (size(f, 1), size(f, 3)))
end
"explicit RHS only (no solve)"
dxr!(w, f, op::Op1, o) = MetaFD.deriv_x!(backend)(w, f, op.a, op.b, op.n, true, o...; ndrange = size(f))

function lin_steps!(E, H, w, op, c, R, D!)
    for _ in 1:R
        D!(w, E, op, FWD); axpy!(backend)(H, w, c; ndrange = length(H))
        D!(w, H, op, BWD); axpy!(backend)(E, w, c; ndrange = length(E))
    end
end

"same leapfrog as lin_eo in cfd.nesl; returns seconds for R steps and checksums"
function bench_lin(L, n, R; orient = :x, rhs_only = false, h = 0.02, c = 0.005)
    E0 = [hrand(k * n + i, 1) for i in 0:n-1, k in 0:L-1]           # line k = column k
    op = Op1(n, :compact4, h)
    if orient === :x
        E = dev(reshape(E0, n, L, 1)); D! = rhs_only ? dxr! : dx!
    else
        E = dev(reshape(permutedims(E0), L, n, 1)); D! = dy!
    end
    H = similar(E); fill!(H, 0); w = similar(E)
    lin_steps!(E, H, w, op, c, 1, D!); sync()                          # warm-up (JIT)
    E = orient === :x ? dev(reshape(E0, n, L, 1)) : dev(reshape(permutedims(E0), L, n, 1)); fill!(H, 0); sync()
    t = @elapsed (lin_steps!(E, H, w, op, c, R, D!); sync())
    t, sum(Array(E)), sum(Array(H))
end

# ---------------------------------------------------------------- constitutive kernel
"one thread per node; same arithmetic as cn_node_ref / nlmaxwell1d.jl step!"
@kernel function cn_kernel!(E, F, J, @Const(D), @Const(mat), @Const(tb))
    i = @index(Global, Linear)
    @inbounds begin
        m = mat[i]
        epsi = tb[1, m]; c2 = tb[2, m]; c3 = tb[3, m]; q = tb[4, m]; q2 = tb[5, m]
        dtb0 = tb[6, m]; cE0 = tb[7, m]; cE1 = tb[8, m]; hh = tb[9, m]
        Eo = E[i]; Fi = F[i]; Ji = J[i]
        jc = (Ji * q2 - dtb0 * Fi + cE0 * Eo) / q
        csum = Fi + hh * (Ji + jc); ksum = hh * (cE1 / q)
        R = D[i] - csum; A = epsi + ksum; a = Eo
        for it in 1:30
            g = A * a + c2 * (a * a) + c3 * (a * a * a) - R
            gp = A + 2 * c2 * a + 3 * c3 * (a * a)
            δ = g / gp; a -= δ
            abs(δ) < 1e-15 * (1 + abs(a)) && break
        end
        Jn = (Ji * q2 - dtb0 * Fi + cE0 * Eo + cE1 * a) / q
        E[i] = a; F[i] = Fi + hh * (Ji + Jn); J[i] = Jn
    end
end
"9 x nmat coefficient table (same as mk_tbl in cfd.nesl)"
function coef_table(dt)
    tb = zeros(9, length(MATS))
    for (k, m) in enumerate(MATS)
        p = m.poles[1]; q = 1 + dt * p.b1 / 2 + dt^2 * p.b0 / 4
        tb[:, k] = [m.eps_inf, m.chi2, m.chi3, q, 2 - q, dt * p.b0, dt * p.a0 / 2 - p.a1, dt * p.a0 / 2 + p.a1, dt / 2]
    end
    tb
end
function bench_cn(M, R; dt = 0.9 / stability_rho(STAGGERED[:compact4]) * 0.02)
    E0 = [0.8hrand(i, 2) for i in 0:M-1]; D = dev([3.0hrand(i, 3) for i in 0:M-1])
    F0 = [0.2hrand(i, 4) for i in 0:M-1]; J0 = [0.2hrand(i, 5) for i in 0:M-1]
    mat = (m = KernelAbstractions.allocate(backend, Int32, M); copyto!(m, Int32[1 + mod(div(i, 7), 2) for i in 0:M-1]); m)
    tb = dev(coef_table(dt))
    E = dev(E0); F = dev(F0); J = dev(J0)
    cn_kernel!(backend)(E, F, J, D, mat, tb; ndrange = M); sync()
    copyto!(E, E0); copyto!(F, F0); copyto!(J, J0); sync()
    t = @elapsed begin
        for _ in 1:R
            cn_kernel!(backend)(E, F, J, D, mat, tb; ndrange = M)
        end
        sync()
    end
    t, sum(Array(E)), sum(Array(F)), sum(Array(J))
end

# ---------------------------------------------------------------- full NL step, C cells of length N
function bench_nl(C, N, R; h = 0.02)
    dt = 0.9 / stability_rho(STAGGERED[:compact4]) * h
    E0 = [0.2hrand(c * N + i, 1) for i in 0:N-1, c in 0:C-1]
    matv = [1 + mod(div(i, 16), 2) for i in 0:N-1, c in 0:C-1]
    tbh = coef_table(dt)
    D0 = [tbh[1, matv[k]] * x + tbh[2, matv[k]] * (x * x) + tbh[3, matv[k]] * (x * x * x) for (k, x) in enumerate(E0)]
    op = Op1(N, :compact4, h)
    tb = dev(tbh)
    mat = (m = KernelAbstractions.allocate(backend, Int32, N, 1, C); copyto!(m, Int32.(reshape(matv, N, 1, C))); m)
    E = dev(reshape(E0, N, 1, C)); Dv = dev(reshape(D0, N, 1, C))
    H = similar(E); F = similar(E); J = similar(E); w = similar(E)
    function steps!(R)
        for _ in 1:R
            dx!(w, E, op, FWD); axpy!(backend)(H, w, dt; ndrange = length(H))
            dx!(w, H, op, BWD); axpy!(backend)(Dv, w, dt; ndrange = length(Dv))
            cn_kernel!(backend)(E, F, J, Dv, mat, tb; ndrange = length(E))
        end
    end
    reset!() = (copyto!(E, reshape(E0, N, 1, C)); copyto!(Dv, reshape(D0, N, 1, C)); fill!(H, 0); fill!(F, 0); fill!(J, 0); sync())
    reset!(); steps!(1); sync(); reset!()
    t = @elapsed (steps!(R); sync())
    t, sum(Array(E)), sum(Array(H))
end

# ---------------------------------------------------------------- sweeps (shared with bench_nesl.jl)
include(joinpath(@__DIR__, "configs.jl"))
if abspath(PROGRAM_FILE) == @__FILE__
    quick = get(ARGS, 2, "") == "quick"
    out = joinpath(NB, "results", "ka_$(BK).csv")
    newf = !isfile(out) || length(ARGS) < 3
    io = open(out, newf ? "w" : "a")
    newf && println(io, "kernel,variant,lines,len,reps,cells,seconds,Mcell_steps_per_s,chk1,chk2")
    rec(k, v, L, n, R, t, c1, c2) = (cells = L * n; r = @sprintf("%s,%s,%d,%d,%d,%d,%.6g,%.6g,%.17g,%.17g", k, v, L, n, R, cells, t,
                                          cells * R / t / 1e6, c1, c2); println(r); println(io, r); flush(io))
    parts = length(ARGS) >= 3 ? split(ARGS[3], ",") : ["lin", "cn", "nl"]
    for (L, n) in LIN_CONFIGS
        "lin" in parts || break
        R = lin_reps(L, n, :ka)
        n > 4096 && (R = 4)            # few lines of huge length: one sequential Thomas thread per line
        for (v, kw) in (("thomas_x", (orient = :x,)), ("thomas_y", (orient = :y,)), ("rhs_x", (orient = :x, rhs_only = true)))
            BK == "cpu" && L * n > 2^20 && continue
            t, c1, c2 = bench_lin(L, n, R; kw...); rec("lin", v, L, n, R, t, c1, c2)
        end
    end
    for M in CN_SIZES
        "cn" in parts || break
        R = cn_reps(M, :ka); t, c1, c2, _ = bench_cn(M, R); rec("cn", "newton", 1, M, R, t, c1, c2)
    end
    for (C, N) in NL_CONFIGS
        "nl" in parts || break
        R = nl_reps(C, N, :ka); t, c1, c2 = bench_nl(C, N, R); rec("nl", "thomas_x", C, N, R, t, c1, c2)
    end
    close(io)
end
