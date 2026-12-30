# 3D Maxwell FDTD (Ex,Ey,Ez,Hx,Hy,Hz) with a selectable staggered spatial operator (yee2, exp4,
# compact4, compact6), CPML on open axes, dispersive ADEs (Lorentz/Drude/critical-point Pole2 and
# Debye, Crank–Nicolson), tensorial chi2 (crystal class 3m, LiNbO3) and isotropic Kerr chi3.
# KernelAbstractions: the same kernels run on CUDA GPUs and CPU threads.
#
# Normalised units c = eps0 = mu0 = 1, lengths in um.  Yee grid, node (i,j,k) at ((i-1)h,(j-1)h,(k-1)h):
#   E_a sits half a cell along a      (Ex[i,j,k] at (i+1/2, j, k), ...)
#   H_a sits half a cell along b, c   (Hx[i,j,k] at (i, j+1/2, k+1/2), ...)
# Leapfrog:   H^{n+1/2} = H^{n-1/2} - dt curl_f E^n ,   D^{n+1} = D^n + dt curl_b H^{n+1/2}
# curl_f uses D_f = A^{-1} B_f (integer -> half), curl_b uses D_b = A^{-1} B_b (half -> integer). On
# periodic axes B_b = -B_f^T and A is symmetric circulant, so D_b = -D_f^T and curl_b = curl_f^T:
# the pair is skew-adjoint and the scheme has an exact discrete energy.
#
# Constitutive law (per step, after D^{n+1} - D^n = dt curl_b H is known):
#   linear part at each E-component location (diagonal tensor in the crystal frame):
#      eps_inf,a E_a + sum_p P_{p,a} + sum_d Pd_{d,a}     (poles of axis a)
#   nonlinear part on the primal NODES: a = I E (interpolation of the three staggered components to
#   the node), node law M(a), and the component law is the TRANSPOSE I^T M.  Because I^T is the exact
#   adjoint of I, sum_c Ebar_c (I^T dM)_c = sum_nodes (I Ebar).dM, so every pointwise energy identity
#   for the node law carries over to the staggered grid without any loss.
#      interp = :avg2  2-point average (1/2,1/2)       (2nd-order accurate)
#      interp = :int4  4-point cubic (-1,9,9,-1)/16     (4th-order accurate, default; matches compact4)
#   node law (a = I E^{n+1}, b = I E^n):
#      chi2 (3m, z = optic axis, Kleinman):  P2 = grad Psi(a),
#         Psi = c31 (ax^2+ay^2) az + c33 az^3/3 - c22 ax^2 ay + c22 ay^3/3,   c_ij = 2 d_ij (normalised)
#         Px = 2c31 ax az - 2c22 ax ay,  Py = -c22 ax^2 + c22 ay^2 + 2c31 ay az,  Pz = c31(ax^2+ay^2) + c33 az^2
#      Kerr :pointwise   D_K = chi3 |a|^2 a
#      Kerr :energy      D_K^{n+1} - D_K^n = chi3 (|a|^2 a - |b|^2 b) + (chi3/2) |a-b|^2 (a-b)
#           => ((a+b)/2).(D_K^{n+1}-D_K^n) = (3/4) chi3 (|a|^4 - |b|^4) exactly (discrete gradient),
#              and the correction is O(|a-b|^3) = O(dt^3) (consistent, reduces to 1D (3/2)chi3(a^2+b^2)(a-b)).
#   E^{n+1} solves  (eps_inf + k) E + I^T M(I E) = Q   with  Q = dD + eps_inf E^n + P^n - c + I^T M0(I E^n)
#   (P^{n+1} = c + k E^{n+1} from the CN ADEs) by a diagonally preconditioned fixed-point (Jacobi-Newton)
#   iteration, contraction ~ (2|chi2 E| + 3 chi3 |E|^2)/eps, iterated to round-off.
# Discrete energy (periodic, lossless):
#   W^n = h^3 [ 1/2 sum eps_inf |E^n|^2 + 1/2 sum H^{n+1/2}.H^{n-1/2} + sum_poles (J^2 + b0 P^2)/(2 a0)
#              + sum Pd^2/(2 de) + sum_nodes ( (3/4) chi3 |a|^4 + 2 Psi(a) ) ]
#   exact for lossless Lorentz + chi3 :energy; chi2 contributes an O(dt^2) defect (as in 1D).

# Part of MetaFDCore (moved from julia/MetaFD/src/fdtd3d.jl). The generic functions step!, step_composed!,
# update_H!, electric_energy and magnetic_cross are owned by MetaFDCore and extended by MetaFD's 1D/2D solvers.
const KA3 = KernelAbstractions
todev3(backend, ::Type{T}, v::AbstractArray) where {T} = (d = KA3.allocate(backend, T, size(v)); copyto!(d, T.(v)); d)

"Per-axis operator data (1/h folded in); vn/den kept in Float64 so Float64 runs stay exact."
struct AxisOp3{V}
    a::V; b::V; hasb::Bool; tri::Bool
    lower::V; cprime::V; invden::V
    cyc::Bool; z::V; vn::Float64; den::Float64
end
function AxisOp3(backend, T, n::Int, s, h, periodic::Bool, fwd::Bool)
    a = fill(s.a / h, n); b = fill(s.b / 3 / h, n)
    expl = Int[]
    if !periodic
        expl = fwd ? [1, n - 1, n] : [1, 2, n]
        for r in expl; a[r] = 1 / h; b[r] = 0; end
    end
    F = TriFactor(n, s.α; periodic = periodic, explicit_rows = expl)
    AxisOp3(todev3(backend, T, a), todev3(backend, T, b), s.b != 0, s.α != 0,
            todev3(backend, T, F.lower), todev3(backend, T, F.cprime), todev3(backend, T, F.invden),
            F.periodic, todev3(backend, T, F.z), F.vn, F.den)
end

"Explicit stencil (cf, c0f, cb, c0b) of D_f = A^{-1} B_f and exact skew-adjoint D_b = -D_f^T for compact schemes."
function _green_stencils3(s, h; tol = 1e-14)
    n0 = 96; m = 48
    A = Matrix{Float64}(I, n0, n0); Bf = zeros(n0, n0)
    P(i) = mod1(i, n0)
    for i in 1:n0
        A[i, P(i - 1)] += s.α; A[i, P(i + 1)] += s.α
        Bf[i, P(i + 1)] += s.a / h; Bf[i, i] -= s.a / h
        Bf[i, P(i + 2)] += s.b / 3h; Bf[i, P(i - 1)] -= s.b / 3h
    end
    Df = A \ Bf
    cfull = [Df[m, P(m + j)] for j in -40:41]
    keep = findall(x -> abs(x) > tol / h, cfull)
    # Keep symmetric half-width around +1/2: [-K .. K+1]
    K = max(-( -40 + keep[1] - 1 ), (-40 + keep[end] - 1) - 1, 0)
    jlo = -K; jhi = K + 1
    cf = [Df[m, P(m + j)] for j in jlo:jhi]
    nc = length(cf)
    cb = [-cf[nc + 1 - t] for t in 1:nc]
    (cf = cf, c0f = jlo, cb = cb, c0b = -jhi)
end

mutable struct FDTD3D{T, A, A4, V}
    n::NTuple{3, Int}; h::T; dt::T
    scheme::Any
    per::NTuple{3, Bool}; pml::NTuple{3, Bool}
    E::NTuple{3, A}; H::NTuple{3, A}; dD::NTuple{3, A}; Eo::NTuple{3, A}
    wA::A; wB::A
    ψH::Matrix{A}; ψE::Matrix{A}           # [component, derivative axis]
    fop::NTuple{3, AxisOp3{V}}; bop::NTuple{3, AxisOp3{V}}
    bE::NTuple{3, V}; aE::NTuple{3, V}; bH::NTuple{3, V}; aH::NTuple{3, V}
    mask::A                                 # 1 = material, 0 = vacuum (node based)
    has_eps::Bool
    eps_comp::NTuple{3, A}                  # optional per-component staggered permittivity (Ex, Ey, Ez)
    epsinf::NTuple{3, T}
    pp::A; npa::NTuple{3, Int}              # pole params (a0,a1,b0,b1) x pole x axis
    dp::A; nda::NTuple{3, Int}              # Debye params (de, tau)
    pph::Array{Float64, 3}; dph::Array{Float64, 3}
    pcn::A; dcn::A                          # pre-divided CN coeffs for cn_dt (zero divisions in ADE kernels!)
    k_lin::NTuple{3, T}; cn_dt::T
    P::NTuple{3, A4}; J::NTuple{3, A4}; Pd::NTuple{3, A4}
    c2::NTuple{3, T}                        # (c31, c22, c33)
    chi3::T
    nonlinear::Bool
    kerr::Symbol; int4::Bool
    B::NTuple{3, A}; M::NTuple{3, A}        # node arrays
    tol::Float64; maxit::Int
    green::Bool
    gcf::V; gcb::V; gc0f::Int; gc0b::Int; gnc::Int
    backend
    t::Float64
    iters::Int; solves::Int; maxres::Float64; fails::Int
end

"""
    FDTD3D(backend, T, n, h; scheme=:compact4, periodic=(true,true,true), npml=(0,0,0),
           courant=nothing, mats=nothing, mask=nothing, eps=nothing, chi2=(0,0,0), chi3=0,
           kerr=:energy, interp=:int4, green=false)

`mats = (mx, my, mz)` are the `Material`s seen by Ex, Ey, Ez (crystal frame, diagonal tensor); their
`chi2/chi3` fields are ignored -- the nonlinear coefficients are `chi2 = (c31, c22, c33)` (normalised,
c = 2d, e.g. `chi2_norm(u, 25.0)`) and isotropic `chi3`. `mask` (host array n, 0/1 at nodes) restricts the
material (default: everywhere). `eps = (eps_x, eps_y, eps_z)` optionally supplies per-component staggered
permittivities (e.g. from `subpixel3d`) for curved/heterogeneous dielectrics with exact discrete energy.
`green = true` uses an exact skew-adjoint truncated Green's stencil for periodic compact schemes.
Default dt = 0.9/(sqrt(3) rho) h.
"""
function FDTD3D(backend, ::Type{T}, n::NTuple{3, Int}, h; scheme = :compact4, periodic = (true, true, true),
                npml = (0, 0, 0), courant = nothing, dt = nothing, mats = nothing, mask = nothing,
                eps = nothing, chi2 = (0.0, 0.0, 0.0), chi3 = 0.0, kerr = :energy, interp = :int4,
                green::Bool = false, green_tol = nothing,
                tol = (T == Float64 ? 1e-15 : 2e-7), maxit = 60) where {T}
    s = STAGGERED[scheme]
    ρ = stability_rho(s)
    dt = dt !== nothing ? dt : (courant === nothing ? 0.9 / (sqrt(3) * ρ) : courant) * h
    Z() = KA3.zeros(backend, T, n...)
    D1() = KA3.zeros(backend, T, 1, 1, 1)
    pml = ntuple(a -> !periodic[a] && npml[a] > 0, 3)
    fop = ntuple(a -> AxisOp3(backend, T, n[a], s, h, periodic[a], true), 3)
    bop = ntuple(a -> AxisOp3(backend, T, n[a], s, h, periodic[a], false), 3)
    prof(a, half) = cpml_profile(n[a], periodic[a] ? 0 : npml[a], h, dt; half = half)
    bE = ntuple(a -> todev3(backend, T, prof(a, false)[1]), 3); aE = ntuple(a -> todev3(backend, T, prof(a, false)[2]), 3)
    bH = ntuple(a -> todev3(backend, T, prof(a, true)[1]), 3);  aH = ntuple(a -> todev3(backend, T, prof(a, true)[2]), 3)
    ψH = [(pml[b] && a != b) ? Z() : D1() for a in 1:3, b in 1:3]
    ψE = [(pml[b] && a != b) ? Z() : D1() for a in 1:3, b in 1:3]
    mats = mats === nothing ? (Material(), Material(), Material()) : mats
    npa = ntuple(a -> length(mats[a].poles), 3); nda = ntuple(a -> length(mats[a].debye), 3)
    NP = max(maximum(npa), 1); ND = max(maximum(nda), 1)
    pph = zeros(4, NP, 3); dph = zeros(2, ND, 3)
    for a in 1:3
        for (p, q) in enumerate(mats[a].poles); pph[:, p, a] .= (q.a0, q.a1, q.b0, q.b1); end
        for (p, q) in enumerate(mats[a].debye); dph[:, p, a] .= (q.de, q.τ); end
    end
    Z4(m) = m == 0 ? KA3.zeros(backend, T, 1, 1, 1, 1) : KA3.zeros(backend, T, n..., m)
    P = ntuple(a -> Z4(npa[a]), 3); J = ntuple(a -> Z4(npa[a]), 3); Pd = ntuple(a -> Z4(nda[a]), 3)
    mk = todev3(backend, T, mask === nothing ? ones(n...) : mask)
    has_eps = eps !== nothing
    eps_comp = has_eps ? ntuple(a -> todev3(backend, T, eps[a]), 3) : (D1(), D1(), D1())
    nonlinear = any(!=(0), chi2) || chi3 != 0
    B = nonlinear ? (Z(), Z(), Z()) : (D1(), D1(), D1()); M = nonlinear ? (Z(), Z(), Z()) : (D1(), D1(), D1())
    E = (Z(), Z(), Z()); Eo = nonlinear ? (Z(), Z(), Z()) : (D1(), D1(), D1())
    use_green = green && s.α != 0 && all(periodic)
    if use_green
        gt = green_tol === nothing ? (T == Float64 ? 1e-14 : 1e-7) : Float64(green_tol)
        gs = _green_stencils3(s, Float64(h); tol = gt)
        if minimum(n) >= length(gs.cf)
            gcf = todev3(backend, T, gs.cf); gcb = todev3(backend, T, gs.cb)
            gc0f = gs.c0f; gc0b = gs.c0b; gnc = length(gs.cf)
        else
            use_green = false
            gcf = todev3(backend, T, zeros(1)); gcb = todev3(backend, T, zeros(1))
            gc0f = 0; gc0b = 0; gnc = 0
        end
    else
        gcf = todev3(backend, T, zeros(1)); gcb = todev3(backend, T, zeros(1))
        gc0f = 0; gc0b = 0; gnc = 0
    end
    st = FDTD3D{T, typeof(mk), typeof(P[1]), typeof(fop[1].a)}(n, T(h), T(dt), s, Tuple(periodic), pml,
        E, (Z(), Z(), Z()), (Z(), Z(), Z()), Eo, Z(), Z(), ψH, ψE, fop, bop, bE, aE, bH, aH, mk,
        has_eps, eps_comp, ntuple(a -> T(mats[a].eps_inf), 3), todev3(backend, T, pph), npa,
        todev3(backend, T, dph), nda, pph, dph, KA3.zeros(backend, T, 4, NP, 3), KA3.zeros(backend, T, 2, ND, 3),
        (zero(T), zero(T), zero(T)), T(NaN), P, J, Pd, T.(Tuple(chi2)), T(chi3), nonlinear, kerr, interp === :int4,
        B, M, tol, maxit, use_green, gcf, gcb, gc0f, gc0b, gnc, backend, 0.0, 0, 0, 0.0, 0)
    _ensure_cn!(st, st.dt)
    st
end

ncells(st::FDTD3D) = prod(st.n)

# ------------------------------------------------------------------ index helpers
@inline function wrapi(m, n, per)
    per ? (n == 1 ? 1 : (m < 1 ? m + n : (m > n ? m - n : m))) : m
end
@inline wrapg(m, n) = m < 1 ? m + n : (m > n ? m - n : m)
"f shifted by d along axis ax (periodic wrap or zero outside)."
@inline function sh3(f, i, j, k, ax, d, n, per)
    m = (ax == 1 ? i : (ax == 2 ? j : k)) + d
    m = wrapi(m, n, per)
    (1 <= m <= n) || return zero(eltype(f))
    @inbounds return ax == 1 ? f[m, j, k] : (ax == 2 ? f[i, m, k] : f[i, j, m])
end
@inline axidx(i, j, k, ax) = ax == 1 ? i : (ax == 2 ? j : k)

# ------------------------------------------------------------------ derivative kernels
# out = a*(f[m+o1]-f[m+o0]) + b*(f[m+o2]-f[m+om]);  fwd: (1,0,2,-1), bwd: (0,-1,1,-2)
@kernel function deriv3!(out, @Const(f), @Const(a), @Const(b), ax, n, per, hasb, o1, o0, o2, om)
    i, j, k = @index(Global, NTuple)
    m = axidx(i, j, k, ax)
    @inbounds begin
        v = a[m] * (sh3(f, i, j, k, ax, o1, n, per) - sh3(f, i, j, k, ax, o0, n, per))
        if hasb
            v += b[m] * (sh3(f, i, j, k, ax, o2, n, per) - sh3(f, i, j, k, ax, om, n, per))
        end
        out[i, j, k] = v
    end
end
# Thomas + Sherman–Morrison along axis ax, one work-item per line (p, q = the two other indices)
@inline lidx(ax, m, p, q) = ax == 1 ? (m, p, q) : (ax == 2 ? (p, m, q) : (p, q, m))
@kernel function tri3!(d, @Const(lo), @Const(cp), @Const(inv), @Const(z), ax, n, cyc, vn, den)
    p, q = @index(Global, NTuple)
    @inbounds begin
        I = lidx(ax, 1, p, q)
        prev = d[I...] * inv[1]; d[I...] = prev
        for m in 2:n
            I = lidx(ax, m, p, q)
            prev = (d[I...] - lo[m] * prev) * inv[m]; d[I...] = prev
        end
        for m in n-1:-1:1
            I = lidx(ax, m, p, q)
            prev = d[I...] - cp[m] * prev; d[I...] = prev
        end
        if cyc
            I1 = lidx(ax, 1, p, q); In = lidx(ax, n, p, q)
            s = (d[I1...] + vn * d[In...]) / den
            for m in 1:n
                I = lidx(ax, m, p, q)
                d[I...] -= s * z[m]
            end
        end
    end
end
# Axis-specialized fused deriv + Thomas + Sherman-Morrison GPU kernels (halves compact4/6 memory traffic)
@kernel function dx_tri3!(d, @Const(f), @Const(a), @Const(b), hasb, @Const(lo), @Const(cp), @Const(inv), @Const(z),
                          n, per, cyc, vn, den, o1, o0, o2, om)
    j, k = @index(Global, NTuple)
    @inbounds begin
        prev = zero(eltype(d))
        for i in 1:n
            r = a[i] * (sh3(f, i, j, k, 1, o1, n, per) - sh3(f, i, j, k, 1, o0, n, per))
            if hasb
                r += b[i] * (sh3(f, i, j, k, 1, o2, n, per) - sh3(f, i, j, k, 1, om, n, per))
            end
            prev = i == 1 ? r * inv[1] : (r - lo[i] * prev) * inv[i]
            d[i, j, k] = prev
        end
        for i in n-1:-1:1
            prev = d[i, j, k] - cp[i] * prev; d[i, j, k] = prev
        end
        if cyc
            s = (d[1, j, k] + vn * d[n, j, k]) / den
            for i in 1:n; d[i, j, k] -= s * z[i]; end
        end
    end
end
@kernel function dy_tri3!(d, @Const(f), @Const(a), @Const(b), hasb, @Const(lo), @Const(cp), @Const(inv), @Const(z),
                          n, per, cyc, vn, den, o1, o0, o2, om)
    i, k = @index(Global, NTuple)
    @inbounds begin
        prev = zero(eltype(d))
        for j in 1:n
            r = a[j] * (sh3(f, i, j, k, 2, o1, n, per) - sh3(f, i, j, k, 2, o0, n, per))
            if hasb
                r += b[j] * (sh3(f, i, j, k, 2, o2, n, per) - sh3(f, i, j, k, 2, om, n, per))
            end
            prev = j == 1 ? r * inv[1] : (r - lo[j] * prev) * inv[j]
            d[i, j, k] = prev
        end
        for j in n-1:-1:1
            prev = d[i, j, k] - cp[j] * prev; d[i, j, k] = prev
        end
        if cyc
            s = (d[i, 1, k] + vn * d[i, n, k]) / den
            for j in 1:n; d[i, j, k] -= s * z[j]; end
        end
    end
end
@kernel function dz_tri3!(d, @Const(f), @Const(a), @Const(b), hasb, @Const(lo), @Const(cp), @Const(inv), @Const(z),
                          n, per, cyc, vn, den, o1, o0, o2, om)
    i, j = @index(Global, NTuple)
    @inbounds begin
        prev = zero(eltype(d))
        for k in 1:n
            r = a[k] * (sh3(f, i, j, k, 3, o1, n, per) - sh3(f, i, j, k, 3, o0, n, per))
            if hasb
                r += b[k] * (sh3(f, i, j, k, 3, o2, n, per) - sh3(f, i, j, k, 3, om, n, per))
            end
            prev = k == 1 ? r * inv[1] : (r - lo[k] * prev) * inv[k]
            d[i, j, k] = prev
        end
        for k in n-1:-1:1
            prev = d[i, j, k] - cp[k] * prev; d[i, j, k] = prev
        end
        if cyc
            s = (d[i, j, 1] + vn * d[i, j, n]) / den
            for k in 1:n; d[i, j, k] -= s * z[k]; end
        end
    end
end

# out (+)= s * ((wA + psiA) - (wB + psiB)),  CPML recursion psi = b psi + a w along the derivative axis
@kernel function combine3!(out, @Const(wA), @Const(wB), ψA, ψB, @Const(bA), @Const(aA), @Const(bB), @Const(aB),
                           axA, axB, pmlA, pmlB, s, acc)
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        dA = wA[i, j, k]
        if pmlA
            m = axidx(i, j, k, axA); p = bA[m] * ψA[i, j, k] + aA[m] * dA; ψA[i, j, k] = p; dA += p
        end
        dB = wB[i, j, k]
        if pmlB
            m = axidx(i, j, k, axB); p = bB[m] * ψB[i, j, k] + aB[m] * dB; ψB[i, j, k] = p; dB += p
        end
        v = s * (dA - dB)
        if acc
            out[i, j, k] += v
        else
            out[i, j, k] = v
        end
    end
end

# Fused single-kernel explicit H and E updates for yee2 / exp4 (zero wA, wB, dD traffic!)
@inline function _cpml_apply!(ψ, b, a, d, m, on, i, j, k)
    @inbounds if on && (a[m] != zero(d) || b[m] != zero(d))
        p = b[m] * ψ[i, j, k] + a[m] * d; ψ[i, j, k] = p; return d + p
    end
    d
end
@kernel function updH_expl3!(H1, H2, H3, @Const(E1), @Const(E2), @Const(E3),
                             ψ12, ψ13, ψ23, ψ21, ψ31, ψ32,
                             @Const(b1), @Const(a1), @Const(b2), @Const(a2), @Const(b3), @Const(a3),
                             @Const(fa1), @Const(fb1), @Const(fa2), @Const(fb2), @Const(fa3), @Const(fb3),
                             hasb, n1, n2, n3, p1, p2, p3, pm1, pm2, pm3, dt)
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        e1 = E1[i, j, k]; e2 = E2[i, j, k]; e3 = E3[i, j, k]
        dyE3 = fa2[j] * (sh3(E3, i, j, k, 2, 1, n2, p2) - e3)
        dzE2 = fa3[k] * (sh3(E2, i, j, k, 3, 1, n3, p3) - e2)
        dzE1 = fa3[k] * (sh3(E1, i, j, k, 3, 1, n3, p3) - e1)
        dxE3 = fa1[i] * (sh3(E3, i, j, k, 1, 1, n1, p1) - e3)
        dxE2 = fa1[i] * (sh3(E2, i, j, k, 1, 1, n1, p1) - e2)
        dyE1 = fa2[j] * (sh3(E1, i, j, k, 2, 1, n2, p2) - e1)
        if hasb
            dyE3 += fb2[j] * (sh3(E3, i, j, k, 2, 2, n2, p2) - sh3(E3, i, j, k, 2, -1, n2, p2))
            dzE2 += fb3[k] * (sh3(E2, i, j, k, 3, 2, n3, p3) - sh3(E2, i, j, k, 3, -1, n3, p3))
            dzE1 += fb3[k] * (sh3(E1, i, j, k, 3, 2, n3, p3) - sh3(E1, i, j, k, 3, -1, n3, p3))
            dxE3 += fb1[i] * (sh3(E3, i, j, k, 1, 2, n1, p1) - sh3(E3, i, j, k, 1, -1, n1, p1))
            dxE2 += fb1[i] * (sh3(E2, i, j, k, 1, 2, n1, p1) - sh3(E2, i, j, k, 1, -1, n1, p1))
            dyE1 += fb2[j] * (sh3(E1, i, j, k, 2, 2, n2, p2) - sh3(E1, i, j, k, 2, -1, n2, p2))
        end
        dyE3 = _cpml_apply!(ψ12, b2, a2, dyE3, j, pm2, i, j, k)
        dzE2 = _cpml_apply!(ψ13, b3, a3, dzE2, k, pm3, i, j, k)
        dzE1 = _cpml_apply!(ψ23, b3, a3, dzE1, k, pm3, i, j, k)
        dxE3 = _cpml_apply!(ψ21, b1, a1, dxE3, i, pm1, i, j, k)
        dxE2 = _cpml_apply!(ψ31, b1, a1, dxE2, i, pm1, i, j, k)
        dyE1 = _cpml_apply!(ψ32, b2, a2, dyE1, j, pm2, i, j, k)
        H1[i, j, k] -= dt * (dyE3 - dzE2)
        H2[i, j, k] -= dt * (dzE1 - dxE3)
        H3[i, j, k] -= dt * (dxE2 - dyE1)
    end
end
@kernel function curlH_expl3!(D1, D2, D3, @Const(H1), @Const(H2), @Const(H3),
                              ψ12, ψ13, ψ23, ψ21, ψ31, ψ32,
                              @Const(b1), @Const(a1), @Const(b2), @Const(a2), @Const(b3), @Const(a3),
                              @Const(ba1), @Const(bb1), @Const(ba2), @Const(bb2), @Const(ba3), @Const(bb3),
                              hasb, n1, n2, n3, p1, p2, p3, pm1, pm2, pm3, dt)
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        h1 = H1[i, j, k]; h2 = H2[i, j, k]; h3 = H3[i, j, k]
        dyH3 = ba2[j] * (h3 - sh3(H3, i, j, k, 2, -1, n2, p2))
        dzH2 = ba3[k] * (h2 - sh3(H2, i, j, k, 3, -1, n3, p3))
        dzH1 = ba3[k] * (h1 - sh3(H1, i, j, k, 3, -1, n3, p3))
        dxH3 = ba1[i] * (h3 - sh3(H3, i, j, k, 1, -1, n1, p1))
        dxH2 = ba1[i] * (h2 - sh3(H2, i, j, k, 1, -1, n1, p1))
        dyH1 = ba2[j] * (h1 - sh3(H1, i, j, k, 2, -1, n2, p2))
        if hasb
            dyH3 += bb2[j] * (sh3(H3, i, j, k, 2, 1, n2, p2) - sh3(H3, i, j, k, 2, -2, n2, p2))
            dzH2 += bb3[k] * (sh3(H2, i, j, k, 3, 1, n3, p3) - sh3(H2, i, j, k, 3, -2, n3, p3))
            dzH1 += bb3[k] * (sh3(H1, i, j, k, 3, 1, n3, p3) - sh3(H1, i, j, k, 3, -2, n3, p3))
            dxH3 += bb1[i] * (sh3(H3, i, j, k, 1, 1, n1, p1) - sh3(H3, i, j, k, 1, -2, n1, p1))
            dxH2 += bb1[i] * (sh3(H2, i, j, k, 1, 1, n1, p1) - sh3(H2, i, j, k, 1, -2, n1, p1))
            dyH1 += bb2[j] * (sh3(H1, i, j, k, 2, 1, n2, p2) - sh3(H1, i, j, k, 2, -2, n2, p2))
        end
        dyH3 = _cpml_apply!(ψ12, b2, a2, dyH3, j, pm2, i, j, k)
        dzH2 = _cpml_apply!(ψ13, b3, a3, dzH2, k, pm3, i, j, k)
        dzH1 = _cpml_apply!(ψ23, b3, a3, dzH1, k, pm3, i, j, k)
        dxH3 = _cpml_apply!(ψ21, b1, a1, dxH3, i, pm1, i, j, k)
        dxH2 = _cpml_apply!(ψ31, b1, a1, dxH2, i, pm1, i, j, k)
        dyH1 = _cpml_apply!(ψ32, b2, a2, dyH1, j, pm2, i, j, k)
        D1[i, j, k] = dt * (dyH3 - dzH2)
        D2[i, j, k] = dt * (dzH1 - dxH3)
        D3[i, j, k] = dt * (dxH2 - dyH1)
    end
end
@inline function _gst_x(F, i, j, k, c, c0, nc, nx)
    acc = zero(eltype(F))
    @inbounds for t in 1:nc
        acc += c[t] * F[wrapg(i + c0 + t - 1, nx), j, k]
    end
    acc
end
@inline function _gst_y(F, i, j, k, c, c0, nc, ny)
    acc = zero(eltype(F))
    @inbounds for t in 1:nc
        acc += c[t] * F[i, wrapg(j + c0 + t - 1, ny), k]
    end
    acc
end
@inline function _gst_z(F, i, j, k, c, c0, nc, nz)
    acc = zero(eltype(F))
    @inbounds for t in 1:nc
        acc += c[t] * F[i, j, wrapg(k + c0 + t - 1, nz)]
    end
    acc
end
@kernel function updH_green3!(H1, H2, H3, @Const(E1), @Const(E2), @Const(E3), @Const(cf), c0, nc, n1, n2, n3, dt)
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        H1[i, j, k] -= dt * (_gst_y(E3, i, j, k, cf, c0, nc, n2) - _gst_z(E2, i, j, k, cf, c0, nc, n3))
        H2[i, j, k] -= dt * (_gst_z(E1, i, j, k, cf, c0, nc, n3) - _gst_x(E3, i, j, k, cf, c0, nc, n1))
        H3[i, j, k] -= dt * (_gst_x(E2, i, j, k, cf, c0, nc, n1) - _gst_y(E1, i, j, k, cf, c0, nc, n2))
    end
end
@kernel function curlH_green3!(D1, D2, D3, @Const(H1), @Const(H2), @Const(H3), @Const(cb), c0, nc, n1, n2, n3, dt)
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        D1[i, j, k] = dt * (_gst_y(H3, i, j, k, cb, c0, nc, n2) - _gst_z(H2, i, j, k, cb, c0, nc, n3))
        D2[i, j, k] = dt * (_gst_z(H1, i, j, k, cb, c0, nc, n3) - _gst_x(H3, i, j, k, cb, c0, nc, n1))
        D3[i, j, k] = dt * (_gst_x(H2, i, j, k, cb, c0, nc, n1) - _gst_y(H1, i, j, k, cb, c0, nc, n2))
    end
end

# ------------------------------------------------------------------ constitutive kernels
# Pre-divided CN pole coefficients (eliminates all floating-point divisions inside 3D ADE kernels!)
@inline function _pole_cn(a0, a1, b0, b1, dt)
    q = 1 + dt * b1 / 2 + dt * dt * b0 / 4
    jk = (dt * a0 / 2 + a1) / q
    ((2 - q) / q, dt * b0 / q, (dt * a0 / 2 - a1) / q, jk)
end
function _ensure_cn!(st::FDTD3D{T}, dt::T) where {T}
    dt == st.cn_dt && return st
    dtf = Float64(dt); hh = dtf / 2
    NP = size(st.pph, 2); ND = size(st.dph, 2)
    pcnh = zeros(T, 4, NP, 3); dcnh = zeros(T, 2, ND, 3)
    kl = zeros(T, 3)
    for ax in 1:3
        ka = 0.0
        for p in 1:st.npa[ax]
            a0 = st.pph[1, p, ax]; a1 = st.pph[2, p, ax]; b0 = st.pph[3, p, ax]; b1 = st.pph[4, p, ax]
            cJ, cP, cE0, cE1 = _pole_cn(a0, a1, b0, b1, dtf)
            pcnh[1, p, ax] = T(cJ); pcnh[2, p, ax] = T(cP); pcnh[3, p, ax] = T(cE0); pcnh[4, p, ax] = T(cE1)
            ka += hh * cE1
        end
        for p in 1:st.nda[ax]
            de = st.dph[1, p, ax]; τ = st.dph[2, p, ax]
            r = (τ - hh) / (τ + hh); g = hh * de / (τ + hh)
            dcnh[1, p, ax] = T(r); dcnh[2, p, ax] = T(g)
            ka += g
        end
        kl[ax] = T(ka)
    end
    copyto!(st.pcn, pcnh); copyto!(st.dcn, dcnh)
    st.k_lin = (kl[1], kl[2], kl[3]); st.cn_dt = dt
    st
end
"(Pold - c, k) of the linear ADE part for component ax at (i,j,k), division-free via precomputed pcn/dcn."
@inline function lin_pmc_k(P, J, Pd, pcn, dcn, np, nd, ax, hh, i, j, k, Eo)
    pmc = zero(Eo); kk = zero(Eo)
    @inbounds for p in 1:np
        Pn = P[i, j, k, p]; Jn = J[i, j, k, p]
        jc = Jn * pcn[1, p, ax] - Pn * pcn[2, p, ax] + Eo * pcn[3, p, ax]
        pmc -= hh * (Jn + jc)
        kk += hh * pcn[4, p, ax]
    end
    @inbounds for p in 1:nd
        Pn = Pd[i, j, k, p]
        r = dcn[1, p, ax]; g = dcn[2, p, ax]
        pmc += (one(Eo) - r) * Pn - g * Eo
        kk += g
    end
    pmc, kk
end
@inline function ade_update!(P, J, Pd, pcn, dcn, np, nd, ax, hh, i, j, k, Eo, En)
    @inbounds for p in 1:np
        Jo = J[i, j, k, p]; Po = P[i, j, k, p]
        Jn = Jo * pcn[1, p, ax] - Po * pcn[2, p, ax] + Eo * pcn[3, p, ax] + En * pcn[4, p, ax]
        P[i, j, k, p] = Po + hh * (Jo + Jn); J[i, j, k, p] = Jn
    end
    @inbounds for p in 1:nd
        Pd[i, j, k, p] = dcn[1, p, ax] * Pd[i, j, k, p] + dcn[2, p, ax] * (Eo + En)
    end
end

# NOTE: kernels call per-component @inline helpers with explicit arrays (no ternary selection of
# array arguments: the KA 0.10 CPU (POCL/SPIR-V) backend rejects pointer selects).
@inline function lin_comp_val!(E, dd, P, J, Pd, inside, has_eps, epsc, pcn, dcn, np, nd, ε, ax, hh, i, j, k)
    @inbounds begin
        Eo = E[i, j, k]
        εloc = has_eps ? epsc[i, j, k] : (inside ? ε : one(Eo))
        if inside && (np > 0 || nd > 0)
            pmc, kk = lin_pmc_k(P, J, Pd, pcn, dcn, np, nd, ax, hh, i, j, k, Eo)
            En = (dd + εloc * Eo + pmc) / (εloc + kk)
            E[i, j, k] = En
            ade_update!(P, J, Pd, pcn, dcn, np, nd, ax, hh, i, j, k, Eo, En)
        else
            E[i, j, k] = Eo + dd / εloc
        end
    end
end
@inline function lin_comp!(E, dD, P, J, Pd, inside, has_eps, epsc, pcn, dcn, np, nd, ε, ax, hh, i, j, k)
    @inbounds lin_comp_val!(E, dD[i, j, k], P, J, Pd, inside, has_eps, epsc, pcn, dcn, np, nd, ε, ax, hh, i, j, k)
end
"linear constitutive solve + ADE update (no nonlinearity), one pass."
@kernel function constit_lin!(E1, E2, E3, @Const(D1), @Const(D2), @Const(D3), P1, P2, P3, J1, J2, J3, Q1, Q2, Q3,
                              @Const(mask), has_eps, @Const(ec1), @Const(ec2), @Const(ec3),
                              @Const(pcn), @Const(dcn), np1, np2, np3, nd1, nd2, nd3, e1, e2, e3, hh)
    i, j, k = @index(Global, NTuple)
    @inbounds inside = mask[i, j, k] != 0
    lin_comp!(E1, D1, P1, J1, Q1, inside, has_eps, ec1, pcn, dcn, np1, nd1, e1, 1, hh, i, j, k)
    lin_comp!(E2, D2, P2, J2, Q2, inside, has_eps, ec2, pcn, dcn, np2, nd2, e2, 2, hh, i, j, k)
    lin_comp!(E3, D3, P3, J3, Q3, inside, has_eps, ec3, pcn, dcn, np3, nd3, e3, 3, hh, i, j, k)
end
"Fused explicit curl_H + linear constitutive + ADE update (zero wA, wB, dD traffic)."
@kernel function updE_lin_expl3!(E1, E2, E3, @Const(H1), @Const(H2), @Const(H3),
                                 P1, P2, P3, J1, J2, J3, Q1, Q2, Q3,
                                 ψ12, ψ13, ψ23, ψ21, ψ31, ψ32,
                                 @Const(b1), @Const(a1), @Const(b2), @Const(a2), @Const(b3), @Const(a3),
                                 @Const(ba1), @Const(bb1), @Const(ba2), @Const(bb2), @Const(ba3), @Const(bb3),
                                 hasb, n1, n2, n3, p1, p2, p3, pm1, pm2, pm3,
                                 @Const(mask), has_eps, @Const(ec1), @Const(ec2), @Const(ec3),
                                 @Const(pcn), @Const(dcn), np1, np2, np3, nd1, nd2, nd3, e1, e2, e3, dt)
    i, j, k = @index(Global, NTuple)
    hh = dt / 2
    @inbounds begin
        h1 = H1[i, j, k]; h2 = H2[i, j, k]; h3 = H3[i, j, k]
        dyH3 = ba2[j] * (h3 - sh3(H3, i, j, k, 2, -1, n2, p2))
        dzH2 = ba3[k] * (h2 - sh3(H2, i, j, k, 3, -1, n3, p3))
        dzH1 = ba3[k] * (h1 - sh3(H1, i, j, k, 3, -1, n3, p3))
        dxH3 = ba1[i] * (h3 - sh3(H3, i, j, k, 1, -1, n1, p1))
        dxH2 = ba1[i] * (h2 - sh3(H2, i, j, k, 1, -1, n1, p1))
        dyH1 = ba2[j] * (h1 - sh3(H1, i, j, k, 2, -1, n2, p2))
        if hasb
            dyH3 += bb2[j] * (sh3(H3, i, j, k, 2, 1, n2, p2) - sh3(H3, i, j, k, 2, -2, n2, p2))
            dzH2 += bb3[k] * (sh3(H2, i, j, k, 3, 1, n3, p3) - sh3(H2, i, j, k, 3, -2, n3, p3))
            dzH1 += bb3[k] * (sh3(H1, i, j, k, 3, 1, n3, p3) - sh3(H1, i, j, k, 3, -2, n3, p3))
            dxH3 += bb1[i] * (sh3(H3, i, j, k, 1, 1, n1, p1) - sh3(H3, i, j, k, 1, -2, n1, p1))
            dxH2 += bb1[i] * (sh3(H2, i, j, k, 1, 1, n1, p1) - sh3(H2, i, j, k, 1, -2, n1, p1))
            dyH1 += bb2[j] * (sh3(H1, i, j, k, 2, 1, n2, p2) - sh3(H1, i, j, k, 2, -2, n2, p2))
        end
        dyH3 = _cpml_apply!(ψ12, b2, a2, dyH3, j, pm2, i, j, k)
        dzH2 = _cpml_apply!(ψ13, b3, a3, dzH2, k, pm3, i, j, k)
        dzH1 = _cpml_apply!(ψ23, b3, a3, dzH1, k, pm3, i, j, k)
        dxH3 = _cpml_apply!(ψ21, b1, a1, dxH3, i, pm1, i, j, k)
        dxH2 = _cpml_apply!(ψ31, b1, a1, dxH2, i, pm1, i, j, k)
        dyH1 = _cpml_apply!(ψ32, b2, a2, dyH1, j, pm2, i, j, k)
        inside = mask[i, j, k] != 0
        lin_comp_val!(E1, dt * (dyH3 - dzH2), P1, J1, Q1, inside, has_eps, ec1, pcn, dcn, np1, nd1, e1, 1, hh, i, j, k)
        lin_comp_val!(E2, dt * (dzH1 - dxH3), P2, J2, Q2, inside, has_eps, ec2, pcn, dcn, np2, nd2, e2, 2, hh, i, j, k)
        lin_comp_val!(E3, dt * (dxH2 - dyH1), P3, J3, Q3, inside, has_eps, ec3, pcn, dcn, np3, nd3, e3, 3, hh, i, j, k)
    end
end
@kernel function updE_lin_green3!(E1, E2, E3, @Const(H1), @Const(H2), @Const(H3),
                                  P1, P2, P3, J1, J2, J3, Q1, Q2, Q3,
                                  @Const(cb), c0, nc, n1, n2, n3,
                                  @Const(mask), has_eps, @Const(ec1), @Const(ec2), @Const(ec3),
                                  @Const(pcn), @Const(dcn), np1, np2, np3, nd1, nd2, nd3, e1, e2, e3, dt)
    i, j, k = @index(Global, NTuple)
    hh = dt / 2
    @inbounds begin
        dd1 = dt * (_gst_y(H3, i, j, k, cb, c0, nc, n2) - _gst_z(H2, i, j, k, cb, c0, nc, n3))
        dd2 = dt * (_gst_z(H1, i, j, k, cb, c0, nc, n3) - _gst_x(H3, i, j, k, cb, c0, nc, n1))
        dd3 = dt * (_gst_x(H2, i, j, k, cb, c0, nc, n1) - _gst_y(H1, i, j, k, cb, c0, nc, n2))
        inside = mask[i, j, k] != 0
        lin_comp_val!(E1, dd1, P1, J1, Q1, inside, has_eps, ec1, pcn, dcn, np1, nd1, e1, 1, hh, i, j, k)
        lin_comp_val!(E2, dd2, P2, J2, Q2, inside, has_eps, ec2, pcn, dcn, np2, nd2, e2, 2, hh, i, j, k)
        lin_comp_val!(E3, dd3, P3, J3, Q3, inside, has_eps, ec3, pcn, dcn, np3, nd3, e3, 3, hh, i, j, k)
    end
end

# node interpolation a = I E:  component ax at node m uses E[m-1], E[m] (avg2) or E[m-2..m+1] (int4)
@inline function interp_node(E, i, j, k, ax, n, per, int4)
    if int4
        T = eltype(E)
        return (T(9) * (sh3(E, i, j, k, ax, -1, n, per) + sh3(E, i, j, k, ax, 0, n, per)) -
                (sh3(E, i, j, k, ax, -2, n, per) + sh3(E, i, j, k, ax, 1, n, per))) / T(16)
    else
        return (sh3(E, i, j, k, ax, -1, n, per) + sh3(E, i, j, k, ax, 0, n, per)) / 2
    end
end
# transpose: component ax at index m receives M[m+1], M[m] (avg2) or M[m+2..m-1]
@inline function interpT_comp(M, i, j, k, ax, n, per, int4)
    if int4
        T = eltype(M)
        return (T(9) * (sh3(M, i, j, k, ax, 1, n, per) + sh3(M, i, j, k, ax, 0, n, per)) -
                (sh3(M, i, j, k, ax, 2, n, per) + sh3(M, i, j, k, ax, -1, n, per))) / T(16)
    else
        return (sh3(M, i, j, k, ax, 1, n, per) + sh3(M, i, j, k, ax, 0, n, per)) / 2
    end
end
"node nonlinear law M(a; b) (mask applied). mode: 0 pointwise / no correction, 1 energy-Kerr correction."
@inline function node_law(ax, ay, az, bx, by, bz, c31, c22, c33, chi3, corr)
    s = ax * ax + ay * ay + az * az
    mx = 2c31 * ax * az - 2c22 * ax * ay + chi3 * s * ax
    my = -c22 * ax * ax + c22 * ay * ay + 2c31 * ay * az + chi3 * s * ay
    mz = c31 * (ax * ax + ay * ay) + c33 * az * az + chi3 * s * az
    if corr
        dx = ax - bx; dy = ay - by; dz = az - bz
        w = chi3 / 2 * (dx * dx + dy * dy + dz * dz)
        mx += w * dx; my += w * dy; mz += w * dz
    end
    mx, my, mz
end
"Diagonal Jacobian dM_c/da_c of node_law for local Newton preconditioning."
@inline function node_law_diag(ax, ay, az, bx, by, bz, c31, c22, c33, chi3, corr)
    s = ax * ax + ay * ay + az * az
    jx = 2c31 * az - 2c22 * ay + chi3 * (s + 2ax * ax)
    jy = 2c22 * ay + 2c31 * az + chi3 * (s + 2ay * ay)
    jz = 2c33 * az + chi3 * (s + 2az * az)
    if corr
        dx = ax - bx; dy = ay - by; dz = az - bz
        ds = dx * dx + dy * dy + dz * dz
        jx += chi3 / 2 * (ds + 2dx * dx)
        jy += chi3 / 2 * (ds + 2dy * dy)
        jz += chi3 / 2 * (ds + 2dz * dz)
    end
    jx, jy, jz
end
@kernel function interp_nodes!(B1, B2, B3, @Const(E1), @Const(E2), @Const(E3), n1, n2, n3, p1, p2, p3, int4)
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        B1[i, j, k] = interp_node(E1, i, j, k, 1, n1, p1, int4)
        B2[i, j, k] = interp_node(E2, i, j, k, 2, n2, p2, int4)
        B3[i, j, k] = interp_node(E3, i, j, k, 3, n3, p3, int4)
    end
end
@kernel function nl_nodes!(M1, M2, M3, @Const(E1), @Const(E2), @Const(E3), @Const(B1), @Const(B2), @Const(B3),
                           @Const(mask), n1, n2, n3, p1, p2, p3, int4, c31, c22, c33, chi3, corr)
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        ax = interp_node(E1, i, j, k, 1, n1, p1, int4)
        ay = interp_node(E2, i, j, k, 2, n2, p2, int4)
        az = interp_node(E3, i, j, k, 3, n3, p3, int4)
        mx, my, mz = node_law(ax, ay, az, B1[i, j, k], B2[i, j, k], B3[i, j, k], c31, c22, c33, chi3, corr)
        μ = mask[i, j, k]
        M1[i, j, k] = μ * mx; M2[i, j, k] = μ * my; M3[i, j, k] = μ * mz
    end
end
@inline function rhs_comp!(dD, Eo, E, M, P, J, Pd, inside, has_eps, epsc, pcn, dcn, np, nd, ε, ax, hh, n, per, int4, i, j, k)
    @inbounds begin
        e = E[i, j, k]; Eo[i, j, k] = e
        εloc = has_eps ? epsc[i, j, k] : (inside ? ε : one(e))
        q = dD[i, j, k] + interpT_comp(M, i, j, k, ax, n, per, int4)
        if inside && (np > 0 || nd > 0)
            pmc, _ = lin_pmc_k(P, J, Pd, pcn, dcn, np, nd, ax, hh, i, j, k, e)
            q += εloc * e + pmc
        else
            q += εloc * e
        end
        dD[i, j, k] = q
    end
end
"Q = dD + eps E^n + P^n - c + I^T M0(I E^n)  (overwrites dD), saves E^n."
@kernel function nl_rhs!(D1, D2, D3, Eo1, Eo2, Eo3, @Const(E1), @Const(E2), @Const(E3), @Const(M1), @Const(M2), @Const(M3),
                         @Const(P1), @Const(P2), @Const(P3), @Const(J1), @Const(J2), @Const(J3), @Const(Q1), @Const(Q2), @Const(Q3),
                         @Const(mask), has_eps, @Const(ec1), @Const(ec2), @Const(ec3),
                         @Const(pcn), @Const(dcn), np1, np2, np3, nd1, nd2, nd3, e1, e2, e3, hh,
                         n1, n2, n3, p1, p2, p3, int4)
    i, j, k = @index(Global, NTuple)
    @inbounds inside = mask[i, j, k] != 0
    rhs_comp!(D1, Eo1, E1, M1, P1, J1, Q1, inside, has_eps, ec1, pcn, dcn, np1, nd1, e1, 1, hh, n1, p1, int4, i, j, k)
    rhs_comp!(D2, Eo2, E2, M2, P2, J2, Q2, inside, has_eps, ec2, pcn, dcn, np2, nd2, e2, 2, hh, n2, p2, int4, i, j, k)
    rhs_comp!(D3, Eo3, E3, M3, P3, J3, Q3, inside, has_eps, ec3, pcn, dcn, np3, nd3, e3, 3, hh, n3, p3, int4, i, j, k)
end
@inline function iter_comp!(E, Q, M, dg, ax, n, per, int4, i, j, k)
    @inbounds begin
        en = (Q[i, j, k] - interpT_comp(M, i, j, k, ax, n, per, int4)) / dg
        d = abs(en - E[i, j, k]); E[i, j, k] = en; return d
    end
end
"One precomputed-diagonal Picard sweep (zero redundant ADE pole evaluations inside the loop)."
@kernel function nl_iter!(E1, E2, E3, res, @Const(D1), @Const(D2), @Const(D3), @Const(M1), @Const(M2), @Const(M3),
                          @Const(mask), has_eps, @Const(ec1), @Const(ec2), @Const(ec3),
                          k1, k2, k3, e1, e2, e3, n1, n2, n3, p1, p2, p3, int4)
    i, j, k = @index(Global, NTuple)
    T = eltype(E1)
    @inbounds begin
        inside = mask[i, j, k] != 0
        dg1 = (has_eps ? ec1[i, j, k] : (inside ? e1 : one(T))) + (inside ? k1 : zero(T))
        dg2 = (has_eps ? ec2[i, j, k] : (inside ? e2 : one(T))) + (inside ? k2 : zero(T))
        dg3 = (has_eps ? ec3[i, j, k] : (inside ? e3 : one(T))) + (inside ? k3 : zero(T))
        r1 = iter_comp!(E1, D1, M1, dg1, 1, n1, p1, int4, i, j, k)
        r2 = iter_comp!(E2, D2, M2, dg2, 2, n2, p2, int4, i, j, k)
        r3 = iter_comp!(E3, D3, M3, dg3, 3, n3, p3, int4, i, j, k)
        res[i, j, k] = max(r1, r2, r3)
    end
end
@kernel function ade_all!(@Const(E1), @Const(E2), @Const(E3), @Const(Eo1), @Const(Eo2), @Const(Eo3), P1, P2, P3, J1, J2, J3,
                          Q1, Q2, Q3, @Const(mask), @Const(pcn), @Const(dcn), np1, np2, np3, nd1, nd2, nd3, hh)
    i, j, k = @index(Global, NTuple)
    @inbounds if mask[i, j, k] != 0
        ade_update!(P1, J1, Q1, pcn, dcn, np1, nd1, 1, hh, i, j, k, Eo1[i, j, k], E1[i, j, k])
        ade_update!(P2, J2, Q2, pcn, dcn, np2, nd2, 2, hh, i, j, k, Eo2[i, j, k], E2[i, j, k])
        ade_update!(P3, J3, Q3, pcn, dcn, np3, nd3, 3, hh, i, j, k, Eo3[i, j, k], E3[i, j, k])
    end
end

# ------------------------------------------------------------------ fused split-curl compact 3D kernels (CPU+GPU portable!)
# Cuts 3D compact4/compact6 from 31 kernels/step -> 6 kernels/step, using wA/wB only as Thomas scratch!
@kernel function updH_cx3!(H2, H3, w2, w3, @Const(E2), @Const(E3), ψ21, ψ31, @Const(b1), @Const(a1),
                           @Const(a), @Const(b), hasb, @Const(lo), @Const(cp), @Const(inv), @Const(z),
                           nx, p1, cyc, vn, den, pm1, dt)
    j, k = @index(Global, NTuple)
    @inbounds begin
        p2 = zero(eltype(w2)); p3 = zero(eltype(w3))
        for i in 1:nx
            ai = a[i]
            r2 = ai * (sh3(E2, i, j, k, 1, 1, nx, p1) - E2[i, j, k])
            r3 = ai * (sh3(E3, i, j, k, 1, 1, nx, p1) - E3[i, j, k])
            if hasb
                bi = b[i]
                r2 += bi * (sh3(E2, i, j, k, 1, 2, nx, p1) - sh3(E2, i, j, k, 1, -1, nx, p1))
                r3 += bi * (sh3(E3, i, j, k, 1, 2, nx, p1) - sh3(E3, i, j, k, 1, -1, nx, p1))
            end
            p2 = i == 1 ? r2 * inv[1] : (r2 - lo[i] * p2) * inv[i]; w2[i, j, k] = p2
            p3 = i == 1 ? r3 * inv[1] : (r3 - lo[i] * p3) * inv[i]; w3[i, j, k] = p3
        end
        if !cyc
            d3 = _cpml_apply!(ψ21, b1, a1, p3, nx, pm1, nx, j, k)
            d2 = _cpml_apply!(ψ31, b1, a1, p2, nx, pm1, nx, j, k)
            H2[nx, j, k] += dt * d3; H3[nx, j, k] -= dt * d2
            for i in nx-1:-1:1
                cpi = cp[i]; p2 = w2[i, j, k] - cpi * p2; p3 = w3[i, j, k] - cpi * p3
                d3 = _cpml_apply!(ψ21, b1, a1, p3, i, pm1, i, j, k)
                d2 = _cpml_apply!(ψ31, b1, a1, p2, i, pm1, i, j, k)
                H2[i, j, k] += dt * d3; H3[i, j, k] -= dt * d2
            end
        else
            for i in nx-1:-1:1
                cpi = cp[i]
                p2 = w2[i, j, k] - cpi * p2; w2[i, j, k] = p2
                p3 = w3[i, j, k] - cpi * p3; w3[i, j, k] = p3
            end
            s2 = (w2[1, j, k] + vn * w2[nx, j, k]) / den
            s3 = (w3[1, j, k] + vn * w3[nx, j, k]) / den
            for i in 1:nx
                zi = z[i]
                d3 = _cpml_apply!(ψ21, b1, a1, w3[i, j, k] - s3 * zi, i, pm1, i, j, k)
                d2 = _cpml_apply!(ψ31, b1, a1, w2[i, j, k] - s2 * zi, i, pm1, i, j, k)
                H2[i, j, k] += dt * d3; H3[i, j, k] -= dt * d2
            end
        end
    end
end
@kernel function updH_cy3!(H1, H3, w3, w1, @Const(E3), @Const(E1), ψ12, ψ32, @Const(b2), @Const(a2),
                           @Const(a), @Const(b), hasb, @Const(lo), @Const(cp), @Const(inv), @Const(z),
                           ny, p2, cyc, vn, den, pm2, dt)
    i, k = @index(Global, NTuple)
    @inbounds begin
        p3 = zero(eltype(w3)); p1 = zero(eltype(w1))
        for j in 1:ny
            aj = a[j]
            r3 = aj * (sh3(E3, i, j, k, 2, 1, ny, p2) - E3[i, j, k])
            r1 = aj * (sh3(E1, i, j, k, 2, 1, ny, p2) - E1[i, j, k])
            if hasb
                bj = b[j]
                r3 += bj * (sh3(E3, i, j, k, 2, 2, ny, p2) - sh3(E3, i, j, k, 2, -1, ny, p2))
                r1 += bj * (sh3(E1, i, j, k, 2, 2, ny, p2) - sh3(E1, i, j, k, 2, -1, ny, p2))
            end
            p3 = j == 1 ? r3 * inv[1] : (r3 - lo[j] * p3) * inv[j]; w3[i, j, k] = p3
            p1 = j == 1 ? r1 * inv[1] : (r1 - lo[j] * p1) * inv[j]; w1[i, j, k] = p1
        end
        if !cyc
            d3 = _cpml_apply!(ψ12, b2, a2, p3, ny, pm2, i, ny, k)
            d1 = _cpml_apply!(ψ32, b2, a2, p1, ny, pm2, i, ny, k)
            H1[i, ny, k] -= dt * d3; H3[i, ny, k] += dt * d1
            for j in ny-1:-1:1
                cpj = cp[j]; p3 = w3[i, j, k] - cpj * p3; p1 = w1[i, j, k] - cpj * p1
                d3 = _cpml_apply!(ψ12, b2, a2, p3, j, pm2, i, j, k)
                d1 = _cpml_apply!(ψ32, b2, a2, p1, j, pm2, i, j, k)
                H1[i, j, k] -= dt * d3; H3[i, j, k] += dt * d1
            end
        else
            for j in ny-1:-1:1
                cpj = cp[j]
                p3 = w3[i, j, k] - cpj * p3; w3[i, j, k] = p3
                p1 = w1[i, j, k] - cpj * p1; w1[i, j, k] = p1
            end
            s3 = (w3[i, 1, k] + vn * w3[i, ny, k]) / den
            s1 = (w1[i, 1, k] + vn * w1[i, ny, k]) / den
            for j in 1:ny
                zj = z[j]
                d3 = _cpml_apply!(ψ12, b2, a2, w3[i, j, k] - s3 * zj, j, pm2, i, j, k)
                d1 = _cpml_apply!(ψ32, b2, a2, w1[i, j, k] - s1 * zj, j, pm2, i, j, k)
                H1[i, j, k] -= dt * d3; H3[i, j, k] += dt * d1
            end
        end
    end
end
@kernel function updH_cz3!(H1, H2, w2, w1, @Const(E2), @Const(E1), ψ13, ψ23, @Const(b3), @Const(a3),
                           @Const(a), @Const(b), hasb, @Const(lo), @Const(cp), @Const(inv), @Const(z),
                           nz, p3, cyc, vn, den, pm3, dt)
    i, j = @index(Global, NTuple)
    @inbounds begin
        p2 = zero(eltype(w2)); p1 = zero(eltype(w1))
        for k in 1:nz
            ak = a[k]
            r2 = ak * (sh3(E2, i, j, k, 3, 1, nz, p3) - E2[i, j, k])
            r1 = ak * (sh3(E1, i, j, k, 3, 1, nz, p3) - E1[i, j, k])
            if hasb
                bk = b[k]
                r2 += bk * (sh3(E2, i, j, k, 3, 2, nz, p3) - sh3(E2, i, j, k, 3, -1, nz, p3))
                r1 += bk * (sh3(E1, i, j, k, 3, 2, nz, p3) - sh3(E1, i, j, k, 3, -1, nz, p3))
            end
            p2 = k == 1 ? r2 * inv[1] : (r2 - lo[k] * p2) * inv[k]; w2[i, j, k] = p2
            p1 = k == 1 ? r1 * inv[1] : (r1 - lo[k] * p1) * inv[k]; w1[i, j, k] = p1
        end
        if !cyc
            d2 = _cpml_apply!(ψ13, b3, a3, p2, nz, pm3, i, j, nz)
            d1 = _cpml_apply!(ψ23, b3, a3, p1, nz, pm3, i, j, nz)
            H1[i, j, nz] += dt * d2; H2[i, j, nz] -= dt * d1
            for k in nz-1:-1:1
                cpk = cp[k]; p2 = w2[i, j, k] - cpk * p2; p1 = w1[i, j, k] - cpk * p1
                d2 = _cpml_apply!(ψ13, b3, a3, p2, k, pm3, i, j, k)
                d1 = _cpml_apply!(ψ23, b3, a3, p1, k, pm3, i, j, k)
                H1[i, j, k] += dt * d2; H2[i, j, k] -= dt * d1
            end
        else
            for k in nz-1:-1:1
                cpk = cp[k]
                p2 = w2[i, j, k] - cpk * p2; w2[i, j, k] = p2
                p1 = w1[i, j, k] - cpk * p1; w1[i, j, k] = p1
            end
            s2 = (w2[i, j, 1] + vn * w2[i, j, nz]) / den
            s1 = (w1[i, j, 1] + vn * w1[i, j, nz]) / den
            for k in 1:nz
                zk = z[k]
                d2 = _cpml_apply!(ψ13, b3, a3, w2[i, j, k] - s2 * zk, k, pm3, i, j, k)
                d1 = _cpml_apply!(ψ23, b3, a3, w1[i, j, k] - s1 * zk, k, pm3, i, j, k)
                H1[i, j, k] += dt * d2; H2[i, j, k] -= dt * d1
            end
        end
    end
end

@kernel function curlH_cx3!(D2, D3, w2, w3, @Const(H2), @Const(H3), ψ21, ψ31, @Const(b1), @Const(a1),
                            @Const(a), @Const(b), hasb, @Const(lo), @Const(cp), @Const(inv), @Const(z),
                            nx, p1, cyc, vn, den, pm1, dt)
    j, k = @index(Global, NTuple)
    @inbounds begin
        p2 = zero(eltype(w2)); p3 = zero(eltype(w3))
        for i in 1:nx
            ai = a[i]
            r2 = ai * (H2[i, j, k] - sh3(H2, i, j, k, 1, -1, nx, p1))
            r3 = ai * (H3[i, j, k] - sh3(H3, i, j, k, 1, -1, nx, p1))
            if hasb
                bi = b[i]
                r2 += bi * (sh3(H2, i, j, k, 1, 1, nx, p1) - sh3(H2, i, j, k, 1, -2, nx, p1))
                r3 += bi * (sh3(H3, i, j, k, 1, 1, nx, p1) - sh3(H3, i, j, k, 1, -2, nx, p1))
            end
            p2 = i == 1 ? r2 * inv[1] : (r2 - lo[i] * p2) * inv[i]; w2[i, j, k] = p2
            p3 = i == 1 ? r3 * inv[1] : (r3 - lo[i] * p3) * inv[i]; w3[i, j, k] = p3
        end
        if !cyc
            d3 = _cpml_apply!(ψ21, b1, a1, p3, nx, pm1, nx, j, k)
            d2 = _cpml_apply!(ψ31, b1, a1, p2, nx, pm1, nx, j, k)
            D2[nx, j, k] = -dt * d3; D3[nx, j, k] = dt * d2
            for i in nx-1:-1:1
                cpi = cp[i]; p2 = w2[i, j, k] - cpi * p2; p3 = w3[i, j, k] - cpi * p3
                d3 = _cpml_apply!(ψ21, b1, a1, p3, i, pm1, i, j, k)
                d2 = _cpml_apply!(ψ31, b1, a1, p2, i, pm1, i, j, k)
                D2[i, j, k] = -dt * d3; D3[i, j, k] = dt * d2
            end
        else
            for i in nx-1:-1:1
                cpi = cp[i]
                p2 = w2[i, j, k] - cpi * p2; w2[i, j, k] = p2
                p3 = w3[i, j, k] - cpi * p3; w3[i, j, k] = p3
            end
            s2 = (w2[1, j, k] + vn * w2[nx, j, k]) / den
            s3 = (w3[1, j, k] + vn * w3[nx, j, k]) / den
            for i in 1:nx
                zi = z[i]
                d3 = _cpml_apply!(ψ21, b1, a1, w3[i, j, k] - s3 * zi, i, pm1, i, j, k)
                d2 = _cpml_apply!(ψ31, b1, a1, w2[i, j, k] - s2 * zi, i, pm1, i, j, k)
                D2[i, j, k] = -dt * d3; D3[i, j, k] = dt * d2
            end
        end
    end
end
@kernel function curlH_cy3!(D1, D3, E3, w3, w1, @Const(H3), @Const(H1), P3, J3, Q3, ψ12, ψ32, @Const(b2), @Const(a2),
                            @Const(a), @Const(b), hasb, @Const(lo), @Const(cp), @Const(inv), @Const(z),
                            @Const(mask), has_eps, @Const(ec3), @Const(pcn), @Const(dcn), np3, nd3, e3, fused_lin,
                            ny, p2, cyc, vn, den, pm2, dt)
    i, k = @index(Global, NTuple)
    hh = dt / 2
    @inbounds begin
        p3 = zero(eltype(w3)); p1 = zero(eltype(w1))
        for j in 1:ny
            aj = a[j]
            r3 = aj * (H3[i, j, k] - sh3(H3, i, j, k, 2, -1, ny, p2))
            r1 = aj * (H1[i, j, k] - sh3(H1, i, j, k, 2, -1, ny, p2))
            if hasb
                bj = b[j]
                r3 += bj * (sh3(H3, i, j, k, 2, 1, ny, p2) - sh3(H3, i, j, k, 2, -2, ny, p2))
                r1 += bj * (sh3(H1, i, j, k, 2, 1, ny, p2) - sh3(H1, i, j, k, 2, -2, ny, p2))
            end
            p3 = j == 1 ? r3 * inv[1] : (r3 - lo[j] * p3) * inv[j]; w3[i, j, k] = p3
            p1 = j == 1 ? r1 * inv[1] : (r1 - lo[j] * p1) * inv[j]; w1[i, j, k] = p1
        end
        if !cyc
            d3 = _cpml_apply!(ψ12, b2, a2, p3, ny, pm2, i, ny, k)
            d1 = _cpml_apply!(ψ32, b2, a2, p1, ny, pm2, i, ny, k)
            D1[i, ny, k] = dt * d3; dd3 = D3[i, ny, k] - dt * d1
            if fused_lin
                lin_comp_val!(E3, dd3, P3, J3, Q3, mask[i, ny, k] != 0, has_eps, ec3, pcn, dcn, np3, nd3, e3, 3, hh, i, ny, k)
            else
                D3[i, ny, k] = dd3
            end
            for j in ny-1:-1:1
                cpj = cp[j]; p3 = w3[i, j, k] - cpj * p3; p1 = w1[i, j, k] - cpj * p1
                d3 = _cpml_apply!(ψ12, b2, a2, p3, j, pm2, i, j, k)
                d1 = _cpml_apply!(ψ32, b2, a2, p1, j, pm2, i, j, k)
                D1[i, j, k] = dt * d3; dd3 = D3[i, j, k] - dt * d1
                if fused_lin
                    lin_comp_val!(E3, dd3, P3, J3, Q3, mask[i, j, k] != 0, has_eps, ec3, pcn, dcn, np3, nd3, e3, 3, hh, i, j, k)
                else
                    D3[i, j, k] = dd3
                end
            end
        else
            for j in ny-1:-1:1
                cpj = cp[j]
                p3 = w3[i, j, k] - cpj * p3; w3[i, j, k] = p3
                p1 = w1[i, j, k] - cpj * p1; w1[i, j, k] = p1
            end
            s3 = (w3[i, 1, k] + vn * w3[i, ny, k]) / den
            s1 = (w1[i, 1, k] + vn * w1[i, ny, k]) / den
            for j in 1:ny
                zj = z[j]
                d3 = _cpml_apply!(ψ12, b2, a2, w3[i, j, k] - s3 * zj, j, pm2, i, j, k)
                d1 = _cpml_apply!(ψ32, b2, a2, w1[i, j, k] - s1 * zj, j, pm2, i, j, k)
                D1[i, j, k] = dt * d3; dd3 = D3[i, j, k] - dt * d1
                if fused_lin
                    lin_comp_val!(E3, dd3, P3, J3, Q3, mask[i, j, k] != 0, has_eps, ec3, pcn, dcn, np3, nd3, e3, 3, hh, i, j, k)
                else
                    D3[i, j, k] = dd3
                end
            end
        end
    end
end
@kernel function curlH_cz3!(D1, D2, E1, E2, w2, w1, @Const(H2), @Const(H1), P1, P2, J1, J2, Q1, Q2,
                            ψ13, ψ23, @Const(b3), @Const(a3),
                            @Const(a), @Const(b), hasb, @Const(lo), @Const(cp), @Const(inv), @Const(z),
                            @Const(mask), has_eps, @Const(ec1), @Const(ec2), @Const(pcn), @Const(dcn),
                            np1, np2, nd1, nd2, e1, e2, fused_lin,
                            nz, p3, cyc, vn, den, pm3, dt)
    i, j = @index(Global, NTuple)
    hh = dt / 2
    @inbounds begin
        p2 = zero(eltype(w2)); p1 = zero(eltype(w1))
        for k in 1:nz
            ak = a[k]
            r2 = ak * (H2[i, j, k] - sh3(H2, i, j, k, 3, -1, nz, p3))
            r1 = ak * (H1[i, j, k] - sh3(H1, i, j, k, 3, -1, nz, p3))
            if hasb
                bk = b[k]
                r2 += bk * (sh3(H2, i, j, k, 3, 1, nz, p3) - sh3(H2, i, j, k, 3, -2, nz, p3))
                r1 += bk * (sh3(H1, i, j, k, 3, 1, nz, p3) - sh3(H1, i, j, k, 3, -2, nz, p3))
            end
            p2 = k == 1 ? r2 * inv[1] : (r2 - lo[k] * p2) * inv[k]; w2[i, j, k] = p2
            p1 = k == 1 ? r1 * inv[1] : (r1 - lo[k] * p1) * inv[k]; w1[i, j, k] = p1
        end
        if !cyc
            d2 = _cpml_apply!(ψ13, b3, a3, p2, nz, pm3, i, j, nz)
            d1 = _cpml_apply!(ψ23, b3, a3, p1, nz, pm3, i, j, nz)
            dd1 = D1[i, j, nz] - dt * d2; dd2 = D2[i, j, nz] + dt * d1
            if fused_lin
                ins = mask[i, j, nz] != 0
                lin_comp_val!(E1, dd1, P1, J1, Q1, ins, has_eps, ec1, pcn, dcn, np1, nd1, e1, 1, hh, i, j, nz)
                lin_comp_val!(E2, dd2, P2, J2, Q2, ins, has_eps, ec2, pcn, dcn, np2, nd2, e2, 2, hh, i, j, nz)
            else
                D1[i, j, nz] = dd1; D2[i, j, nz] = dd2
            end
            for k in nz-1:-1:1
                cpk = cp[k]; p2 = w2[i, j, k] - cpk * p2; p1 = w1[i, j, k] - cpk * p1
                d2 = _cpml_apply!(ψ13, b3, a3, p2, k, pm3, i, j, k)
                d1 = _cpml_apply!(ψ23, b3, a3, p1, k, pm3, i, j, k)
                dd1 = D1[i, j, k] - dt * d2; dd2 = D2[i, j, k] + dt * d1
                if fused_lin
                    ins = mask[i, j, k] != 0
                    lin_comp_val!(E1, dd1, P1, J1, Q1, ins, has_eps, ec1, pcn, dcn, np1, nd1, e1, 1, hh, i, j, k)
                    lin_comp_val!(E2, dd2, P2, J2, Q2, ins, has_eps, ec2, pcn, dcn, np2, nd2, e2, 2, hh, i, j, k)
                else
                    D1[i, j, k] = dd1; D2[i, j, k] = dd2
                end
            end
        else
            for k in nz-1:-1:1
                cpk = cp[k]
                p2 = w2[i, j, k] - cpk * p2; w2[i, j, k] = p2
                p1 = w1[i, j, k] - cpk * p1; w1[i, j, k] = p1
            end
            s2 = (w2[i, j, 1] + vn * w2[i, j, nz]) / den
            s1 = (w1[i, j, 1] + vn * w1[i, j, nz]) / den
            for k in 1:nz
                zk = z[k]
                d2 = _cpml_apply!(ψ13, b3, a3, w2[i, j, k] - s2 * zk, k, pm3, i, j, k)
                d1 = _cpml_apply!(ψ23, b3, a3, w1[i, j, k] - s1 * zk, k, pm3, i, j, k)
                dd1 = D1[i, j, k] - dt * d2; dd2 = D2[i, j, k] + dt * d1
                if fused_lin
                    ins = mask[i, j, k] != 0
                    lin_comp_val!(E1, dd1, P1, J1, Q1, ins, has_eps, ec1, pcn, dcn, np1, nd1, e1, 1, hh, i, j, k)
                    lin_comp_val!(E2, dd2, P2, J2, Q2, ins, has_eps, ec2, pcn, dcn, np2, nd2, e2, 2, hh, i, j, k)
                else
                    D1[i, j, k] = dd1; D2[i, j, k] = dd2
                end
            end
        end
    end
end

# ------------------------------------------------------------------ operator dispatch
"out = D_{ax} f (fwd: integer -> half nodes)."
function deriv!(st::FDTD3D{T}, out, f, ax::Int, fwd::Bool) where {T}
    op = fwd ? st.fop[ax] : st.bop[ax]
    o = fwd ? (1, 0, 2, -1) : (0, -1, 1, -2)
    if op.tri
        if ax == 1
            dx_tri3!(st.backend)(out, f, op.a, op.b, op.hasb, op.lower, op.cprime, op.invden, op.z,
                                 st.n[1], st.per[1], op.cyc, T(op.vn), T(op.den), o...; ndrange = (st.n[2], st.n[3]))
        elseif ax == 2
            dy_tri3!(st.backend)(out, f, op.a, op.b, op.hasb, op.lower, op.cprime, op.invden, op.z,
                                 st.n[2], st.per[2], op.cyc, T(op.vn), T(op.den), o...; ndrange = (st.n[1], st.n[3]))
        else
            dz_tri3!(st.backend)(out, f, op.a, op.b, op.hasb, op.lower, op.cprime, op.invden, op.z,
                                 st.n[3], st.per[3], op.cyc, T(op.vn), T(op.den), o...; ndrange = (st.n[1], st.n[2]))
        end
    else
        deriv3!(st.backend)(out, f, op.a, op.b, ax, st.n[ax], st.per[ax], op.hasb, o...; ndrange = st.n)
    end
    out
end

"H^{n+1/2} = H^{n-1/2} - dt curl_f E^n   (H_a -= dt (D_b E_c - D_c E_b), (a,b,c) cyclic)."
function update_H!(st::FDTD3D{T}, dt = st.dt) where {T}
    d = T(dt); bk = st.backend
    if st.green
        updH_green3!(bk)(st.H..., st.E..., st.gcf, st.gc0f, st.gnc, st.n..., d; ndrange = st.n)
        return st
    end
    if !st.fop[1].tri
        updH_expl3!(bk)(st.H..., st.E...,
                        st.ψH[1, 2], st.ψH[1, 3], st.ψH[2, 3], st.ψH[2, 1], st.ψH[3, 1], st.ψH[3, 2],
                        st.bH[1], st.aH[1], st.bH[2], st.aH[2], st.bH[3], st.aH[3],
                        st.fop[1].a, st.fop[1].b, st.fop[2].a, st.fop[2].b, st.fop[3].a, st.fop[3].b,
                        st.fop[1].hasb, st.n..., st.per..., st.pml..., d; ndrange = st.n)
        return st
    end
    fx, fy, fz = st.fop
    updH_cx3!(bk)(st.H[2], st.H[3], st.wA, st.wB, st.E[2], st.E[3], st.ψH[2, 1], st.ψH[3, 1], st.bH[1], st.aH[1],
                  fx.a, fx.b, fx.hasb, fx.lower, fx.cprime, fx.invden, fx.z, st.n[1], st.per[1], fx.cyc,
                  T(fx.vn), T(fx.den), st.pml[1], d; ndrange = (st.n[2], st.n[3]))
    updH_cy3!(bk)(st.H[1], st.H[3], st.wA, st.wB, st.E[3], st.E[1], st.ψH[1, 2], st.ψH[3, 2], st.bH[2], st.aH[2],
                  fy.a, fy.b, fy.hasb, fy.lower, fy.cprime, fy.invden, fy.z, st.n[2], st.per[2], fy.cyc,
                  T(fy.vn), T(fy.den), st.pml[2], d; ndrange = (st.n[1], st.n[3]))
    updH_cz3!(bk)(st.H[1], st.H[2], st.wA, st.wB, st.E[2], st.E[1], st.ψH[1, 3], st.ψH[2, 3], st.bH[3], st.aH[3],
                  fz.a, fz.b, fz.hasb, fz.lower, fz.cprime, fz.invden, fz.z, st.n[3], st.per[3], fz.cyc,
                  T(fz.vn), T(fz.den), st.pml[3], d; ndrange = (st.n[1], st.n[2]))
    st
end
"dD = dt curl_b H^{n+1/2}  (stored in st.dD)."
function curl_H!(st::FDTD3D{T}, dt = st.dt) where {T}
    d = T(dt); bk = st.backend
    if st.green
        curlH_green3!(bk)(st.dD..., st.H..., st.gcb, st.gc0b, st.gnc, st.n..., d; ndrange = st.n)
        return st
    end
    if !st.bop[1].tri
        curlH_expl3!(bk)(st.dD..., st.H...,
                         st.ψE[1, 2], st.ψE[1, 3], st.ψE[2, 3], st.ψE[2, 1], st.ψE[3, 1], st.ψE[3, 2],
                         st.bE[1], st.aE[1], st.bE[2], st.aE[2], st.bE[3], st.aE[3],
                         st.bop[1].a, st.bop[1].b, st.bop[2].a, st.bop[2].b, st.bop[3].a, st.bop[3].b,
                         st.bop[1].hasb, st.n..., st.per..., st.pml..., d; ndrange = st.n)
        return st
    end
    bx, by, bz = st.bop
    curlH_cx3!(bk)(st.dD[2], st.dD[3], st.wA, st.wB, st.H[2], st.H[3], st.ψE[2, 1], st.ψE[3, 1], st.bE[1], st.aE[1],
                   bx.a, bx.b, bx.hasb, bx.lower, bx.cprime, bx.invden, bx.z, st.n[1], st.per[1], bx.cyc,
                   T(bx.vn), T(bx.den), st.pml[1], d; ndrange = (st.n[2], st.n[3]))
    curlH_cy3!(bk)(st.dD[1], st.dD[3], st.E[3], st.wA, st.wB, st.H[3], st.H[1], st.P[3], st.J[3], st.Pd[3],
                   st.ψE[1, 2], st.ψE[3, 2], st.bE[2], st.aE[2],
                   by.a, by.b, by.hasb, by.lower, by.cprime, by.invden, by.z,
                   st.mask, st.has_eps, st.eps_comp[3], st.pcn, st.dcn, st.npa[3], st.nda[3], st.epsinf[3], false,
                   st.n[2], st.per[2], by.cyc, T(by.vn), T(by.den), st.pml[2], d; ndrange = (st.n[1], st.n[3]))
    curlH_cz3!(bk)(st.dD[1], st.dD[2], st.E[1], st.E[2], st.wA, st.wB, st.H[2], st.H[1],
                   st.P[1], st.P[2], st.J[1], st.J[2], st.Pd[1], st.Pd[2],
                   st.ψE[1, 3], st.ψE[2, 3], st.bE[3], st.aE[3],
                   bz.a, bz.b, bz.hasb, bz.lower, bz.cprime, bz.invden, bz.z,
                   st.mask, st.has_eps, st.eps_comp[1], st.eps_comp[2], st.pcn, st.dcn,
                   st.npa[1], st.npa[2], st.nda[1], st.nda[2], st.epsinf[1], st.epsinf[2], false,
                   st.n[3], st.per[3], bz.cyc, T(bz.vn), T(bz.den), st.pml[3], d; ndrange = (st.n[1], st.n[2]))
    st
end

"Constitutive solve for E^{n+1} from st.dD = D^{n+1}-D^n, plus ADE update."
function constitutive!(st::FDTD3D{T}, dt = st.dt) where {T}
    d = T(dt); _ensure_cn!(st, d); hh = d / 2
    bk = st.backend; n = st.n; p = st.per
    mat = (st.mask, st.has_eps, st.eps_comp..., st.pcn, st.dcn, st.npa..., st.nda..., st.epsinf..., hh)
    if !st.nonlinear
        constit_lin!(bk)(st.E..., st.dD..., st.P..., st.J..., st.Pd..., mat...; ndrange = n)
        return st
    end
    geo = (n..., p..., st.int4)
    nlc = (st.c2..., st.chi3)
    k1, k2, k3 = st.k_lin
    interp_nodes!(bk)(st.B..., st.E..., geo...; ndrange = n)
    nl_nodes!(bk)(st.M..., st.E..., st.B..., st.mask, geo..., nlc..., false; ndrange = n)
    nl_rhs!(bk)(st.dD..., st.Eo..., st.E..., st.M..., st.P..., st.J..., st.Pd..., mat..., geo...; ndrange = n)
    corr = st.kerr === :energy
    scale = max(maximum(abs, st.E[1]), maximum(abs, st.E[2]), maximum(abs, st.E[3]), floatmin(T))
    it = 0; r = Inf; rprev = Inf
    while it < st.maxit
        nl_nodes!(bk)(st.M..., st.E..., st.B..., st.mask, geo..., nlc..., corr; ndrange = n)
        nl_iter!(bk)(st.E..., st.wA, st.dD..., st.M..., st.mask, st.has_eps, st.eps_comp...,
                     k1, k2, k3, st.epsinf..., geo...; ndrange = n)
        it += 1
        it == 1 && (scale = max(scale, maximum(abs, st.E[1]), maximum(abs, st.E[2]), maximum(abs, st.E[3])))
        r = maximum(st.wA)
        r <= st.tol * scale && break
        (it > 2 && r > 0.5rprev && r <= 64 * eps(T) * scale) && break
        rprev = r
    end
    st.iters += it; st.solves += 1; st.maxres = max(st.maxres, r / scale)
    isfinite(r) || error("FDTD3D: constitutive solve produced non-finite E at t = $(st.t)")
    if r > st.tol * scale && r > 64 * eps(T) * scale
        st.fails += 1
        @warn "FDTD3D: constitutive solve not converged after $it sweeps (res/|E| = $(r / scale)); see st.fails" maxlog = 1
    end
    (sum(st.npa) + sum(st.nda)) > 0 &&
        ade_all!(bk)(st.E..., st.Eo..., st.P..., st.J..., st.Pd..., st.mask, st.pcn, st.dcn, st.npa..., st.nda..., hh; ndrange = n)
    st
end

@kernel function plane_src!(D, @Const(prof), ax, m0, amp)
    p, q = @index(Global, NTuple)
    I = lidx(ax, m0, p, q)
    @inbounds D[I...] += amp * prof[p, q]
end
function _apply_src!(st::FDTD3D{T}, src) where {T}
    c, ax, m0, prof, amp = src
    plane_src!(st.backend)(st.dD[c], prof, ax, m0, T(st.dt * amp); ndrange = size(prof))
end
"Fused E-advance (curl_H + constitutive) for linear schemes without sources."
function _advance_E_lin!(st::FDTD3D{T}, dt::T) where {T}
    _ensure_cn!(st, dt)
    bk = st.backend
    if st.green
        updE_lin_green3!(bk)(st.E..., st.H..., st.P..., st.J..., st.Pd...,
                             st.gcb, st.gc0b, st.gnc, st.n...,
                             st.mask, st.has_eps, st.eps_comp..., st.pcn, st.dcn,
                             st.npa..., st.nda..., st.epsinf..., dt; ndrange = st.n)
        return st
    end
    if !st.bop[1].tri
        updE_lin_expl3!(bk)(st.E..., st.H..., st.P..., st.J..., st.Pd...,
                            st.ψE[1, 2], st.ψE[1, 3], st.ψE[2, 3], st.ψE[2, 1], st.ψE[3, 1], st.ψE[3, 2],
                            st.bE[1], st.aE[1], st.bE[2], st.aE[2], st.bE[3], st.aE[3],
                            st.bop[1].a, st.bop[1].b, st.bop[2].a, st.bop[2].b, st.bop[3].a, st.bop[3].b,
                            st.bop[1].hasb, st.n..., st.per..., st.pml...,
                            st.mask, st.has_eps, st.eps_comp..., st.pcn, st.dcn,
                            st.npa..., st.nda..., st.epsinf..., dt; ndrange = st.n)
        return st
    end
    bx, by, bz = st.bop
    curlH_cx3!(bk)(st.dD[2], st.dD[3], st.wA, st.wB, st.H[2], st.H[3], st.ψE[2, 1], st.ψE[3, 1], st.bE[1], st.aE[1],
                   bx.a, bx.b, bx.hasb, bx.lower, bx.cprime, bx.invden, bx.z, st.n[1], st.per[1], bx.cyc,
                   T(bx.vn), T(bx.den), st.pml[1], dt; ndrange = (st.n[2], st.n[3]))
    curlH_cy3!(bk)(st.dD[1], st.dD[3], st.E[3], st.wA, st.wB, st.H[3], st.H[1], st.P[3], st.J[3], st.Pd[3],
                   st.ψE[1, 2], st.ψE[3, 2], st.bE[2], st.aE[2],
                   by.a, by.b, by.hasb, by.lower, by.cprime, by.invden, by.z,
                   st.mask, st.has_eps, st.eps_comp[3], st.pcn, st.dcn, st.npa[3], st.nda[3], st.epsinf[3], true,
                   st.n[2], st.per[2], by.cyc, T(by.vn), T(by.den), st.pml[2], dt; ndrange = (st.n[1], st.n[3]))
    curlH_cz3!(bk)(st.dD[1], st.dD[2], st.E[1], st.E[2], st.wA, st.wB, st.H[2], st.H[1],
                   st.P[1], st.P[2], st.J[1], st.J[2], st.Pd[1], st.Pd[2],
                   st.ψE[1, 3], st.ψE[2, 3], st.bE[3], st.aE[3],
                   bz.a, bz.b, bz.hasb, bz.lower, bz.cprime, bz.invden, bz.z,
                   st.mask, st.has_eps, st.eps_comp[1], st.eps_comp[2], st.pcn, st.dcn,
                   st.npa[1], st.npa[2], st.nda[1], st.nda[2], st.epsinf[1], st.epsinf[2], true,
                   st.n[3], st.per[3], bz.cyc, T(bz.vn), T(bz.den), st.pml[3], dt; ndrange = (st.n[1], st.n[2]))
    st
end
"""
    step!(st; src=nothing)
One leapfrog step. `src = (comp, ax, m0, prof, amp)`: soft current on the plane index m0 of axis ax,
D_comp += dt*amp*prof (prof: device array over the two other axes).
"""
function step!(st::FDTD3D{T}; src = nothing) where {T}
    update_H!(st)
    if !st.nonlinear && src === nothing
        _advance_E_lin!(st, st.dt)
    else
        curl_H!(st)
        src !== nothing && _apply_src!(st, src)
        constitutive!(st)
    end
    st.t += st.dt
    st
end
"Composed symmetric step (Yoshida weights ws): H(w dt/2) E(w dt) H(w dt/2); periodic, no sources."
function step_composed!(st::FDTD3D{T}, ws, dt = st.dt) where {T}
    for w in ws
        update_H!(st, w * dt / 2)
        if !st.nonlinear
            _advance_E_lin!(st, T(w * dt))
        else
            curl_H!(st, w * dt); constitutive!(st, w * dt)
        end
        update_H!(st, w * dt / 2)
    end
    st.t += dt
    st
end
KA3.synchronize(st::FDTD3D) = KA3.synchronize(st.backend)

# ------------------------------------------------------------------ initial data / energy
"Physical coordinates of E_a / H_a samples (0-based node grid)."
coordsE(st::FDTD3D, a, i, j, k) = st.h .* (i - 1 + (a == 1) / 2, j - 1 + (a == 2) / 2, k - 1 + (a == 3) / 2)
coordsH(st::FDTD3D, a, i, j, k) = st.h .* (i - 1 + (a != 1) / 2, j - 1 + (a != 2) / 2, k - 1 + (a != 3) / 2)
"Sample host functions fE(a, x, y, z), fH(a, x, y, z) on the staggered grid (P = J = 0)."
function set_fields!(st::FDTD3D{T}, fE, fH) where {T}
    for a in 1:3
        e = [fE(a, coordsE(st, a, i, j, k)...) for i in 1:st.n[1], j in 1:st.n[2], k in 1:st.n[3]]
        hh = [fH(a, coordsH(st, a, i, j, k)...) for i in 1:st.n[1], j in 1:st.n[2], k in 1:st.n[3]]
        copyto!(st.E[a], T.(e)); copyto!(st.H[a], T.(hh))
        fill!(st.P[a], 0); fill!(st.J[a], 0); fill!(st.Pd[a], 0)
    end
    st.t = 0.0
    st
end

@inline function en_comp(E, P, J, Pd, inside, has_eps, epsc, pp, dp, np, nd, ε, ax, i, j, k)
    @inbounds begin
        e = E[i, j, k]
        εloc = has_eps ? epsc[i, j, k] : (inside ? ε : one(e))
        u = εloc * e * e / 2
        if inside
            for p in 1:np
                a0 = pp[1, p, ax]; b0 = pp[3, p, ax]
                a0 > 0 && (u += (J[i, j, k, p]^2 + b0 * P[i, j, k, p]^2) / (2a0))
            end
            for p in 1:nd
                u += Pd[i, j, k, p]^2 / (2dp[1, p, ax])
            end
        end
        return u
    end
end
@kernel function energy_density!(w, @Const(E1), @Const(E2), @Const(E3), @Const(P1), @Const(P2), @Const(P3),
                                 @Const(J1), @Const(J2), @Const(J3), @Const(Q1), @Const(Q2), @Const(Q3),
                                 @Const(mask), has_eps, @Const(ec1), @Const(ec2), @Const(ec3),
                                 @Const(pp), @Const(dp), np1, np2, np3, nd1, nd2, nd3, e1, e2, e3,
                                 n1, n2, n3, p1, p2, p3, int4, c31, c22, c33, chi3, nl)
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        μ = mask[i, j, k]; inside = μ != 0
        u = en_comp(E1, P1, J1, Q1, inside, has_eps, ec1, pp, dp, np1, nd1, e1, 1, i, j, k) +
            en_comp(E2, P2, J2, Q2, inside, has_eps, ec2, pp, dp, np2, nd2, e2, 2, i, j, k) +
            en_comp(E3, P3, J3, Q3, inside, has_eps, ec3, pp, dp, np3, nd3, e3, 3, i, j, k)
        if nl && inside
            ax = interp_node(E1, i, j, k, 1, n1, p1, int4)
            ay = interp_node(E2, i, j, k, 2, n2, p2, int4)
            az = interp_node(E3, i, j, k, 3, n3, p3, int4)
            s = ax * ax + ay * ay + az * az
            Ψ = c31 * (ax * ax + ay * ay) * az + c33 * az^3 / 3 - c22 * ax * ax * ay + c22 * ay^3 / 3
            u += μ * (3chi3 / 4 * s * s + 2Ψ)
        end
        w[i, j, k] = u
    end
end
"Electric + polarisation + nonlinear stored energy at the current integer time (times h^3)."
function electric_energy(st::FDTD3D{T}) where {T}
    if st.backend isa CPU
        nx, ny, nz = st.n; E1, E2, E3 = st.E; P1, P2, P3 = st.P; J1, J2, J3 = st.J; Q1, Q2, Q3 = st.Pd
        mask = st.mask; has_eps = st.has_eps; ec1, ec2, ec3 = st.eps_comp
        pp = st.pp; dp = st.dp; np1, np2, np3 = st.npa; nd1, nd2, nd3 = st.nda; e1, e2, e3 = st.epsinf
        p1, p2, p3 = st.per; int4 = st.int4; c31, c22, c33 = st.c2; chi3 = st.chi3; nl = st.nonlinear
        acc = 0.0
        @inbounds for k in 1:nz, j in 1:ny, i in 1:nx
            μ = mask[i, j, k]; inside = μ != 0
            u = Float64(en_comp(E1, P1, J1, Q1, inside, has_eps, ec1, pp, dp, np1, nd1, e1, 1, i, j, k)) +
                Float64(en_comp(E2, P2, J2, Q2, inside, has_eps, ec2, pp, dp, np2, nd2, e2, 2, i, j, k)) +
                Float64(en_comp(E3, P3, J3, Q3, inside, has_eps, ec3, pp, dp, np3, nd3, e3, 3, i, j, k))
            if nl && inside
                ax = interp_node(E1, i, j, k, 1, nx, p1, int4)
                ay = interp_node(E2, i, j, k, 2, ny, p2, int4)
                az = interp_node(E3, i, j, k, 3, nz, p3, int4)
                s = ax * ax + ay * ay + az * az
                Ψ = c31 * (ax * ax + ay * ay) * az + c33 * az^3 / 3 - c22 * ax * ax * ay + c22 * ay^3 / 3
                u += Float64(μ * (3chi3 / 4 * s * s + 2Ψ))
            end
            acc += u
        end
        return acc * Float64(st.h)^3
    end
    energy_density!(st.backend)(st.wB, st.E..., st.P..., st.J..., st.Pd..., st.mask, st.has_eps, st.eps_comp...,
                                st.pp, st.dp, st.npa..., st.nda..., st.epsinf..., st.n..., st.per..., st.int4,
                                st.c2..., st.chi3, st.nonlinear; ndrange = st.n)
    Float64(sum(st.wB)) * Float64(st.h)^3
end
magnetic_cross(st::FDTD3D, Hold) = 0.5 * Float64(st.h)^3 * sum(Float64(dot(st.H[a], Hold[a])) for a in 1:3)
"Instantaneous physical energy using time-averaged Hbar = (H^{n+1/2} + H^{n-1/2})/2 (differs from W^n by O(dt^2))."
function physical_energy(st::FDTD3D, Hold)
    Ue = electric_energy(st)
    Um = 0.5 * Float64(st.h)^3 * sum(sum(abs2, (Float64.(Array(st.H[a])) .+ Float64.(Array(Hold[a]))) ./ 2) for a in 1:3)
    Ue + Um
end
"Take one leapfrog step and return W^n = U_e(E^n,P^n,J^n) + 1/2 H^{n+1/2}.H^{n-1/2} (Hold: 3 scratch arrays)."
function step_energy!(st::FDTD3D, Hold; kw...)
    Ue = electric_energy(st)
    for a in 1:3; copyto!(Hold[a], st.H[a]); end
    step!(st; kw...)
    Ue + magnetic_cross(st, Hold)
end
"""
Exact discrete CN-ADE energy dissipation over one step (from saved Jold, Pdold to current st.J, st.Pd):
  dt * D^{n+1/2} = h^3 sum [ sum_poles dt*(b1/a0)*((J^{n+1}+J^n)/2)^2 + sum_debye (tau/(de*dt))*(Pd^{n+1}-Pd^n)^2 ]
so W^{n+1} - W^n + dt*D^{n+1/2} = 0 identically to round-off for periodic dispersive + energy-Kerr media.
"""
function ade_dissipation(st::FDTD3D, Jold, Pdold, dt = Float64(st.dt))
    nx, ny, nz = st.n
    mk = Array(st.mask); pph = Array(st.pp); dph = Array(st.dp)
    acc = 0.0
    for a in 1:3
        if st.npa[a] > 0
            Jn = Array(st.J[a]); Jo = Array(Jold[a])
            for p in 1:st.npa[a]
                a0 = Float64(pph[1, p, a]); b1 = Float64(pph[4, p, a])
                (a0 > 0 && b1 > 0) || continue
                c = dt * b1 / a0
                @inbounds for k in 1:nz, j in 1:ny, i in 1:nx
                    mk[i, j, k] == 0 && continue
                    jm = 0.5 * (Float64(Jn[i, j, k, p]) + Float64(Jo[i, j, k, p]))
                    acc += c * jm * jm
                end
            end
        end
        if st.nda[a] > 0
            Pn = Array(st.Pd[a]); Po = Array(Pdold[a])
            for p in 1:st.nda[a]
                de = Float64(dph[1, p, a]); τ = Float64(dph[2, p, a])
                (de > 0 && τ > 0) || continue
                c = τ / (de * dt)
                @inbounds for k in 1:nz, j in 1:ny, i in 1:nx
                    mk[i, j, k] == 0 && continue
                    dpv = Float64(Pn[i, j, k, p]) - Float64(Po[i, j, k, p])
                    acc += c * dpv * dpv
                end
            end
        end
    end
    acc * Float64(st.h)^3
end

# ------------------------------------------------------------------ 3D subpixel geometry helper
"""
    subpixel3d(inside, n, h, eps_in, eps_out; mode=:kottke, ss=8, near=nothing, normal=nothing) -> (eps_x, eps_y, eps_z)

Build per-component staggered permittivity arrays `(eps_x, eps_y, eps_z)` on the Yee grid of `FDTD3D`
(Ex at (i-1+0.5, j-1, k-1)h, Ey at (i-1, j-1+0.5, k-1)h, Ez at (i-1, j-1, k-1+0.5)h) for a 3D region
`inside(x, y, z)::Bool` of permittivity `eps_in` in background `eps_out`.
  * `:staircase_node`  binary node mask applied identically to all 3 components (demonstrates half-cell shift error)
  * `:staircase`       binary point sampling at each component's true staggered coordinate
  * `:volume`          isotropic subpixel volume average  w eps_in + (1-w) eps_out
  * `:harmonic`        isotropic harmonic average         1 / (w/eps_in + (1-w)/eps_out)
  * `:kottke`          Farjadpour/Kottke anisotropic diagonal tensor: 1/eps_a = n_a^2/eps_harm + (1-n_a^2)/eps_arith
"""
function subpixel3d(inside, n::NTuple{3, Int}, h::Real, eps_in::Real, eps_out::Real;
                    mode::Symbol = :kottke, ss::Int = 8, near = nothing, normal = nothing)
    mode in (:staircase_node, :staircase, :volume, :harmonic, :kottke) ||
        throw(ArgumentError("subpixel3d: unknown mode $mode"))
    nx, ny, nz = n; hf = Float64(h); e1 = Float64(eps_in); e2 = Float64(eps_out)
    if mode === :staircase_node
        m = [inside((i - 1) * hf, (j - 1) * hf, (k - 1) * hf) ? e1 : e2 for i in 1:nx, j in 1:ny, k in 1:nz]
        return (m, copy(m), copy(m))
    end
    offs = ((0.5, 0.0, 0.0), (0.0, 0.5, 0.0), (0.0, 0.0, 0.5))
    out = ntuple(_ -> fill(e2, nx, ny, nz), 3)
    q = hf / 2
    for a in 1:3
        ox, oy, oz = offs[a]; arr = out[a]
        Threads.@threads :static for k in 1:nz
            z = (k - 1 + oz) * hf
            for j in 1:ny
                y = (j - 1 + oy) * hf
                for i in 1:nx
                    x = (i - 1 + ox) * hf
                    if mode === :staircase
                        arr[i, j, k] = inside(x, y, z) ? e1 : e2
                        continue
                    end
                    if near !== nothing && !near(x, y, z)
                        arr[i, j, k] = inside(x, y, z) ? e1 : e2
                        continue
                    end
                    c0 = inside(x, y, z)::Bool
                    same = true
                    for sz in (-q, q), sy in (-q, q), sx in (-q, q)
                        if inside(x + sx, y + sy, z + sz) != c0
                            same = false; break
                        end
                    end
                    if same && near === nothing
                        arr[i, j, k] = c0 ? e1 : e2
                        continue
                    end
                    cnt = 0; mx = 0.0; my = 0.0; mz = 0.0
                    for c_ in 1:ss, b_ in 1:ss, a_ in 1:ss
                        u = (a_ - 0.5) / ss - 0.5; v = (b_ - 0.5) / ss - 0.5; w_ = (c_ - 0.5) / ss - 0.5
                        if inside(x + u * hf, y + v * hf, z + w_ * hf)
                            cnt += 1; mx += u; my += v; mz += w_
                        end
                    end
                    w = cnt / ss^3
                    if w <= 0.0
                        arr[i, j, k] = e2
                    elseif w >= 1.0
                        arr[i, j, k] = e1
                    elseif mode === :volume
                        arr[i, j, k] = w * e1 + (1 - w) * e2
                    elseif mode === :harmonic
                        arr[i, j, k] = 1 / (w / e1 + (1 - w) / e2)
                    elseif mode === :kottke
                        ar = w * e1 + (1 - w) * e2
                        ha = 1 / (w / e1 + (1 - w) / e2)
                        na2 = if normal !== nothing
                            nv = normal(x, y, z); nv[a]^2
                        else
                            nrm2 = mx * mx + my * my + mz * mz
                            nrm2 > 1e-18 ? ((a == 1 ? mx : (a == 2 ? my : mz))^2 / nrm2) : 1 / 3
                        end
                        arr[i, j, k] = 1 / (na2 / ha + (1 - na2) / ar)
                    else
                        throw(ArgumentError("subpixel3d: unknown mode $mode"))
                    end
                end
            end
        end
    end
    out
end
