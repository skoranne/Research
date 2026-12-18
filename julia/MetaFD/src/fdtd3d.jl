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

using KernelAbstractions, LinearAlgebra
import MetaFD: step!, step_composed!, update_H!, electric_energy, magnetic_cross
using MetaFD: STAGGERED, stability_rho, Material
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
    F = MetaFD.TriFactor(n, s.α; periodic = periodic, explicit_rows = expl)
    AxisOp3(todev3(backend, T, a), todev3(backend, T, b), s.b != 0, s.α != 0,
            todev3(backend, T, F.lower), todev3(backend, T, F.cprime), todev3(backend, T, F.invden),
            F.periodic, todev3(backend, T, F.z), F.vn, F.den)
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
    epsinf::NTuple{3, T}
    pp::A; npa::NTuple{3, Int}              # pole params (a0,a1,b0,b1) x pole x axis
    dp::A; nda::NTuple{3, Int}              # Debye params (de, tau)
    P::NTuple{3, A4}; J::NTuple{3, A4}; Pd::NTuple{3, A4}
    c2::NTuple{3, T}                        # (c31, c22, c33)
    chi3::T
    nonlinear::Bool
    kerr::Symbol; int4::Bool
    B::NTuple{3, A}; M::NTuple{3, A}        # node arrays
    tol::Float64; maxit::Int
    backend
    t::Float64
    iters::Int; solves::Int; maxres::Float64; fails::Int
end

"""
    FDTD3D(backend, T, n, h; scheme=:compact4, periodic=(true,true,true), npml=(0,0,0),
           courant=nothing, mats=nothing, mask=nothing, chi2=(0,0,0), chi3=0, kerr=:energy, interp=:int4)

`mats = (mx, my, mz)` are the `Material`s seen by Ex, Ey, Ez (crystal frame, diagonal tensor); their
`chi2/chi3` fields are ignored -- the nonlinear coefficients are `chi2 = (c31, c22, c33)` (normalised,
c = 2d, e.g. `chi2_norm(u, 25.0)`) and isotropic `chi3`. `mask` (host array n, 0/1 at nodes) restricts the
material (default: everywhere).  Default dt = 0.9/(sqrt(3) rho) h.
"""
function FDTD3D(backend, ::Type{T}, n::NTuple{3, Int}, h; scheme = :compact4, periodic = (true, true, true),
                npml = (0, 0, 0), courant = nothing, dt = nothing, mats = nothing, mask = nothing,
                chi2 = (0.0, 0.0, 0.0), chi3 = 0.0, kerr = :energy, interp = :int4,
                tol = (T == Float64 ? 1e-15 : 2e-7), maxit = 60) where {T}
    s = STAGGERED[scheme]
    ρ = stability_rho(s)
    dt = dt !== nothing ? dt : (courant === nothing ? 0.9 / (sqrt(3) * ρ) : courant) * h
    Z() = KA3.zeros(backend, T, n...)
    D1() = KA3.zeros(backend, T, 1, 1, 1)
    pml = ntuple(a -> !periodic[a] && npml[a] > 0, 3)
    fop = ntuple(a -> AxisOp3(backend, T, n[a], s, h, periodic[a], true), 3)
    bop = ntuple(a -> AxisOp3(backend, T, n[a], s, h, periodic[a], false), 3)
    prof(a, half) = MetaFD.cpml_profile(n[a], periodic[a] ? 0 : npml[a], h, dt; half = half)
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
    nonlinear = any(!=(0), chi2) || chi3 != 0
    B = nonlinear ? (Z(), Z(), Z()) : (D1(), D1(), D1()); M = nonlinear ? (Z(), Z(), Z()) : (D1(), D1(), D1())
    E = (Z(), Z(), Z()); Eo = nonlinear ? (Z(), Z(), Z()) : (D1(), D1(), D1())
    st = FDTD3D{T, typeof(mk), typeof(P[1]), typeof(fop[1].a)}(n, T(h), T(dt), s, Tuple(periodic), pml,
        E, (Z(), Z(), Z()), (Z(), Z(), Z()), Eo, Z(), Z(), ψH, ψE, fop, bop, bE, aE, bH, aH, mk,
        ntuple(a -> T(mats[a].eps_inf), 3), todev3(backend, T, pph), npa, todev3(backend, T, dph), nda, P, J, Pd,
        T.(Tuple(chi2)), T(chi3), nonlinear, kerr, interp === :int4, B, M, tol, maxit, backend, 0.0, 0, 0, 0.0, 0)
    st
end

ncells(st::FDTD3D) = prod(st.n)

# ------------------------------------------------------------------ index helpers
@inline function wrapi(m, n, per)
    per ? (m < 1 ? m + n : (m > n ? m - n : m)) : m
end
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
"out = D_{ax} f (fwd: integer -> half nodes)."
function deriv!(st::FDTD3D{T}, out, f, ax::Int, fwd::Bool) where {T}
    op = fwd ? st.fop[ax] : st.bop[ax]
    o = fwd ? (1, 0, 2, -1) : (0, -1, 1, -2)
    deriv3!(st.backend)(out, f, op.a, op.b, ax, st.n[ax], st.per[ax], op.hasb, o...; ndrange = st.n)
    if op.tri
        other = ax == 1 ? (st.n[2], st.n[3]) : (ax == 2 ? (st.n[1], st.n[3]) : (st.n[1], st.n[2]))
        tri3!(st.backend)(out, op.lower, op.cprime, op.invden, op.z, ax, st.n[ax], op.cyc, T(op.vn), T(op.den);
                          ndrange = other)
    end
    out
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

"H^{n+1/2} = H^{n-1/2} - dt curl_f E^n   (H_a -= dt (D_b E_c - D_c E_b), (a,b,c) cyclic)."
function update_H!(st::FDTD3D{T}, dt = st.dt) where {T}
    for a in 1:3
        b = mod1(a + 1, 3); c = mod1(a + 2, 3)
        deriv!(st, st.wA, st.E[c], b, true)
        deriv!(st, st.wB, st.E[b], c, true)
        combine3!(st.backend)(st.H[a], st.wA, st.wB, st.ψH[a, b], st.ψH[a, c], st.bH[b], st.aH[b], st.bH[c], st.aH[c],
                              b, c, st.pml[b], st.pml[c], T(-dt), true; ndrange = st.n)
    end
    st
end
"dD = dt curl_b H^{n+1/2}  (stored in st.dD)."
function curl_H!(st::FDTD3D{T}, dt = st.dt) where {T}
    for a in 1:3
        b = mod1(a + 1, 3); c = mod1(a + 2, 3)
        deriv!(st, st.wA, st.H[c], b, false)
        deriv!(st, st.wB, st.H[b], c, false)
        combine3!(st.backend)(st.dD[a], st.wA, st.wB, st.ψE[a, b], st.ψE[a, c], st.bE[b], st.aE[b], st.bE[c], st.aE[c],
                              b, c, st.pml[b], st.pml[c], T(dt), false; ndrange = st.n)
    end
    st
end

# ------------------------------------------------------------------ constitutive kernels
# CN pole coefficients: P^{n+1} = c + k E^{n+1};  returns (c contribution, k contribution)
@inline function pole_ck(pp, p, ax, dt, Jn, Pn, Eo)
    @inbounds begin
        a0 = pp[1, p, ax]; a1 = pp[2, p, ax]; b0 = pp[3, p, ax]; b1 = pp[4, p, ax]
    end
    q = 1 + dt * b1 / 2 + dt * dt * b0 / 4
    jc = (Jn * (2 - q) - dt * b0 * Pn + (dt * a0 / 2 - a1) * Eo) / q
    jk = (dt * a0 / 2 + a1) / q
    return Pn + dt / 2 * (Jn + jc), dt / 2 * jk
end
@inline function debye_ck(dp, p, ax, dt, Pn, Eo)
    @inbounds de = dp[1, p, ax]; @inbounds τ = dp[2, p, ax]
    r = (τ - dt / 2) / (τ + dt / 2); g = dt / 2 * de / (τ + dt / 2)
    return r * Pn + g * Eo, g
end
"(c, k, Pold) of the linear ADE part for component ax at (i,j,k)."
@inline function lin_ck(P, J, Pd, pp, dp, np, nd, ax, dt, i, j, k, Eo)
    c = zero(Eo); kk = zero(Eo); Pold = zero(Eo)
    for p in 1:np
        @inbounds Pn = P[i, j, k, p]; @inbounds Jn = J[i, j, k, p]
        c1, k1 = pole_ck(pp, p, ax, dt, Jn, Pn, Eo); c += c1; kk += k1; Pold += Pn
    end
    for p in 1:nd
        @inbounds Pn = Pd[i, j, k, p]
        c1, k1 = debye_ck(dp, p, ax, dt, Pn, Eo); c += c1; kk += k1; Pold += Pn
    end
    c, kk, Pold
end
@inline function ade_update!(P, J, Pd, pp, dp, np, nd, ax, dt, i, j, k, Eo, En)
    for p in 1:np
        @inbounds begin
            a0 = pp[1, p, ax]; a1 = pp[2, p, ax]; b0 = pp[3, p, ax]; b1 = pp[4, p, ax]
            q = 1 + dt * b1 / 2 + dt * dt * b0 / 4
            Jo = J[i, j, k, p]; Po = P[i, j, k, p]
            Jn = (Jo * (2 - q) - dt * b0 * Po + (dt * a0 / 2 - a1) * Eo + (dt * a0 / 2 + a1) * En) / q
            P[i, j, k, p] = Po + dt / 2 * (Jo + Jn); J[i, j, k, p] = Jn
        end
    end
    for p in 1:nd
        @inbounds begin
            de = dp[1, p, ax]; τ = dp[2, p, ax]
            r = (τ - dt / 2) / (τ + dt / 2); g = dt / 2 * de / (τ + dt / 2)
            Pd[i, j, k, p] = r * Pd[i, j, k, p] + g * (Eo + En)
        end
    end
end

# NOTE: kernels call per-component @inline helpers with explicit arrays (no ternary selection of
# array arguments: the KA 0.10 CPU (POCL/SPIR-V) backend rejects pointer selects).
@inline function lin_comp!(E, dD, P, J, Pd, inside, pp, dp, np, nd, ε, ax, dt, i, j, k)
    @inbounds begin
        Eo = E[i, j, k]
        if inside
            c, kk, Pold = lin_ck(P, J, Pd, pp, dp, np, nd, ax, dt, i, j, k, Eo)
            En = (dD[i, j, k] + ε * Eo + Pold - c) / (ε + kk)
            E[i, j, k] = En
            ade_update!(P, J, Pd, pp, dp, np, nd, ax, dt, i, j, k, Eo, En)
        else
            E[i, j, k] = Eo + dD[i, j, k]
        end
    end
end
"linear constitutive solve + ADE update (no nonlinearity), one pass."
@kernel function constit_lin!(E1, E2, E3, @Const(D1), @Const(D2), @Const(D3), P1, P2, P3, J1, J2, J3, Q1, Q2, Q3,
                              @Const(mask), @Const(pp), @Const(dp), np1, np2, np3, nd1, nd2, nd3, e1, e2, e3, dt)
    i, j, k = @index(Global, NTuple)
    @inbounds inside = mask[i, j, k] != 0
    lin_comp!(E1, D1, P1, J1, Q1, inside, pp, dp, np1, nd1, e1, 1, dt, i, j, k)
    lin_comp!(E2, D2, P2, J2, Q2, inside, pp, dp, np2, nd2, e2, 2, dt, i, j, k)
    lin_comp!(E3, D3, P3, J3, Q3, inside, pp, dp, np3, nd3, e3, 3, dt, i, j, k)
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
@inline function rhs_comp!(dD, Eo, E, M, P, J, Pd, inside, pp, dp, np, nd, ε, ax, dt, n, per, int4, i, j, k)
    @inbounds begin
        e = E[i, j, k]; Eo[i, j, k] = e
        q = dD[i, j, k] + interpT_comp(M, i, j, k, ax, n, per, int4)
        if inside
            c, kk, Pold = lin_ck(P, J, Pd, pp, dp, np, nd, ax, dt, i, j, k, e)
            q += ε * e + Pold - c
        else
            q += e
        end
        dD[i, j, k] = q
    end
end
"Q = dD + eps E^n + P^n - c + I^T M0(I E^n)  (overwrites dD), saves E^n."
@kernel function nl_rhs!(D1, D2, D3, Eo1, Eo2, Eo3, @Const(E1), @Const(E2), @Const(E3), @Const(M1), @Const(M2), @Const(M3),
                         @Const(P1), @Const(P2), @Const(P3), @Const(J1), @Const(J2), @Const(J3), @Const(Q1), @Const(Q2), @Const(Q3),
                         @Const(mask), @Const(pp), @Const(dp), np1, np2, np3, nd1, nd2, nd3, e1, e2, e3, dt,
                         n1, n2, n3, p1, p2, p3, int4)
    i, j, k = @index(Global, NTuple)
    @inbounds inside = mask[i, j, k] != 0
    rhs_comp!(D1, Eo1, E1, M1, P1, J1, Q1, inside, pp, dp, np1, nd1, e1, 1, dt, n1, p1, int4, i, j, k)
    rhs_comp!(D2, Eo2, E2, M2, P2, J2, Q2, inside, pp, dp, np2, nd2, e2, 2, dt, n2, p2, int4, i, j, k)
    rhs_comp!(D3, Eo3, E3, M3, P3, J3, Q3, inside, pp, dp, np3, nd3, e3, 3, dt, n3, p3, int4, i, j, k)
end
@inline function iter_comp!(E, Q, M, inside, pp, dp, np, nd, ε, ax, dt, n, per, int4, i, j, k)
    @inbounds begin
        dg = one(eltype(E))
        if inside
            dg = ε
            for p in 1:np
                a0 = pp[1, p, ax]; a1 = pp[2, p, ax]; b0 = pp[3, p, ax]; b1 = pp[4, p, ax]
                dg += dt / 2 * (dt * a0 / 2 + a1) / (1 + dt * b1 / 2 + dt * dt * b0 / 4)
            end
            for p in 1:nd
                dg += dt / 2 * dp[1, p, ax] / (dp[2, p, ax] + dt / 2)
            end
        end
        e = E[i, j, k]
        δ = (dg * e + interpT_comp(M, i, j, k, ax, n, per, int4) - Q[i, j, k]) / dg
        E[i, j, k] = e - δ
        return abs(δ)
    end
end
"one Jacobi-Newton sweep E <- E - ((eps+k) E + I^T M - Q)/(eps+k); |delta| max into res."
@kernel function nl_iter!(E1, E2, E3, res, @Const(D1), @Const(D2), @Const(D3), @Const(M1), @Const(M2), @Const(M3),
                          @Const(mask), @Const(pp), @Const(dp), np1, np2, np3, nd1, nd2, nd3, e1, e2, e3, dt,
                          n1, n2, n3, p1, p2, p3, int4)
    i, j, k = @index(Global, NTuple)
    @inbounds inside = mask[i, j, k] != 0
    r1 = iter_comp!(E1, D1, M1, inside, pp, dp, np1, nd1, e1, 1, dt, n1, p1, int4, i, j, k)
    r2 = iter_comp!(E2, D2, M2, inside, pp, dp, np2, nd2, e2, 2, dt, n2, p2, int4, i, j, k)
    r3 = iter_comp!(E3, D3, M3, inside, pp, dp, np3, nd3, e3, 3, dt, n3, p3, int4, i, j, k)
    @inbounds res[i, j, k] = max(r1, r2, r3)
end
@kernel function ade_all!(@Const(E1), @Const(E2), @Const(E3), @Const(Eo1), @Const(Eo2), @Const(Eo3), P1, P2, P3, J1, J2, J3,
                          Q1, Q2, Q3, @Const(mask), @Const(pp), @Const(dp), np1, np2, np3, nd1, nd2, nd3, dt)
    i, j, k = @index(Global, NTuple)
    @inbounds if mask[i, j, k] != 0
        ade_update!(P1, J1, Q1, pp, dp, np1, nd1, 1, dt, i, j, k, Eo1[i, j, k], E1[i, j, k])
        ade_update!(P2, J2, Q2, pp, dp, np2, nd2, 2, dt, i, j, k, Eo2[i, j, k], E2[i, j, k])
        ade_update!(P3, J3, Q3, pp, dp, np3, nd3, 3, dt, i, j, k, Eo3[i, j, k], E3[i, j, k])
    end
end

"Constitutive solve for E^{n+1} from st.dD = D^{n+1}-D^n, plus ADE update."
function constitutive!(st::FDTD3D{T}, dt = st.dt) where {T}
    bk = st.backend; n = st.n; p = st.per
    mat = (st.mask, st.pp, st.dp, st.npa..., st.nda..., st.epsinf..., T(dt))
    if !st.nonlinear
        constit_lin!(bk)(st.E..., st.dD..., st.P..., st.J..., st.Pd..., mat...; ndrange = n)
        return st
    end
    geo = (n..., p..., st.int4)
    nlc = (st.c2..., st.chi3)
    interp_nodes!(bk)(st.B..., st.E..., geo...; ndrange = n)
    nl_nodes!(bk)(st.M..., st.E..., st.B..., st.mask, geo..., nlc..., false; ndrange = n)
    nl_rhs!(bk)(st.dD..., st.Eo..., st.E..., st.M..., st.P..., st.J..., st.Pd..., mat..., geo...; ndrange = n)
    corr = st.kerr === :energy
    scale = max(maximum(abs, st.E[1]), maximum(abs, st.E[2]), maximum(abs, st.E[3]), floatmin(T))
    it = 0; r = Inf; rprev = Inf
    while it < st.maxit
        nl_nodes!(bk)(st.M..., st.E..., st.B..., st.mask, geo..., nlc..., corr; ndrange = n)
        nl_iter!(bk)(st.E..., st.wA, st.dD..., st.M..., mat..., geo...; ndrange = n)
        it += 1
        # relative scale: |E| after the first sweep (covers E^n = 0, e.g. the first source steps)
        it == 1 && (scale = max(scale, maximum(abs, st.E[1]), maximum(abs, st.E[2]), maximum(abs, st.E[3])))
        r = maximum(st.wA)
        r <= st.tol * scale && break
        # stagnation at the round-off floor (no further contraction): stop
        (it > 2 && r > 0.5rprev && r <= 64 * eps(T) * scale) && break
        rprev = r
    end
    st.iters += it; st.solves += 1; st.maxres = max(st.maxres, r / scale)
    isfinite(r) || error("FDTD3D: constitutive solve produced non-finite E at t = $(st.t)")
    if r > st.tol * scale && r > 64 * eps(T) * scale
        st.fails += 1
        @warn "FDTD3D: constitutive solve not converged after $it sweeps (res/|E| = $(r / scale)); see st.fails" maxlog = 1
    end
    ade_all!(bk)(st.E..., st.Eo..., st.P..., st.J..., st.Pd..., st.mask, st.pp, st.dp, st.npa..., st.nda..., T(dt); ndrange = n)
    st
end

@kernel function plane_src!(D, @Const(prof), ax, m0, amp)
    p, q = @index(Global, NTuple)
    I = lidx(ax, m0, p, q)
    @inbounds D[I...] += amp * prof[p, q]
end
"""
    step!(st; src=nothing)
One leapfrog step. `src = (comp, ax, m0, prof, amp)`: soft current on the plane index m0 of axis ax,
D_comp += dt*amp*prof (prof: device array over the two other axes).
"""
function step!(st::FDTD3D{T}; src = nothing) where {T}
    update_H!(st)
    curl_H!(st)
    if src !== nothing
        c, ax, m0, prof, amp = src
        plane_src!(st.backend)(st.dD[c], prof, ax, m0, T(st.dt * amp); ndrange = size(prof))
    end
    constitutive!(st)
    st.t += st.dt
    st
end
"Composed symmetric step (Yoshida weights ws): H(w dt/2) E(w dt) H(w dt/2); periodic, no sources."
function step_composed!(st::FDTD3D, ws, dt = st.dt)
    for w in ws
        update_H!(st, w * dt / 2); curl_H!(st, w * dt); constitutive!(st, w * dt); update_H!(st, w * dt / 2)
    end
    st.t += dt
    st
end
synchronize(st::FDTD3D) = KA3.synchronize(st.backend)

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

@inline function en_comp(E, P, J, Pd, inside, pp, dp, np, nd, ε, ax, i, j, k)
    @inbounds begin
        e = E[i, j, k]
        u = (inside ? ε : one(e)) * e * e / 2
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
                                 @Const(J1), @Const(J2), @Const(J3), @Const(Q1), @Const(Q2), @Const(Q3), @Const(mask),
                                 @Const(pp), @Const(dp), np1, np2, np3, nd1, nd2, nd3, e1, e2, e3,
                                 n1, n2, n3, p1, p2, p3, int4, c31, c22, c33, chi3, nl)
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        μ = mask[i, j, k]; inside = μ != 0
        u = en_comp(E1, P1, J1, Q1, inside, pp, dp, np1, nd1, e1, 1, i, j, k) +
            en_comp(E2, P2, J2, Q2, inside, pp, dp, np2, nd2, e2, 2, i, j, k) +
            en_comp(E3, P3, J3, Q3, inside, pp, dp, np3, nd3, e3, 3, i, j, k)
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
    energy_density!(st.backend)(st.wB, st.E..., st.P..., st.J..., st.Pd..., st.mask, st.pp, st.dp, st.npa..., st.nda...,
                                st.epsinf..., st.n..., st.per..., st.int4, st.c2..., st.chi3, st.nonlinear; ndrange = st.n)
    Float64(sum(st.wB)) * Float64(st.h)^3
end
magnetic_cross(st::FDTD3D, Hold) = 0.5 * Float64(st.h)^3 * sum(Float64(dot(st.H[a], Hold[a])) for a in 1:3)
"Take one leapfrog step and return W^n = U_e(E^n,P^n,J^n) + 1/2 H^{n+1/2}.H^{n-1/2} (Hold: 3 scratch arrays)."
function step_energy!(st::FDTD3D, Hold; kw...)
    Ue = electric_energy(st)
    for a in 1:3; copyto!(Hold[a], st.H[a]); end
    step!(st; kw...)
    Ue + magnetic_cross(st, Hold)
end
