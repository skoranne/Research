# 2D TE_z FDTD (Hz, Ex, Ey) with dispersive (Pole2) ADEs, scattered-field plane-wave
# formulation, CPML, selectable staggered operator (yee2 / exp4 / compact4 / compact6), batched
# third dimension, KernelAbstractions (GPU or CPU). Included from scripts after `using MetaFD`;
# reuses MetaFD.AxisOp / deriv_x! / deriv_y! / tri_x! / tri_y! / cpml_profile of fdtd2d.jl.
#
# Normalised units (c = eps0 = mu0 = 1, length um, e^{-i w t}):
#   dHz/dt = dEx/dy - dEy/dx,   dDx/dt = dHz/dy,   dDy/dt = -dHz/dx
# Grid (node coordinates, node 1 at 0):  Ex[i,j] at ((i-1/2)h, (j-1)h);  Ey[i,j] at ((i-1)h, (j-1/2)h);
#                                        Hz[i,j] at ((i-1/2)h, (j-1/2)h).
#
# Scattered-field formulation: the incident pulse Einc solves Maxwell in the uniform background
# eps_bg (per batch member). Stored fields are scattered: H_s, D_s = D_tot - eps_bg Einc, E_s.
#   dHz_s/dt = curl E_s,  dD_s/dt = curl H_s    (exact, mu = 1 everywhere)
#   E_tot = constitutive(D_tot = D_s + eps_bg Einc),   E_s = E_tot - Einc
# so the incident field only enters at nodes whose material differs from the background; outside
# the scatterer E_s = D_s/eps_bg (no spurious source from incident/grid dispersion mismatch).
#
# Materials: background eps_bg, non-dispersive pixels (eps_inf map, w = 0), and ONE dispersive
# metal (eps_inf_m + Pole2 list) with per-E-node fill fraction w in [0,1] and normal weight nn = n_c^2
# (n = interface normal, c = the E component). Constitutive law of a node with 0 < w:
#   parallel ("volume" averaging, w-weighted pole strengths, eps_par = w eps_m + (1-w) eps_bg):
#       D = (w eps_inf_m + (1-w) eps_bg) E_p + sum_p P_p[w a0, w a1](E_p)
#   series (exact harmonic mean of the two sub-cells, D continuous across the interface):
#       D = eps_inf_m E_m + sum_p Q_p(E_m),   E_h = D/eps_bg,   E_s = w E_m + (1-w) E_h
#   node field  E = nn E_s + (1 - nn) E_p     (diagonal Kottke/Farjadpour anisotropic averaging:
#       1/eps_eff = nn/eps_harm + (1-nn)/eps_arith; nn = 0: pure volume weighting, staircase w in {0,1})
# Each branch has its own Crank–Nicolson ADE states driven by its own field (as nlmaxwell1d.jl):
#   J^{n+1} = (J^n (2-q) - dt b0 P^n + (dt a0/2 - a1) E^n + (dt a0/2 + a1) E^{n+1}) / q
#   P^{n+1} = P^n + dt/2 (J^n + J^{n+1}),   q = 1 + dt b1/2 + dt^2 b0/4
# -> both branch fields are linear in D^{n+1}: closed-form per node, no Newton.
using KernelAbstractions
import MetaFD: StaggeredScheme, AxisOp, cpml_profile

mutable struct FDTD2DTE{T, A3, A4, V, VF}
    nx::Int; ny::Int; nb::Int; h::T; dt::T
    scheme::StaggeredScheme
    periodic_x::Bool
    Hz::A3; Ex::A3; Ey::A3; Dx::A3; Dy::A3
    Px::A4; Jx::A4; Py::A4; Jy::A4          # parallel-branch ADE states
    Qx::A4; Kx::A4; Qy::A4; Ky::A4          # series-branch ADE states
    Epx::A3; Emx::A3; Epy::A3; Emy::A3      # branch driving fields (previous step)
    einfx::A3; einfy::A3; wx::A3; wy::A3; nnx::A3; nny::A3
    wA::A3; wB::A3
    ψHzx::A3; ψHzy::A3; ψEx::A3; ψEy::A3
    xf::AxisOp{V}; xb::AxisOp{V}; yf::AxisOp{V}; yb::AxisOp{V}
    bxE::V; axE::V; bxH::V; axH::V; byE::V; ayE::V; byH::V; ayH::V
    pmlx::Bool; pmly::Bool
    cn::Any; np::Int; einfm::Float64
    ebg::V; nh::VF; ebg_host::Vector{Float64}
    incdir::Int; x0::Float64           # incident along +x (E || y, incdir=1) or +y (E || x, incdir=2); phase origin
    f0::Float64; tw::Float64; t0::Float64; amp::Float64
    backend
    t::Float64
end

"Incident pulse waveform g(tau) (field amplitude in the background)."
te_pulse(st, τ) = st.amp * exp(-((τ - st.t0) / st.tw)^2) * sin(2π * st.f0 * (τ - st.t0))

"""
    FDTD2DTE(backend, T, h, einfx, einfy, wx, wy, metal, ebg; nnx=0, nny=0, scheme=:compact4,
             npml=40, periodic_x=false, courant=nothing, incdir=1, x0=0, f0=1/0.6, tw=0.6, t0=nothing)

(nx, ny, nb) host arrays at Ex / Ey nodes: `einf*` permittivity of non-dispersive pixels (used where
w = 0), `w*` metal fill fraction, `nn*` squared normal component (0 = volume averaging; see header).
`ebg` (length nb): background permittivity per batch member (incident medium and host sub-cell).
`t0` defaults to a delay making the pulse negligible at t = 0 within distance Lmax of x0.
"""
function FDTD2DTE(backend, ::Type{T}, h, einfx, einfy, wx, wy, metal::Material, ebg::AbstractVector;
                  nnx = nothing, nny = nothing, scheme = :compact4, npml = 40, periodic_x = false, courant = nothing,
                  incdir = 1, x0 = 0.0, f0 = 1 / 0.6, tw = 0.6, t0 = nothing, amp = 1.0, Lmax = nothing,
                  R = 1e-8) where {T}
    isempty(metal.debye) || error("Debye poles not supported in FDTD2DTE")
    nx, ny, nb = size(einfx)
    s = STAGGERED[scheme]
    ρ = stability_rho(s)
    emin = min(minimum(einfx), minimum(einfy), metal.eps_inf, 1.0)
    S = courant === nothing ? 0.95 / (sqrt(2) * ρ) * 0.9 * sqrt(emin) : courant
    dt = S * h
    Z() = KernelAbstractions.zeros(backend, T, nx, ny, nb)
    np = max(length(metal.poles), 1)
    Z4() = KernelAbstractions.zeros(backend, T, nx, ny, nb, np)
    cnh = zeros(5, np)
    for (p, pl) in enumerate(metal.poles)
        q = 1 + dt * pl.b1 / 2 + dt^2 * pl.b0 / 4
        cnh[:, p] = [(2 - q) / q, dt * pl.b0 / q, (dt * pl.a0 / 2 - pl.a1) / q, (dt * pl.a0 / 2 + pl.a1) / q, dt / 2]
    end
    npl = length(metal.poles)
    dv(v) = todev(backend, T, v)
    xf = AxisOp(backend, T, nx, s, h, periodic_x, true); xb = AxisOp(backend, T, nx, s, h, periodic_x, false)
    yf = AxisOp(backend, T, ny, s, h, false, true); yb = AxisOp(backend, T, ny, s, h, false, false)
    npx = periodic_x ? 0 : npml
    nref = sqrt(maximum(ebg))
    bxE, axE = cpml_profile(nx, npx, h, dt; half = false, nref = nref, R = R)
    bxH, axH = cpml_profile(nx, npx, h, dt; half = true, nref = nref, R = R)
    byE, ayE = cpml_profile(ny, npml, h, dt; half = false, nref = nref, R = R)
    byH, ayH = cpml_profile(ny, npml, h, dt; half = true, nref = nref, R = R)
    Lm = Lmax === nothing ? (incdir == 1 ? nx : ny) * h : Lmax
    t0 = t0 === nothing ? 5tw + sqrt(maximum(ebg)) * Lm : t0
    nnx = nnx === nothing ? zeros(size(einfx)) : nnx; nny = nny === nothing ? zeros(size(einfy)) : nny
    ex = dv(einfx)
    FDTD2DTE{T, typeof(ex), typeof(Z4()), typeof(xf.a), typeof(todev(backend, Float64, [1.0]))}(
        nx, ny, nb, T(h), T(dt), s, periodic_x,
        Z(), Z(), Z(), Z(), Z(), Z4(), Z4(), Z4(), Z4(), Z4(), Z4(), Z4(), Z4(), Z(), Z(), Z(), Z(),
        ex, dv(einfy), dv(wx), dv(wy), dv(nnx), dv(nny), Z(), Z(), Z(), Z(), Z(), Z(), xf, xb, yf, yb,
        dv(bxE), dv(axE), dv(bxH), dv(axH), dv(byE), dv(ayE), dv(byH), dv(ayH),
        npx > 0, npml > 0, dv(cnh), npl, Float64(metal.eps_inf), dv(Float64.(ebg)),
        todev(backend, Float64, sqrt.(Float64.(ebg))), Float64.(ebg), incdir, Float64(x0), Float64(f0),
        Float64(tw), Float64(t0), Float64(amp), backend, 0.0)
end

# ------------------------------------------------------------------ kernels
@inline function _te_h_cell!(Hz, dx, dy, ψx, ψy, bxH, axH, byH, ayH, dt, pmlx, pmly, i, j, k)
    @inbounds begin
        if pmlx && (axH[i] != zero(dx) || bxH[i] != zero(dx))
            p = bxH[i] * ψx[i, j, k] + axH[i] * dx; ψx[i, j, k] = p; dx += p
        end
        if pmly && (ayH[j] != zero(dy) || byH[j] != zero(dy))
            p = byH[j] * ψy[i, j, k] + ayH[j] * dy; ψy[i, j, k] = p; dy += p
        end
        Hz[i, j, k] += dt * (dy - dx)
    end
end
@kernel function te_upd_H!(Hz, @Const(dEyx), @Const(dExy), ψx, ψy, @Const(bxH), @Const(axH), @Const(byH), @Const(ayH),
                           dt, pmlx, pmly)
    i, j, k = @index(Global, NTuple)
    @inbounds _te_h_cell!(Hz, dEyx[i, j, k], dExy[i, j, k], ψx, ψy, bxH, axH, byH, ayH, dt, pmlx, pmly, i, j, k)
end
@kernel function te_upd_H_expl!(Hz, @Const(Ey), @Const(Ex), ψx, ψy, @Const(bxH), @Const(axH), @Const(byH), @Const(ayH),
                                @Const(ax), @Const(bx), @Const(ay), @Const(by), hasb, nx, ny, px, dt, pmlx, pmly)
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        dx = ax[i] * (MetaFD.gx(Ey, i + 1, j, k, nx, px) - Ey[i, j, k])
        dy = ay[j] * (MetaFD.gy(Ex, i, j + 1, k, ny, false) - Ex[i, j, k])
        if hasb
            dx += bx[i] * (MetaFD.gx(Ey, i + 2, j, k, nx, px) - MetaFD.gx(Ey, i - 1, j, k, nx, px))
            dy += by[j] * (MetaFD.gy(Ex, i, j + 2, k, ny, false) - MetaFD.gy(Ex, i, j - 1, k, ny, false))
        end
        _te_h_cell!(Hz, dx, dy, ψx, ψy, bxH, axH, byH, ayH, dt, pmlx, pmly, i, j, k)
    end
end

"CN pole branch: given D and the previous driving field eo, return the new field and update states."
@inline function cn_branch!(P, J, i, j, k, cn, np, wk, eo, Dt, einf)
    T = eltype(P)
    csum = zero(T); ksum = zero(T)
    @inbounds for p in 1:np
        q2 = cn[1, p]; dtb0 = cn[2, p]; cE0 = cn[3, p]; cE1 = cn[4, p]; hh = cn[5, p]
        jn = J[i, j, k, p]; pn = P[i, j, k, p]
        jc = jn * q2 - dtb0 * pn + wk * cE0 * eo
        csum += pn + hh * (jn + jc); ksum += hh * wk * cE1
    end
    en = (Dt - csum) / (einf + ksum)
    @inbounds for p in 1:np
        q2 = cn[1, p]; dtb0 = cn[2, p]; cE0 = cn[3, p]; cE1 = cn[4, p]; hh = cn[5, p]
        jn = J[i, j, k, p]; pn = P[i, j, k, p]
        jnew = jn * q2 - dtb0 * pn + wk * (cE0 * eo + cE1 * en)
        P[i, j, k, p] = pn + hh * (jn + jnew); J[i, j, k, p] = jnew
    end
    en
end

@inline function _te_e_cell!(E, D, P, J, Q, K, Ep, Em, d, ψ, bP, aP, pml, ax, sgn,
                             einf, w, nn, eb, cn, np, einfmT, dt, einc, i, j, k)
    T = eltype(E)
    @inbounds begin
        if pml
            l = ax == 1 ? i : j
            if aP[l] != zero(d) || bP[l] != zero(d)
                p = bP[l] * ψ[i, j, k] + aP[l] * d; ψ[i, j, k] = p; d += p
            end
        end
        Ds = D[i, j, k] + sgn * dt * d
        D[i, j, k] = Ds
        wk = w[i, j, k]; ei = einf[i, j, k]
        if wk == zero(T) && ei == eb
            E[i, j, k] = Ds / eb
        else
            Dt = Ds + T(eb * einc)
            if wk == zero(T)
                En = Dt / ei
            else
                nk = nn[i, j, k]; En = zero(T)
                if nk < one(T)
                    ep = cn_branch!(P, J, i, j, k, cn, np, wk, Ep[i, j, k], Dt, wk * einfmT + (one(T) - wk) * eb)
                    Ep[i, j, k] = ep; En += (one(T) - nk) * ep
                end
                if nk > zero(T)
                    em = cn_branch!(Q, K, i, j, k, cn, np, one(T), Em[i, j, k], Dt, einfmT)
                    Em[i, j, k] = em; En += nk * (wk * em + (one(T) - wk) * Dt / eb)
                end
            end
            E[i, j, k] = En - T(einc)
        end
    end
end

@inline function _te_einc_val(pol, w, einf, eb, incdir, i, j, k, offx, offy, h, tn, dt, nh, x0, t0, tw, f0, amp)
    T = eltype(w)
    @inbounds if pol && (w[i, j, k] != zero(T) || einf[i, j, k] != eb)
        c = incdir == 1 ? (i - 1 + offx) * h : (j - 1 + offy) * h
        τ = tn + dt - nh[k] * (c - x0) - t0
        return amp * exp(-(τ / tw)^2) * sinpi(2 * f0 * τ)
    end
    0.0
end

# E-component update. ax: derivative axis (1 = x for Ey, 2 = y for Ex); sgn: +1 (Ex) / -1 (Ey).
@kernel function te_upd_E!(E, D, P, J, Q, K, Ep, Em, @Const(dH), ψ, @Const(bP), @Const(aP), pml, ax, sgn,
                           @Const(einf), @Const(w), @Const(nn), @Const(ebg), @Const(nh), @Const(cn), np, einfm, dt,
                           tn, pol, incdir, x0, h, offx, offy, t0, tw, f0, amp)
    i, j, k = @index(Global, NTuple)
    T = eltype(E)
    @inbounds begin
        eb = ebg[k]
        einc = _te_einc_val(pol, w, einf, eb, incdir, i, j, k, offx, offy, h, tn, dt, nh, x0, t0, tw, f0, amp)
        _te_e_cell!(E, D, P, J, Q, K, Ep, Em, dH[i, j, k], ψ, bP, aP, pml, ax, sgn,
                    einf, w, nn, eb, cn, np, T(einfm), dt, einc, i, j, k)
    end
end

# Fused explicit E-component kernels (yee2 / exp4: eliminates wA, wB traffic!)
@kernel function te_upd_Ex_expl!(Ex, Dx, Px, Jx, Qx, Kx, Epx, Emx, @Const(Hz), ψ, @Const(bP), @Const(aP), pml,
                                 @Const(ay), @Const(by), hasb, ny,
                                 @Const(einf), @Const(w), @Const(nn), @Const(ebg), @Const(nh), @Const(cn), np, einfm, dt,
                                 tn, pol, incdir, x0, h, t0, tw, f0, amp)
    i, j, k = @index(Global, NTuple)
    T = eltype(Ex)
    @inbounds begin
        d = ay[j] * (Hz[i, j, k] - MetaFD.gy(Hz, i, j - 1, k, ny, false))
        if hasb
            d += by[j] * (MetaFD.gy(Hz, i, j + 1, k, ny, false) - MetaFD.gy(Hz, i, j - 2, k, ny, false))
        end
        eb = ebg[k]
        einc = _te_einc_val(pol, w, einf, eb, incdir, i, j, k, 0.5, 0.0, h, tn, dt, nh, x0, t0, tw, f0, amp)
        _te_e_cell!(Ex, Dx, Px, Jx, Qx, Kx, Epx, Emx, d, ψ, bP, aP, pml, 2, one(T),
                    einf, w, nn, eb, cn, np, T(einfm), dt, einc, i, j, k)
    end
end
@kernel function te_upd_Ey_expl!(Ey, Dy, Py, Jy, Qy, Ky, Epy, Emy, @Const(Hz), ψ, @Const(bP), @Const(aP), pml,
                                 @Const(ax), @Const(bx), hasb, nx, px,
                                 @Const(einf), @Const(w), @Const(nn), @Const(ebg), @Const(nh), @Const(cn), np, einfm, dt,
                                 tn, pol, incdir, x0, h, t0, tw, f0, amp)
    i, j, k = @index(Global, NTuple)
    T = eltype(Ey)
    @inbounds begin
        d = ax[i] * (Hz[i, j, k] - MetaFD.gx(Hz, i - 1, j, k, nx, px))
        if hasb
            d += bx[i] * (MetaFD.gx(Hz, i + 1, j, k, nx, px) - MetaFD.gx(Hz, i - 2, j, k, nx, px))
        end
        eb = ebg[k]
        einc = _te_einc_val(pol, w, einf, eb, incdir, i, j, k, 0.0, 0.5, h, tn, dt, nh, x0, t0, tw, f0, amp)
        _te_e_cell!(Ey, Dy, Py, Jy, Qy, Ky, Epy, Emy, d, ψ, bP, aP, pml, 1, -one(T),
                    einf, w, nn, eb, cn, np, T(einfm), dt, einc, i, j, k)
    end
end

function te_dx!(st::FDTD2DTE{T}, out, f, op, fwd::Bool) where {T}
    o = fwd ? (1, 0, 2, -1) : (0, -1, 1, -2)
    if op.tri
        MetaFD.dx_line!(st.backend)(out, f, op.a, op.b, op.hasb, op.lower, op.cprime, op.invden, op.z,
                                    st.nx, st.periodic_x, op.cyc, T(op.vn), T(op.den), o...; ndrange = (st.ny, st.nb))
    else
        MetaFD.deriv_x!(st.backend)(out, f, op.a, op.b, op.hasb, st.nx, st.periodic_x, o...; ndrange = size(f))
    end
    out
end
function te_dy!(st::FDTD2DTE{T}, out, f, op, fwd::Bool) where {T}
    o = fwd ? (1, 0, 2, -1) : (0, -1, 1, -2)
    if op.tri
        MetaFD.dy_line!(st.backend)(out, f, op.a, op.b, op.hasb, op.lower, op.cprime, op.invden, op.z,
                                    st.ny, false, op.cyc, T(op.vn), T(op.den), o...; ndrange = (st.nx, st.nb))
    else
        MetaFD.deriv_y!(st.backend)(out, f, op.a, op.b, op.hasb, st.ny, false, o...; ndrange = size(f))
    end
    out
end

function te_update_H!(st::FDTD2DTE{T}) where {T}
    if !st.xf.tri && !st.yf.tri
        te_upd_H_expl!(st.backend)(st.Hz, st.Ey, st.Ex, st.ψHzx, st.ψHzy, st.bxH, st.axH, st.byH, st.ayH,
                                   st.xf.a, st.xf.b, st.yf.a, st.yf.b, st.xf.hasb, st.nx, st.ny, st.periodic_x,
                                   T(st.dt), st.pmlx, st.pmly; ndrange = size(st.Hz))
        return st
    end
    te_dx!(st, st.wA, st.Ey, st.xf, true); te_dy!(st, st.wB, st.Ex, st.yf, true)
    te_upd_H!(st.backend)(st.Hz, st.wA, st.wB, st.ψHzx, st.ψHzy, st.bxH, st.axH, st.byH, st.ayH,
                          T(st.dt), st.pmlx, st.pmly; ndrange = size(st.Hz))
    st
end
function te_update_E!(st::FDTD2DTE{T}) where {T}
    if !st.yb.tri && !st.xb.tri
        te_upd_Ex_expl!(st.backend)(st.Ex, st.Dx, st.Px, st.Jx, st.Qx, st.Kx, st.Epx, st.Emx, st.Hz,
                                    st.ψEx, st.byE, st.ayE, st.pmly, st.yb.a, st.yb.b, st.yb.hasb, st.ny,
                                    st.einfx, st.wx, st.nnx, st.ebg, st.nh, st.cn, st.np, st.einfm, T(st.dt),
                                    st.t, st.incdir == 2, st.incdir, st.x0, Float64(st.h), st.t0, st.tw, st.f0, st.amp;
                                    ndrange = size(st.Ex))
        te_upd_Ey_expl!(st.backend)(st.Ey, st.Dy, st.Py, st.Jy, st.Qy, st.Ky, st.Epy, st.Emy, st.Hz,
                                    st.ψEy, st.bxE, st.axE, st.pmlx, st.xb.a, st.xb.b, st.xb.hasb, st.nx, st.periodic_x,
                                    st.einfy, st.wy, st.nny, st.ebg, st.nh, st.cn, st.np, st.einfm, T(st.dt),
                                    st.t, st.incdir == 1, st.incdir, st.x0, Float64(st.h), st.t0, st.tw, st.f0, st.amp;
                                    ndrange = size(st.Ey))
        return st
    end
    te_dy!(st, st.wA, st.Hz, st.yb, false); te_dx!(st, st.wB, st.Hz, st.xb, false)
    te_upd_E!(st.backend)(st.Ex, st.Dx, st.Px, st.Jx, st.Qx, st.Kx, st.Epx, st.Emx, st.wA,
                          st.ψEx, st.byE, st.ayE, st.pmly, 2, one(T),
                          st.einfx, st.wx, st.nnx, st.ebg, st.nh, st.cn, st.np, st.einfm, T(st.dt),
                          st.t, st.incdir == 2, st.incdir, st.x0, Float64(st.h), 0.5, 0.0, st.t0, st.tw, st.f0, st.amp;
                          ndrange = size(st.Ex))
    te_upd_E!(st.backend)(st.Ey, st.Dy, st.Py, st.Jy, st.Qy, st.Ky, st.Epy, st.Emy, st.wB,
                          st.ψEy, st.bxE, st.axE, st.pmlx, 1, -one(T),
                          st.einfy, st.wy, st.nny, st.ebg, st.nh, st.cn, st.np, st.einfm, T(st.dt),
                          st.t, st.incdir == 1, st.incdir, st.x0, Float64(st.h), 0.0, 0.5, st.t0, st.tw, st.f0, st.amp;
                          ndrange = size(st.Ey))
    st
end
"One leapfrog step: H^{n+1/2}, then D^{n+1} and the constitutive (ADE) solve for E^{n+1}."
function te_step!(st::FDTD2DTE)
    te_update_H!(st); te_update_E!(st); st.t += st.dt; st
end
te_sync(st::FDTD2DTE) = KernelAbstractions.synchronize(st.backend)

# ------------------------------------------------------------------ geometry helpers
"""
    subpixel(inside, nx, ny, h; offx=0, offy=0, ss=24) -> (w, n1sq, n2sq)

Fill fraction w of the h x h cell around each node (node coordinates ((i-1+offx)h, (j-1+offy)h))
for the region `inside(x, y)::Bool`, by ss x ss supersampling, and the squared x / y components
of the interface normal (direction from the cell centre to the centroid of the inside part) for
partially filled cells (0 elsewhere).
"""
function subpixel(inside, nx, ny, h; offx = 0.0, offy = 0.0, ss = 24, near = nothing)
    w = zeros(nx, ny); n1 = zeros(nx, ny); n2 = zeros(nx, ny)
    for j in 1:ny, i in 1:nx
        x = (i - 1 + offx) * h; y = (j - 1 + offy) * h
        near === nothing || near(x, y) || (w[i, j] = inside(x, y); continue)
        c = 0; sx = 0.0; sy = 0.0
        for b in 1:ss, a in 1:ss
            u = ((a - 0.5) / ss - 0.5); v = ((b - 0.5) / ss - 0.5)
            if inside(x + u * h, y + v * h)
                c += 1; sx += u; sy += v
            end
        end
        w[i, j] = c / ss^2
        if 0 < c < ss^2
            nr = hypot(sx, sy)
            nr > 0 && (n1[i, j] = (sx / nr)^2; n2[i, j] = (sy / nr)^2)
        end
    end
    w, n1, n2
end
"Staircase fill (1 if the node is inside)."
staircase_fill(inside, nx, ny, h; offx = 0.0, offy = 0.0) =
    [Float64(inside((i - 1 + offx) * h, (j - 1 + offy) * h)) for i in 1:nx, j in 1:ny]
"Disc helper: (w, nsq) at Ex (comp = 1) or Ey (comp = 2) nodes."
function disc_fraction(nx, ny, h, xc, yc, r; offx = 0.0, offy = 0.0, staircase = false, ss = 24)
    ins(x, y) = hypot(x - xc, y - yc) <= r
    staircase && return staircase_fill(ins, nx, ny, h; offx = offx, offy = offy)
    subpixel(ins, nx, ny, h; offx = offx, offy = offy, ss = ss, near = (x, y) -> abs(hypot(x - xc, y - yc) - r) < 0.75h)[1]
end

# ------------------------------------------------------------------ flux box (DFT) monitor
@kernel function te_gather_E!(g, @Const(Ex), @Const(Ey), iL, iR, jB, jT)
    m, k = @index(Global, NTuple)
    My = jT - jB; Mx = iR - iL
    @inbounds if m <= My
        g[m, k] = Ey[iR, jB + m - 1, k]
    elseif m <= 2My
        g[m, k] = Ey[iL, jB + m - My - 1, k]
    elseif m <= 2My + Mx
        g[m, k] = Ex[iL + m - 2My - 1, jT, k]
    else
        g[m, k] = Ex[iL + m - 2My - Mx - 1, jB, k]
    end
end
@kernel function te_gather_H!(g, @Const(Hz), iL, iR, jB, jT)
    m, k = @index(Global, NTuple)
    My = jT - jB; Mx = iR - iL
    @inbounds if m <= My
        j = jB + m - 1; g[m, k] = (Hz[iR - 1, j, k] + Hz[iR, j, k]) / 2
    elseif m <= 2My
        j = jB + m - My - 1; g[m, k] = (Hz[iL - 1, j, k] + Hz[iL, j, k]) / 2
    elseif m <= 2My + Mx
        i = iL + m - 2My - 1; g[m, k] = (Hz[i, jT - 1, k] + Hz[i, jT, k]) / 2
    else
        i = iL + m - 2My - Mx - 1; g[m, k] = (Hz[i, jB - 1, k] + Hz[i, jB, k]) / 2
    end
end
@kernel function te_dft!(Re, Im, @Const(g), @Const(ω), t, wgt)
    m, f, k = @index(Global, NTuple)
    @inbounds begin
        v = Float64(g[m, k]) * wgt; ph = ω[f] * t
        Re[m, f, k] += v * cos(ph); Im[m, f, k] += v * sin(ph)
    end
end

"""
Closed rectangular flux contour on integer nodes iL < iR (x) and jB < jT (y): right/left sides
carry Ey and Hz (averaged across the line), top/bottom carry Ex and Hz. DFT (sum F e^{+i w t} dt)
of the scattered fields every `stride` steps at the correct time stamps (E: t_n, H: t_{n+1/2}).
"""
mutable struct FluxBox{G, A, W}
    iL::Int; iR::Int; jB::Int; jT::Int; M::Int
    gE::G; gH::G
    ReE::A; ImE::A; ReH::A; ImH::A
    ω::W; ωh::Vector{Float64}
    stride::Int
end
function FluxBox(st::FDTD2DTE{T}, iL, iR, jB, jT, ω::AbstractVector; stride = 1) where {T}
    M = 2 * (jT - jB) + 2 * (iR - iL); nf = length(ω); be = st.backend
    Z() = KernelAbstractions.zeros(be, Float64, M, nf, st.nb)
    FluxBox(iL, iR, jB, jT, M, KernelAbstractions.zeros(be, T, M, st.nb), KernelAbstractions.zeros(be, T, M, st.nb),
            Z(), Z(), Z(), Z(), todev(be, Float64, collect(Float64, ω)), collect(Float64, ω), stride)
end
function dft_H!(fb::FluxBox, st::FDTD2DTE, t)
    wgt = fb.stride * Float64(st.dt)
    if st.backend isa CPU
        Hz = st.Hz; gH = fb.gH; ReH = fb.ReH; ImH = fb.ImH
        iL, iR, jB, jT = fb.iL, fb.iR, fb.jB, fb.jT
        My = jT - jB; Mx = iR - iL; M = fb.M; ω = fb.ωh; nf = length(ω)
        @inbounds for k in 1:st.nb
            for m in 1:My; j = jB + m - 1; gH[m, k] = (Hz[iR - 1, j, k] + Hz[iR, j, k]) / 2; end
            for m in 1:My; j = jB + m - 1; gH[My + m, k] = (Hz[iL - 1, j, k] + Hz[iL, j, k]) / 2; end
            for m in 1:Mx; i = iL + m - 1; gH[2My + m, k] = (Hz[i, jT - 1, k] + Hz[i, jT, k]) / 2; end
            for m in 1:Mx; i = iL + m - 1; gH[2My + Mx + m, k] = (Hz[i, jB - 1, k] + Hz[i, jB, k]) / 2; end
        end
        @inbounds for f in 1:nf
            ph = ω[f] * t; c = cos(ph) * wgt; s = sin(ph) * wgt
            for k in 1:st.nb
                @simd for m in 1:M
                    v = Float64(gH[m, k])
                    ReH[m, f, k] += v * c; ImH[m, f, k] += v * s
                end
            end
        end
        return nothing
    end
    te_gather_H!(st.backend)(fb.gH, st.Hz, fb.iL, fb.iR, fb.jB, fb.jT; ndrange = (fb.M, st.nb))
    te_dft!(st.backend)(fb.ReH, fb.ImH, fb.gH, fb.ω, t, wgt; ndrange = size(fb.ReH))
end
function dft_E!(fb::FluxBox, st::FDTD2DTE, t)
    wgt = fb.stride * Float64(st.dt)
    if st.backend isa CPU
        Ex = st.Ex; Ey = st.Ey; gE = fb.gE; ReE = fb.ReE; ImE = fb.ImE
        iL, iR, jB, jT = fb.iL, fb.iR, fb.jB, fb.jT
        My = jT - jB; Mx = iR - iL; M = fb.M; ω = fb.ωh; nf = length(ω)
        @inbounds for k in 1:st.nb
            for m in 1:My; gE[m, k] = Ey[iR, jB + m - 1, k]; end
            for m in 1:My; gE[My + m, k] = Ey[iL, jB + m - 1, k]; end
            for m in 1:Mx; gE[2My + m, k] = Ex[iL + m - 1, jT, k]; end
            for m in 1:Mx; gE[2My + Mx + m, k] = Ex[iL + m - 1, jB, k]; end
        end
        @inbounds for f in 1:nf
            ph = ω[f] * t; c = cos(ph) * wgt; s = sin(ph) * wgt
            for k in 1:st.nb
                @simd for m in 1:M
                    v = Float64(gE[m, k])
                    ReE[m, f, k] += v * c; ImE[m, f, k] += v * s
                end
            end
        end
        return nothing
    end
    te_gather_E!(st.backend)(fb.gE, st.Ex, st.Ey, fb.iL, fb.iR, fb.jB, fb.jT; ndrange = (fb.M, st.nb))
    te_dft!(st.backend)(fb.ReE, fb.ImE, fb.gE, fb.ω, t, wgt; ndrange = size(fb.ReE))
end

"Continuous FT  G(w) = int g(t) e^{i w t} dt of the incident waveform (fine trapezoid, exact to round-off)."
function pulse_spectrum(st::FDTD2DTE, ω)
    τs = range(st.t0 - 9st.tw, st.t0 + 9st.tw; length = 20001); dτ = step(τs)
    [sum(te_pulse(st, τ) * cis(w * τ) for τ in τs) * dτ for w in ω]
end

"""
    run_scatter!(st, fb; T_end, every=0) -> (σsca, σabs, σext) [nf x nb], cross sections per unit
length (um) for incident along +x (incdir = 1). Absorption = -net flux of the total field,
scattering = net flux of the scattered field.
"""
function run_scatter!(st::FDTD2DTE, fb::FluxBox; T_end, progress = false)
    st.incdir == 1 || error("run_scatter!: incdir = 1 only")
    nsteps = ceil(Int, T_end / st.dt)
    for n in 1:nsteps
        te_update_H!(st)
        n % fb.stride == 0 && dft_H!(fb, st, st.t + st.dt / 2)
        te_update_E!(st); st.t += st.dt
        n % fb.stride == 0 && dft_E!(fb, st, st.t)
        if progress && n % 20000 == 0
            te_sync(st); @printf("    step %d / %d  t = %.2f  max|Hz| = %.3e\n", n, nsteps, st.t, maximum(abs, Array(st.Hz)))
        end
    end
    te_sync(st)
    flux_cross_sections(st, fb)
end

function flux_cross_sections(st::FDTD2DTE, fb::FluxBox)
    E = Array(fb.ReE) .+ im .* Array(fb.ImE); H = Array(fb.ReH) .+ im .* Array(fb.ImH)
    h = Float64(st.h); ω = fb.ωh; nf = length(ω); nb = st.nb
    My = fb.jT - fb.jB; Mx = fb.iR - fb.iL
    R = 1:My; L = My+1:2My; Tp = 2My+1:2My+Mx; B = 2My+Mx+1:2My+2Mx
    xR = (fb.iR - 1) * h; xL = (fb.iL - 1) * h
    xT = [(i - 1 + 0.5) * h for i in fb.iL:fb.iR-1]
    G = pulse_spectrum(st, ω)
    σs = zeros(nf, nb); σa = zeros(nf, nb)
    for k in 1:nb, f in 1:nf
        nh = sqrt(st.ebg_host[k]); w = ω[f]
        ph(x) = G[f] * cis(w * nh * (x - st.x0))
        Ei = zeros(ComplexF64, fb.M); Hi = zeros(ComplexF64, fb.M)
        Ei[R] .= ph(xR); Hi[R] .= nh * ph(xR); Ei[L] .= ph(xL); Hi[L] .= nh * ph(xL)
        Hi[Tp] .= nh .* ph.(xT); Hi[B] .= nh .* ph.(xT)
        flux(e, hh) = 0.5h * real(sum(e[R] .* conj.(hh[R])) - sum(e[L] .* conj.(hh[L])) -
                                  sum(e[Tp] .* conj.(hh[Tp])) + sum(e[B] .* conj.(hh[B])))
        es = E[:, f, k]; hs = H[:, f, k]
        I0 = 0.5 * nh * abs2(G[f])
        σs[f, k] = flux(es, hs) / I0
        σa[f, k] = -flux(es .+ Ei, hs .+ Hi) / I0
    end
    σs, σa, σs .+ σa
end
