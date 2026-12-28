# 2D TM_z FDTD (Ez, Hx, Hy) with a selectable staggered spatial operator (Yee-2, explicit-4,
# compact-4, compact-6), CPML, batched independent problems (third array dimension), written
# with KernelAbstractions so the same code runs on CUDA GPUs and on CPU threads.
#
# Normalised units (MEEP convention): c = eps0 = mu0 = 1, lengths in um, frequency f = 1/lambda.
#   dHx/dt = -dEz/dy,   dHy/dt = dEz/dx,   dEz/dt = (dHy/dx - dHx/dy)/eps
# Grid: Ez[i,j] at (i h, j h); Hx[i,j] at (i h, (j+1/2) h); Hy[i,j] at ((i+1/2) h, j h).

todev(backend, ::Type{T}, v::AbstractArray) where {T} = (d = KernelAbstractions.allocate(backend, T, size(v)); copyto!(d, T.(v)); d)

"Per-axis operator data (1/h folded in) for one staggered direction."
struct AxisOp{V}
    a::V; b::V                     # per-row coefficients (b already divided by 3)
    hasb::Bool                     # wide 4-point stencil (exp4, compact6)
    tri::Bool                      # needs tridiagonal solve
    lower::V; cprime::V; invden::V # Thomas data
    cyc::Bool; z::V; vn::Float64; den::Float64   # Float64 so Float64 runs stay exact
end
function AxisOp(backend, T, n::Int, s::StaggeredScheme, h, periodic::Bool, fwd::Bool)
    a = fill(s.a / h, n); b = fill(s.b / 3 / h, n)
    expl = Int[]
    if !periodic
        expl = fwd ? [1, n - 1, n] : [1, 2, n]
        for r in expl; a[r] = 1 / h; b[r] = 0; end
    end
    F = TriFactor(n, s.α; periodic = periodic, explicit_rows = expl)
    AxisOp(todev(backend, T, a), todev(backend, T, b), s.b != 0, s.α != 0,
           todev(backend, T, F.lower), todev(backend, T, F.cprime), todev(backend, T, F.invden),
           F.periodic, todev(backend, T, F.z), Float64(F.vn), Float64(F.den))
end

"CPML coefficient vectors (b, a) at integer (`half=false`) or half nodes along an axis."
function cpml_profile(n, npml, h, dt; half::Bool, m = 3, R = 1e-8, amax = 0.05, nref = 1.0)
    d = npml * h
    # The stretch s = 1 + σ/(α + iω) already attenuates in proportion to the local wavenumber n k0,
    # so σmax must NOT be scaled by n (doing so gives R ≈ R0^(n²) with a steeper, more reflective
    # grading). `nref` is accepted for API compatibility and ignored.
    σmax = -(m + 1) * log(R) / (2d)
    bb = ones(n); aa = zeros(n)
    npml == 0 && return bb, aa
    for i in 1:n
        x = (i - 1 + (half ? 0.5 : 0.0)) * h        # coordinate of the node, origin at node 1
        L = (npml - 0.5) * h; Rr = (n - 1 - npml + 0.5) * h
        u = x < L ? (L - x) / d : x > Rr ? (x - Rr) / d : 0.0
        u = clamp(u, 0, 1)
        σ = σmax * u^m; α = amax * (1 - u)
        if σ > 0
            bb[i] = exp(-(σ + α) * dt)
            aa[i] = σ / (σ + α) * (bb[i] - 1)
        end
    end
    bb, aa
end

mutable struct FDTD2D{T, A3, V}
    nx::Int; ny::Int; nb::Int; h::T; dt::T
    scheme::StaggeredScheme
    periodic_x::Bool
    periodic_y::Bool
    Ez::A3; Hx::A3; Hy::A3; invε::A3
    wA::A3; wB::A3
    ψHx::A3; ψHy::A3; ψEx::A3; ψEy::A3
    xf::AxisOp{V}; xb::AxisOp{V}; yf::AxisOp{V}; yb::AxisOp{V}
    bxE::V; axE::V; bxH::V; axH::V; byE::V; ayE::V; byH::V; ayH::V
    pmlx::Bool; pmly::Bool
    backend
    t::Float64
end

"""
    FDTD2D(backend, T, eps::Array{<:Real,3}, h; scheme=:compact4, periodic_x=true,
           npml_x=0, npml_y=20, courant=nothing)

`eps` is (nx, ny, nb) relative permittivity at Ez nodes (host array, copied to the device).
"""
function FDTD2D(backend, ::Type{T}, eps::AbstractArray{<:Real, 3}, h; scheme = :compact4, periodic_x = true,
                npml_x = 0, npml_y = 20, courant = nothing, nref_pml = 1.0, periodic_y = false) where {T}
    nx, ny, nb = size(eps)
    s = STAGGERED[scheme]
    ρ = stability_rho(s)
    S = courant === nothing ? 0.95 / (sqrt(2) * ρ) * 0.9 : courant
    dt = S * h
    Z() = KernelAbstractions.zeros(backend, T, nx, ny, nb)
    invε = todev(backend, T, 1 ./ eps)
    xf = AxisOp(backend, T, nx, s, h, periodic_x, true); xb = AxisOp(backend, T, nx, s, h, periodic_x, false)
    yf = AxisOp(backend, T, ny, s, h, periodic_y, true); yb = AxisOp(backend, T, ny, s, h, periodic_y, false)
    bxE, axE = cpml_profile(nx, npml_x, h, dt; half = false, nref = nref_pml)
    bxH, axH = cpml_profile(nx, npml_x, h, dt; half = true, nref = nref_pml)
    byE, ayE = cpml_profile(ny, npml_y, h, dt; half = false, nref = nref_pml)
    byH, ayH = cpml_profile(ny, npml_y, h, dt; half = true, nref = nref_pml)
    dv(v) = todev(backend, T, v)
    FDTD2D{T, typeof(invε), typeof(xf.a)}(nx, ny, nb, T(h), T(dt), s, periodic_x, periodic_y,
        Z(), Z(), Z(), invε, Z(), Z(), Z(), Z(), Z(), Z(), xf, xb, yf, yb,
        dv(bxE), dv(axE), dv(bxH), dv(axH), dv(byE), dv(ayE), dv(byH), dv(ayH),
        npml_x > 0 && !periodic_x, npml_y > 0 && !periodic_y, backend, 0.0)
end

# ------------------------------------------------------------------ kernels
@inline wrap_i(i, n) = n == 1 ? 1 : (i < 1 ? i + n : (i > n ? i - n : i))
@inline function gx(f, i, j, k, n, per)
    if per
        return @inbounds f[wrap_i(i, n), j, k]
    else
        return (1 <= i <= n) ? (@inbounds f[i, j, k]) : zero(eltype(f))
    end
end
@inline function gy(f, i, j, k, n, per)
    if per
        return @inbounds f[i, wrap_i(j, n), k]
    else
        return (1 <= j <= n) ? (@inbounds f[i, j, k]) : zero(eltype(f))
    end
end
@inline function _sm_y_s(d, n, vn, den, i, k)
    @inbounds s = (d[i, 1, k] + vn * d[i, n, k]) / den
    s
end
@inline function _upd_hx_cell!(Hx, dy, ψx, byH, ayH, dt, pmly, i, j, k)
    @inbounds begin
        if pmly && (ayH[j] != zero(dy) || byH[j] != zero(dy))
            p = byH[j] * ψx[i, j, k] + ayH[j] * dy; ψx[i, j, k] = p; dy += p
        end
        Hx[i, j, k] -= dt * dy
    end
end
@inline function _upd_hy_cell!(Hy, dx, ψy, bxH, axH, dt, pmlx, i, j, k)
    @inbounds begin
        if pmlx && (axH[i] != zero(dx) || bxH[i] != zero(dx))
            p = bxH[i] * ψy[i, j, k] + axH[i] * dx; ψy[i, j, k] = p; dx += p
        end
        Hy[i, j, k] += dt * dx
    end
end
@inline function _upd_h_cell!(Hx, Hy, dy, dx, ψx, ψy, byH, ayH, bxH, axH, dt, pmly, pmlx, i, j, k)
    _upd_hx_cell!(Hx, dy, ψx, byH, ayH, dt, pmly, i, j, k)
    _upd_hy_cell!(Hy, dx, ψy, bxH, axH, dt, pmlx, i, j, k)
end
@inline function _upd_e_cell!(Ez, invε, dx, dy, ψx, ψy, bxE, axE, byE, ayE, dt, pmlx, pmly, i, j, k)
    @inbounds begin
        if pmlx && (axE[i] != zero(dx) || bxE[i] != zero(dx))
            p = bxE[i] * ψx[i, j, k] + axE[i] * dx; ψx[i, j, k] = p; dx += p
        end
        if pmly && (ayE[j] != zero(dy) || byE[j] != zero(dy))
            p = byE[j] * ψy[i, j, k] + ayE[j] * dy; ψy[i, j, k] = p; dy += p
        end
        Ez[i, j, k] += dt * invε[i, j, k] * (dx - dy)
    end
end

# out = a*(f[i+o1]-f[i+o0]) + b*(f[i+o2]-f[i+om]); fwd: (1,0,2,-1), bwd: (0,-1,1,-2)
@kernel function deriv_x!(out, @Const(f), @Const(a), @Const(b), hasb, n, per, o1, o0, o2, om)
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        v = a[i] * (gx(f, i + o1, j, k, n, per) - gx(f, i + o0, j, k, n, per))
        if hasb
            v += b[i] * (gx(f, i + o2, j, k, n, per) - gx(f, i + om, j, k, n, per))
        end
        out[i, j, k] = v
    end
end
@kernel function deriv_y!(out, @Const(f), @Const(a), @Const(b), hasb, n, per, o1, o0, o2, om)
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        v = a[j] * (gy(f, i, j + o1, k, n, per) - gy(f, i, j + o0, k, n, per))
        if hasb
            v += b[j] * (gy(f, i, j + o2, k, n, per) - gy(f, i, j + om, k, n, per))
        end
        out[i, j, k] = v
    end
end
# Thomas sweeps along x (one work-item per (j,k) line) and along y (per (i,k) line)
@kernel function tri_x!(d, @Const(lo), @Const(cp), @Const(inv), @Const(z), n, cyc, vn, den)
    j, k = @index(Global, NTuple)
    @inbounds begin
        prev = d[1, j, k] * inv[1]; d[1, j, k] = prev
        for i in 2:n
            prev = (d[i, j, k] - lo[i] * prev) * inv[i]; d[i, j, k] = prev
        end
        for i in n-1:-1:1
            prev = d[i, j, k] - cp[i] * prev; d[i, j, k] = prev
        end
        if cyc
            s = (d[1, j, k] + vn * d[n, j, k]) / den
            for i in 1:n
                d[i, j, k] -= s * z[i]
            end
        end
    end
end
@kernel function tri_y!(d, @Const(lo), @Const(cp), @Const(inv), @Const(z), n, cyc, vn, den)
    i, k = @index(Global, NTuple)
    @inbounds begin
        prev = d[i, 1, k] * inv[1]; d[i, 1, k] = prev
        for j in 2:n
            prev = (d[i, j, k] - lo[j] * prev) * inv[j]; d[i, j, k] = prev
        end
        for j in n-1:-1:1
            prev = d[i, j, k] - cp[j] * prev; d[i, j, k] = prev
        end
        if cyc
            s = _sm_y_s(d, n, vn, den, i, k)
            for j in 1:n
                d[i, j, k] -= s * z[j]
            end
        end
    end
end
# Fused deriv + Thomas + Sherman-Morrison per line (halves memory traffic for compact4/compact6)
@kernel function dx_line!(d, @Const(f), @Const(a), @Const(b), hasb, @Const(lo), @Const(cp), @Const(inv), @Const(z),
                          n, per, cyc, vn, den, o1, o0, o2, om)
    j, k = @index(Global, NTuple)
    @inbounds begin
        prev = zero(eltype(d))
        for i in 1:n
            r = a[i] * (gx(f, i + o1, j, k, n, per) - gx(f, i + o0, j, k, n, per))
            if hasb
                r += b[i] * (gx(f, i + o2, j, k, n, per) - gx(f, i + om, j, k, n, per))
            end
            prev = i == 1 ? r * inv[1] : (r - lo[i] * prev) * inv[i]
            d[i, j, k] = prev
        end
        for i in n-1:-1:1
            prev = d[i, j, k] - cp[i] * prev; d[i, j, k] = prev
        end
        if cyc
            s = (d[1, j, k] + vn * d[n, j, k]) / den
            for i in 1:n
                d[i, j, k] -= s * z[i]
            end
        end
    end
end
@kernel function dy_line!(d, @Const(f), @Const(a), @Const(b), hasb, @Const(lo), @Const(cp), @Const(inv), @Const(z),
                          n, per, cyc, vn, den, o1, o0, o2, om)
    i, k = @index(Global, NTuple)
    @inbounds begin
        prev = zero(eltype(d))
        for j in 1:n
            r = a[j] * (gy(f, i, j + o1, k, n, per) - gy(f, i, j + o0, k, n, per))
            if hasb
                r += b[j] * (gy(f, i, j + o2, k, n, per) - gy(f, i, j + om, k, n, per))
            end
            prev = j == 1 ? r * inv[1] : (r - lo[j] * prev) * inv[j]
            d[i, j, k] = prev
        end
        for j in n-1:-1:1
            prev = d[i, j, k] - cp[j] * prev; d[i, j, k] = prev
        end
        if cyc
            s = _sm_y_s(d, n, vn, den, i, k)
            for j in 1:n
                d[i, j, k] -= s * z[j]
            end
        end
    end
end
@kernel function upd_H!(Hx, Hy, @Const(dEy), @Const(dEx), ψx, ψy, @Const(byH), @Const(ayH), @Const(bxH), @Const(axH),
                        dt, pmly, pmlx)
    i, j, k = @index(Global, NTuple)
    @inbounds _upd_h_cell!(Hx, Hy, dEy[i, j, k], dEx[i, j, k], ψx, ψy, byH, ayH, bxH, axH, dt, pmly, pmlx, i, j, k)
end
@kernel function upd_E!(Ez, @Const(invε), @Const(dHyx), @Const(dHxy), ψx, ψy, @Const(bxE), @Const(axE), @Const(byE), @Const(ayE),
                        dt, pmlx, pmly)
    i, j, k = @index(Global, NTuple)
    @inbounds _upd_e_cell!(Ez, invε, dHyx[i, j, k], dHxy[i, j, k], ψx, ψy, bxE, axE, byE, ayE, dt, pmlx, pmly, i, j, k)
end
# Fused single-kernel curl+update for explicit schemes (yee2 / exp4): eliminates wA, wB traffic
@kernel function upd_H_expl!(Hx, Hy, @Const(Ez), ψx, ψy, @Const(byH), @Const(ayH), @Const(bxH), @Const(axH),
                             @Const(ax), @Const(bx), @Const(ay), @Const(by), hasb, nx, ny, px, py, dt, pmly, pmlx)
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        ez = Ez[i, j, k]
        dy = ay[j] * (gy(Ez, i, j + 1, k, ny, py) - ez)
        dx = ax[i] * (gx(Ez, i + 1, j, k, nx, px) - ez)
        if hasb
            dy += by[j] * (gy(Ez, i, j + 2, k, ny, py) - gy(Ez, i, j - 1, k, ny, py))
            dx += bx[i] * (gx(Ez, i + 2, j, k, nx, px) - gx(Ez, i - 1, j, k, nx, px))
        end
        _upd_h_cell!(Hx, Hy, dy, dx, ψx, ψy, byH, ayH, bxH, axH, dt, pmly, pmlx, i, j, k)
    end
end
@kernel function upd_E_expl!(Ez, @Const(invε), @Const(Hy), @Const(Hx), ψx, ψy, @Const(bxE), @Const(axE), @Const(byE), @Const(ayE),
                             @Const(ax), @Const(bx), @Const(ay), @Const(by), hasb, nx, ny, px, py, dt, pmlx, pmly)
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        dx = ax[i] * (Hy[i, j, k] - gx(Hy, i - 1, j, k, nx, px))
        dy = ay[j] * (Hx[i, j, k] - gy(Hx, i, j - 1, k, ny, py))
        if hasb
            dx += bx[i] * (gx(Hy, i + 1, j, k, nx, px) - gx(Hy, i - 2, j, k, nx, px))
            dy += by[j] * (gy(Hx, i, j + 1, k, ny, py) - gy(Hx, i, j - 2, k, ny, py))
        end
        _upd_e_cell!(Ez, invε, dx, dy, ψx, ψy, bxE, axE, byE, ayE, dt, pmlx, pmly, i, j, k)
    end
end
@kernel function add_line!(Ez, @Const(prof), @Const(invε), j0, amp)
    i, k = @index(Global, NTuple)
    @inbounds Ez[i, j0, k] += amp * prof[i] * invε[i, j0, k]
end
@kernel function line_avg!(series, @Const(Ez), j0, n, nx)
    k = @index(Global)
    s = zero(eltype(Ez))
    @inbounds for i in 1:nx
        s += Ez[i, j0, k]
    end
    @inbounds series[n, k] = s / nx
end
@kernel function dft_acc!(Re, Im, @Const(F), c, s)
    I = @index(Global, Linear)
    @inbounds begin
        Re[I] += F[I] * c
        Im[I] += F[I] * s       # sum F e^{+i w t}: complex amplitude A for fields Re[A e^{-i w t}]
    end
end

# ------------------------------------------------------------------ operator application
function dx!(st::FDTD2D{T}, out, f, op::AxisOp, fwd::Bool) where {T}
    o = fwd ? (1, 0, 2, -1) : (0, -1, 1, -2)
    if op.tri
        dx_line!(st.backend)(out, f, op.a, op.b, op.hasb, op.lower, op.cprime, op.invden, op.z,
                             st.nx, st.periodic_x, op.cyc, T(op.vn), T(op.den), o...; ndrange = (st.ny, st.nb))
    else
        deriv_x!(st.backend)(out, f, op.a, op.b, op.hasb, st.nx, st.periodic_x, o...; ndrange = size(f))
    end
    out
end
function dy!(st::FDTD2D{T}, out, f, op::AxisOp, fwd::Bool) where {T}
    o = fwd ? (1, 0, 2, -1) : (0, -1, 1, -2)
    if op.tri
        dy_line!(st.backend)(out, f, op.a, op.b, op.hasb, op.lower, op.cprime, op.invden, op.z,
                             st.ny, st.periodic_y, op.cyc, T(op.vn), T(op.den), o...; ndrange = (st.nx, st.nb))
    else
        deriv_y!(st.backend)(out, f, op.a, op.b, op.hasb, st.ny, st.periodic_y, o...; ndrange = size(f))
    end
    out
end

function update_H!(st::FDTD2D{T}, dt = st.dt) where {T}
    d = T(dt)
    if !st.xf.tri && !st.yf.tri
        upd_H_expl!(st.backend)(st.Hx, st.Hy, st.Ez, st.ψHx, st.ψHy, st.byH, st.ayH, st.bxH, st.axH,
                                st.xf.a, st.xf.b, st.yf.a, st.yf.b, st.xf.hasb, st.nx, st.ny, st.periodic_x, st.periodic_y,
                                d, st.pmly, st.pmlx; ndrange = size(st.Ez))
        return st
    end
    dy!(st, st.wA, st.Ez, st.yf, true); dx!(st, st.wB, st.Ez, st.xf, true)
    upd_H!(st.backend)(st.Hx, st.Hy, st.wA, st.wB, st.ψHx, st.ψHy, st.byH, st.ayH, st.bxH, st.axH,
                       d, st.pmly, st.pmlx; ndrange = size(st.Ez))
    st
end
function update_E!(st::FDTD2D{T}, dt = st.dt) where {T}
    d = T(dt)
    if !st.xb.tri && !st.yb.tri
        upd_E_expl!(st.backend)(st.Ez, st.invε, st.Hy, st.Hx, st.ψEx, st.ψEy, st.bxE, st.axE, st.byE, st.ayE,
                                st.xb.a, st.xb.b, st.yb.a, st.yb.b, st.xb.hasb, st.nx, st.ny, st.periodic_x, st.periodic_y,
                                d, st.pmlx, st.pmly; ndrange = size(st.Ez))
        return st
    end
    dx!(st, st.wA, st.Hy, st.xb, false); dy!(st, st.wB, st.Hx, st.yb, false)
    upd_E!(st.backend)(st.Ez, st.invε, st.wA, st.wB, st.ψEx, st.ψEy, st.bxE, st.axE, st.byE, st.ayE,
                       d, st.pmlx, st.pmly; ndrange = size(st.Ez))
    st
end
"One standard leapfrog step (H at half steps)."
function step!(st::FDTD2D)
    update_H!(st); update_E!(st); st.t += st.dt; st
end
"Soft line source Ez[:, j0, :] += dt*amp*prof[i]/eps  (prof on device, length nx)."
function add_line_source!(st::FDTD2D{T}, prof, j0, amp) where {T}
    add_line!(st.backend)(st.Ez, prof, st.invε, j0, T(st.dt * amp); ndrange = (st.nx, st.nb))
end

# Yoshida composition coefficients (symmetric KDK leapfrog -> order 4 / 6), used for the
# convergence study so that the time error does not mask the spatial order.
const YOSHIDA4 = let w1 = 1 / (2 - 2^(1 / 3)); [w1, 1 - 2w1, w1] end
# Yoshida (1990) solution A: w1, w2, w3 as in the paper; the OUTER stage weight is w3 = 0.7845.
const YOSHIDA6 = let w1 = -1.17767998417887, w2 = 0.235573213359357, w3 = 0.784513610477560
    w0 = 1 - 2 * (w1 + w2 + w3); [w3, w2, w1, w0, w1, w2, w3]
end
"Composed symmetric step: for each weight w: H(w dt/2) E(w dt) H(w dt/2). No PML."
function step_composed!(st::FDTD2D, ws, dt)
    (st.pmlx || st.pmly) && error("step_composed!: CPML coefficients are built for st.dt; composition requires no PML")
    for w in ws
        update_H!(st, w * dt / 2); update_E!(st, w * dt); update_H!(st, w * dt / 2)
    end
    st.t += dt; st
end

synchronize(st::FDTD2D) = KernelAbstractions.synchronize(st.backend)
"Accumulate the running DFT of field F at angular frequency ω (call once per step, time t)."
function dft_accumulate!(st::FDTD2D{T}, Re, Im, F, ω, t) where {T}
    c = T(cos(ω * t) * st.dt); s = T(sin(ω * t) * st.dt)
    dft_acc!(st.backend)(Re, Im, F, c, s; ndrange = length(F))
end
"Record the x-average of Ez on row j0 for every batch member into series[n, :]."
function record_line_avg!(st::FDTD2D, series, j0, n)
    line_avg!(st.backend)(series, st.Ez, j0, n, st.nx; ndrange = st.nb)
end
