# EUV photomask forward model by CW complex-field FDTD (add-on file, not part of module MetaFD).
#   using MetaFD; include("src/euv_fdtd.jl"); using .EUVFDTD
#
# Problem: periodic absorber pattern (0 < z < habs, z up) on a Ru cap on a Mo/Si multilayer (ML) on a
# substrate, plane wave e^{-i w t} from vacuum above, reflected Floquet orders at z = habs.
# Units: nm, c = eps0 = mu0 = 1.
#
# Formulation (all statements below are checked by scripts/61_euv_fdtd.jl):
#  * Fields are complex (sine-cosine pair).  Lateral x, y: Bloch-periodic, f(x + Lx) = f(x) e^{i kx0 Lx}.
#    The staggered operator (yee2 / compact4) is applied with Bloch wrap, the compact tridiagonal system is
#    the Bloch-cyclic matrix (corners a e^{-+i phi}), solved by Thomas + complex Sherman-Morrison.  An axis
#    with no structure (2D masks: y) uses the exact derivative i*ky, so the 2D solver is the 3D code with
#    ny = 1; that axis is reused as a BATCH axis (many incidence directions / polarisations in one run).
#  * z: CPML top and bottom.  Leapfrog in time with the source frequency pre-warped:
#        ws = (2/dt) asin(w0 dt/2)  =>  Omega := 2 sin(ws dt/2)/dt = w0 exactly,
#    so the CW steady state of the time-discrete scheme is EXACTLY the spatially discrete frequency-domain
#    solution at w0: the time step adds no error (only spatial error remains: O(h^2) yee2, O(h^4) compact4
#    in smooth regions).
#  * Material: eps = eps' + i eps'' (Re eps < 1 at 13.5 nm) represented by eps_inf = eps' plus a conductivity
#    sigma, Crank-Nicolson:  eps_inf (E^{n+1}-E^n)/dt + sigma (E^{n+1}+E^n)/2 = curl H.  The discrete
#    symbol is eps_inf + i sigma cos(ws dt/2)/Omega; we set sigma = eps'' Omega / cos(ws dt/2), which
#    reproduces eps(w0) EXACTLY at the discrete level.  Real coefficients => unconditionally stable for
#    sigma >= 0 under the CFL limit computed with min eps_inf (< 1).  (Not KK-consistent away from w0.)
#  * Interfaces: per-component laminate (anisotropic) average around each E component, arithmetic mean over the two
#    transverse directions, harmonic mean along the component, with a cubic weight that keeps the scattering at
#    interfaces accurate to 4th order at first order in the contrast (`smoothed_eps`; a plain cell average is 2nd
#    order).  Exact for axis-aligned rectangles at any position.
#  * Source: total-field/scattered-field plane at the top (exact discrete TFSF: the incident field is the
#    discrete plane wave of the scheme, and the compact correction is applied to the right-hand side of
#    the tridiagonal system, v = B(s_in U) - A(s_out D U), so leakage is round-off).
#  * Multilayer: NOT gridded.  The FDTD domain ends inside the top Si layer of the ML (homogeneous Si).
#    A second TFSF plane at z_ref inside that Si injects the upward wave U = Gamma(k_par) * (downward wave),
#    where the downward wave is measured on the scattered-field plane just below z_ref (windowed DFT over the
#    last `win_periods` periods, 2D FFT once per period, split into s/p with the discrete wave vector) and
#    Gamma_s,p(k_par) is the exact TMM reflection of
#    (rest of Si + 40 x [Mo/Si] + substrate) referenced at z_ref, for EVERY Floquet order including
#    evanescent ones.  Below z_ref the field is scattered (downward only) and is absorbed by a CPML.  At the
#    steady state this is exactly the impedance boundary of the ML.  On the way there it is a feedback loop with
#    memory: Γ is right at the source frequency only, while the window also passes waves a few percent away from
#    it, and for near-grazing orders (k_par ≈ k0) the loop gain at those frequencies can exceed 1.  Fed back
#    undamped (relax = 1) the loop diverges for most lateral periods, on CPU and GPU, in Float32 and Float64.
#    The injection is therefore under-relaxed, Q <- (1 - β) Q + β Q_new with β = `relax` = 0.1: the fixed point
#    is the same and the gain away from the source frequency is reduced.  This is an empirical fix (see
#    results/euv_fdtd/stability.txt), so every period checks max|Q| and throws when it grows (`check_growth`).
#    `steady!` (the default of `solve_euv`) avoids the loop: it holds the injection fixed while stepping and solves for
#    the steady state of field and injection together by GMRES.
#    The solve is still a time-domain FDTD solve: the absorber, cap and top of the Si
#    are time-stepped; only the laterally homogeneous ML is replaced by its exact Floquet-order response.
#  * Output: reflected orders from a 2D FFT of tangential E on a scattered-field plane above the TFSF
#    plane, de-embedded to z = habs with the discrete vacuum kz.  r_s = E.e_s, r_p = (E_t.k^) k0/kz with
#    e_s = z x k^, e_p+ = (e_s x k+)/k0; incident p is along e_p- = (e_s x k-)/k0 (unit amplitude).
module EUVFDTD

using KernelAbstractions, LinearAlgebra, FFTW, Printf
using MetaFD: STAGGERED, stability_rho, TriFactor, cpml_profile
const KA = KernelAbstractions

export read_json, spec_problem, spec_sines, read_fmmax_ref, rsp_from_Et, inc_s, Rect, Layer, EUVProblem, Incidence, EUVSim, run!, steady!, tmm_gamma, stack_reflection, euv_problem,
       solve_euv, orders_table, kpar

# ======================================================================= geometry & materials
"Axis-aligned rectangle [x0,x1] x [y0,y1] (nm), periodic wrap in the unit cell; y ignored for 2D."
struct Rect
    x0::Float64; x1::Float64; y0::Float64; y1::Float64
end
Rect(x0, x1) = Rect(x0, x1, -Inf, Inf)
struct Layer
    z0::Float64; z1::Float64          # z0 < z1
    bg::ComplexF64
    shapes::Vector{Tuple{Rect, ComplexF64}}   # later shapes override earlier ones
end
Layer(z0, z1, bg) = Layer(z0, z1, bg, Tuple{Rect, ComplexF64}[])

"""
EUVProblem: `layers` = gridded layers (any order), `ml` = (eps, d) list top->bottom of the stratified part
below the lowest gridded layer, starting with the buffer material (its first layer is partly gridded),
`eps_sub` substrate.  `Ly = nothing` => structure invariant along y (2D mask).
"""
Base.@kwdef struct EUVProblem
    λ::Float64 = 13.5
    Lx::Float64
    Ly::Union{Nothing, Float64} = nothing
    habs::Float64 = 60.0
    layers::Vector{Layer}
    eps_above::ComplexF64 = 1.0 + 0im
    ml::Vector{Tuple{ComplexF64, Float64}}
    eps_sub::ComplexF64
end
zbot(p::EUVProblem) = minimum(l.z0 for l in p.layers)
ztop(p::EUVProblem) = maximum(l.z1 for l in p.layers)

@inline function inrect(r::Rect, x, y, Lx, Ly)
    w = r.x1 - r.x0
    okx = w >= Lx || mod(x - r.x0, Lx) < w
    oky = (r.y0 == -Inf) || (Ly === nothing) || (r.y1 - r.y0 >= Ly) || mod(y - r.y0, Ly) < (r.y1 - r.y0)
    okx && oky
end
function layer_eps(l::Layer, x, y, Lx, Ly)
    e = l.bg
    for (r, er) in l.shapes
        inrect(r, x, y, Lx, Ly) && (e = er)
    end
    e
end
"All permittivities of the gridded region."
eps_values(p::EUVProblem) = vcat(p.eps_above, p.ml[1][1], [l.bg for l in p.layers], [e for l in p.layers for (_, e) in l.shapes])
"eps at a point (used for checks and for the unsmoothed staircase option)."
function eps_point(p::EUVProblem, x, y, z)
    for l in p.layers
        (l.z0 <= z < l.z1) && return layer_eps(l, x, y, p.Lx, p.Ly)
    end
    z >= ztop(p) ? p.eps_above : p.ml[1][1]
end

"Incidence: polar angle θ (deg), azimuth φ (deg, from x), unit complex amplitudes (Es, Ep)."
struct Incidence
    θ::Float64; φ::Float64; Es::ComplexF64; Ep::ComplexF64
end
kpar(inc::Incidence, k0) = (k0 * sind(inc.θ) * cosd(inc.φ), k0 * sind(inc.θ) * sind(inc.φ))
"Incidence from the direction sines (sx, sy) = (kx0, ky0)/k0 of the spec."
inc_s(sx, sy, Es, Ep) = Incidence(asind(hypot(sx, sy)), atand(sy, sx), Es, Ep)

# ======================================================================= analytic TMM
kzof(ε, k0, kp2) = (s = sqrt(complex(ε * k0^2 - kp2)); imag(s) < 0 || (imag(s) == 0 && real(s) < 0) ? -s : s)
"""
Γ = E_t(up)/E_t(down) (tangential-E ratio, s or p) at the top of `layers` (list (eps,d) top->bottom) for a
wave in medium `εinc`, lateral wavenumber kp (|k_par|).  Stable recursion (evanescent orders OK).
"""
function tmm_gamma(εinc, layers, εsub, k0, kp, pol::Symbol)
    kp2 = kp^2
    Y(ε) = (kz = kzof(ε, k0, kp2); pol === :s ? kz : ε * k0^2 / kz)
    YL = Y(εsub)
    for (ε, d) in Iterators.reverse(layers)
        Yl = Y(ε); kz = kzof(ε, k0, kp2)
        Γ = (Yl - YL) / (Yl + YL); ph = exp(2im * kz * d)
        YL = Yl * (1 - Γ * ph) / (1 + Γ * ph)
    end
    Yi = Y(εinc)
    (Yi - YL) / (Yi + YL)
end
"Full-stack (uniform absorber layers) reflection in the r_s, r_p convention at the top of the stack."
function stack_reflection(p::EUVProblem, inc::Incidence; layer_eps_override = nothing)
    k0 = 2π / p.λ
    kx, ky = kpar(inc, k0); kp = hypot(kx, ky)
    ls = Tuple{ComplexF64, Float64}[]
    for l in sort(p.layers; by = l -> -l.z1)
        push!(ls, (layer_eps_override === nothing ? l.bg : layer_eps_override(l), l.z1 - l.z0))
    end
    append!(ls, p.ml)
    Γs = tmm_gamma(p.eps_above, ls, p.eps_sub, k0, kp, :s)
    Γp = tmm_gamma(p.eps_above, ls, p.eps_sub, k0, kp, :p)
    (rs = Γs * inc.Es, rp = -Γp * inc.Ep)     # r_p = -(tangential ratio)
end

# ======================================================================= discrete dispersion
mwc(s, θ) = (2s.a * sin(θ / 2) + (2s.b / 3) * sin(3θ / 2)) / (1 + 2s.α * cos(θ))
function dmwc(s, θ)
    N = 2s.a * sin(θ / 2) + (2s.b / 3) * sin(3θ / 2); Dn = 1 + 2s.α * cos(θ)
    ((s.a * cos(θ / 2) + s.b * cos(3θ / 2)) * Dn + N * 2s.α * sin(θ)) / Dn^2
end
"""
    solve_theta(s, target) -> (θ, ok)
Root of mwc(s, θ) = target on the decaying branch (Im θ >= 0), nearest to `target`.  With u = sin(θ/2) the relation is
the polynomial 2(a + b) u - (8b/3) u³ = target (1 + 2α - 4α u²): linear (yee2), quadratic (compact4) or cubic, so all roots
are known and none is missed.  Beyond the largest wave number of the stencil the root leaves the imaginary axis as a pair
±Re θ; the member with Re θ >= 0 is returned.
"""
function solve_theta(s, target::Complex)
    t = ComplexF64(target)
    c3 = -8s.b / 3; c2 = 4s.α * t; c1 = complex(2s.a + 2s.b); c0 = -t * (1 + 2s.α)
    us = if c3 != 0
        eigvals(ComplexF64[0 0 -c0/c3; 1 0 -c1/c3; 0 1 -c2/c3])
    elseif c2 != 0
        d = sqrt(c1^2 - 4c2 * c0); q = -(c1 + (real(conj(c1) * d) >= 0 ? d : -d)) / 2      # no cancellation
        [c0 / q, q / c2]
    else
        [-c0 / c1]
    end
    best = 0.0im; dist = Inf; tol = 1e-10 * max(1, abs(t))
    for u in us, θ in (2asin(complex(u)), 2π - 2asin(complex(u)), -2π - 2asin(complex(u)))
        for _ in 1:2                                                # polish (round-off of the roots)
            θn = θ - (mwc(s, θ) - t) / dmwc(s, θ); isfinite(θn) && (θ = θn)
        end
        (isfinite(θ) && imag(θ) > -1e-12 && abs(mwc(s, θ) - t) < tol) || continue
        d = abs(θ - t) + (real(θ) < 0 && real(t) >= 0 ? 1e-9 : 0.0)      # tie between ±Re θ
        d < dist && (best = θ; dist = d)
    end
    best, isfinite(dist)
end

# ======================================================================= device kernels
@inline function bx(f, m, j, k, n, ph)
    if m < 1
        @inbounds return f[m+n, j, k] * conj(ph[j])
    elseif m > n
        @inbounds return f[m-n, j, k] * ph[j]
    else
        @inbounds return f[m, j, k]
    end
end
@inline function by(f, i, m, k, n, ph)
    if m < 1
        @inbounds return f[i, m+n, k] * conj(ph[1])
    elseif m > n
        @inbounds return f[i, m-n, k] * ph[1]
    else
        @inbounds return f[i, m, k]
    end
end
@inline function bz(f, i, j, m, n)
    (1 <= m <= n) || return zero(eltype(f))
    @inbounds return f[i, j, m]
end
@kernel function dx!(out, @Const(f), @Const(ph), a, b, hasb, n, fwd)
    i, j, k = @index(Global, NTuple)
    o1, o0, o2, om = fwd ? (1, 0, 2, -1) : (0, -1, 1, -2)
    v = a * (bx(f, i + o1, j, k, n, ph) - bx(f, i + o0, j, k, n, ph))
    if hasb
        v += b * (bx(f, i + o2, j, k, n, ph) - bx(f, i + om, j, k, n, ph))
    end
    @inbounds out[i, j, k] = v
end
@kernel function dy!(out, @Const(f), @Const(ph), a, b, hasb, n, fwd)
    i, j, k = @index(Global, NTuple)
    o1, o0, o2, om = fwd ? (1, 0, 2, -1) : (0, -1, 1, -2)
    v = a * (by(f, i, j + o1, k, n, ph) - by(f, i, j + o0, k, n, ph))
    if hasb
        v += b * (by(f, i, j + o2, k, n, ph) - by(f, i, j + om, k, n, ph))
    end
    @inbounds out[i, j, k] = v
end
@kernel function dz!(out, @Const(f), @Const(a), @Const(b), hasb, n, fwd)
    i, j, k = @index(Global, NTuple)
    o1, o0, o2, om = fwd ? (1, 0, 2, -1) : (0, -1, 1, -2)
    @inbounds begin
        v = a[k] * (bz(f, i, j, k + o1, n) - bz(f, i, j, k + o0, n))
        if hasb
            v += b[k] * (bz(f, i, j, k + o2, n) - bz(f, i, j, k + om, n))
        end
        out[i, j, k] = v
    end
end
@kernel function iky!(out, @Const(f), @Const(ky))
    i, j, k = @index(Global, NTuple)
    @inbounds out[i, j, k] = im * ky[j] * f[i, j, k]
end
# Bloch-cyclic Thomas + Sherman–Morrison along x (per line j,k); Z[:, j], vn[j], den[j]
@kernel function trix!(d, @Const(lo), @Const(cp), @Const(iv), @Const(Z), @Const(vn), @Const(den), n)
    j, k = @index(Global, NTuple)
    @inbounds begin
        prev = d[1, j, k] * iv[1]; d[1, j, k] = prev
        for m in 2:n
            prev = (d[m, j, k] - lo[m] * prev) * iv[m]; d[m, j, k] = prev
        end
        for m in n-1:-1:1
            prev = d[m, j, k] - cp[m] * prev; d[m, j, k] = prev
        end
        s = (d[1, j, k] + vn[j] * d[n, j, k]) / den[j]
        for m in 1:n
            d[m, j, k] -= s * Z[m, j]
        end
    end
end
@kernel function triy!(d, @Const(lo), @Const(cp), @Const(iv), @Const(Z), @Const(vn), @Const(den), n)
    i, k = @index(Global, NTuple)
    @inbounds begin
        prev = d[i, 1, k] * iv[1]; d[i, 1, k] = prev
        for m in 2:n
            prev = (d[i, m, k] - lo[m] * prev) * iv[m]; d[i, m, k] = prev
        end
        for m in n-1:-1:1
            prev = d[i, m, k] - cp[m] * prev; d[i, m, k] = prev
        end
        s = (d[i, 1, k] + vn[1] * d[i, n, k]) / den[1]
        for m in 1:n
            d[i, m, k] -= s * Z[m, 1]
        end
    end
end
@kernel function triz!(d, @Const(lo), @Const(cp), @Const(iv), n)
    i, j = @index(Global, NTuple)
    @inbounds begin
        prev = d[i, j, 1] * iv[1]; d[i, j, 1] = prev
        for m in 2:n
            prev = (d[i, j, m] - lo[m] * prev) * iv[m]; d[i, j, m] = prev
        end
        for m in n-1:-1:1
            prev = d[i, j, m] - cp[m] * prev; d[i, j, m] = prev
        end
    end
end
@inline pslab(k, np, nz) = k <= np ? k : (k > nz - np ? k - (nz - 2np) : 0)
# H_a -= dt (dA - dB); the z-derivative term (A if zA else B) gets the CPML memory ψ (slab storage)
@kernel function updH!(H, @Const(wA), @Const(wB), ψ, @Const(bz_), @Const(az_), zA, dt, np, nz)
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        dA = wA[i, j, k]; dB = wB[i, j, k]
        p = pslab(k, np, nz)
        if p > 0
            w = zA ? dA : dB
            q = bz_[k] * ψ[i, j, p] + az_[k] * w; ψ[i, j, p] = q
            if zA
                dA += q
            else
                dB += q
            end
        end
        H[i, j, k] -= dt * (dA - dB)
    end
end
@kernel function updE!(E, @Const(wA), @Const(wB), ψ, @Const(bz_), @Const(az_), zA, dt, np, nz, @Const(ca), @Const(cb))
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        dA = wA[i, j, k]; dB = wB[i, j, k]
        p = pslab(k, np, nz)
        if p > 0
            w = zA ? dA : dB
            q = bz_[k] * ψ[i, j, p] + az_[k] * w; ψ[i, j, p] = q
            if zA
                dA += q
            else
                dB += q
            end
        end
        E[i, j, k] = ca[i, j, k] * E[i, j, k] + cb[i, j, k] * dt * (dA - dB)
    end
end
@kernel function updEz!(E, @Const(wA), @Const(wB), dt, @Const(ca), @Const(cb))
    i, j, k = @index(Global, NTuple)
    @inbounds E[i, j, k] = ca[i, j, k] * E[i, j, k] + cb[i, j, k] * dt * (wA[i, j, k] - wB[i, j, k])
end
@kernel function updHz!(H, @Const(wA), @Const(wB), dt)
    i, j, k = @index(Global, NTuple)
    @inbounds H[i, j, k] -= dt * (wA[i, j, k] - wB[i, j, k])
end
@kernel function addrows!(out, @Const(P), @Const(rows), s)
    i, j, r = @index(Global, NTuple)
    @inbounds out[i, j, rows[r]] += s * P[i, j, r]
end
@kernel function gather!(U, @Const(A), @Const(idx))
    i = @index(Global); @inbounds U[i] = A[idx[i]]
end
@kernel function addat!(A, @Const(U), @Const(coef), @Const(idx), tf)
    i = @index(Global); @inbounds A[idx[i]] += coef[i] * U[i] * tf
end
@kernel function takeplane!(S, @Const(Ex), @Const(Ey), @Const(dr), k)
    i, j = @index(Global, NTuple)
    @inbounds begin
        S[i, j, 1] = Ex[i, j, k] * dr[i, j]
        S[i, j, 2] = Ey[i, j, k] * dr[i, j]
    end
end
@kernel function bottom_spec!(Pb, @Const(S), @Const(W1), @Const(W2), tf)
    i, j, r, c = @index(Global, NTuple)
    @inbounds Pb[i, j, r, c] = tf * (S[i, j, 1] * W1[i, j, r, c] + S[i, j, 2] * W2[i, j, r, c])
end
# exact one-period DFT of the monitor planes: acc[:,:,1:2] = (Ex, Ey) on plane ke (top),
# acc[:,:,3:4] on plane kb-1 (bottom), each times deramp * e^{i ws t} / N
@kernel function accum!(acc, @Const(Ex), @Const(Ey), @Const(dr), kt_, kb_, ph, b)
    i, j = @index(Global, NTuple)
    @inbounds begin
        d = dr[i, j] * ph
        acc[i, j, 1, b] += Ex[i, j, kt_] * d; acc[i, j, 2, b] += Ey[i, j, kt_] * d
        acc[i, j, 3, b] += Ex[i, j, kb_] * d; acc[i, j, 4, b] += Ey[i, j, kb_] * d
    end
end
# windowed DFT: S[:,:,c] = Σ_b w[b] acc[:,:,c0+c,b]
@kernel function wsum!(S, @Const(acc), @Const(w), c0, nb)
    i, j, c = @index(Global, NTuple)
    v = zero(eltype(S))
    @inbounds for b in 1:nb
        v += w[b] * acc[i, j, c0 + c, b]
    end
    @inbounds S[i, j, c] = v
end
# bottom injection rows: out[i,j,rows[r]] += tf * ((1-α) Q1 + α Q2)
@kernel function addrows2!(out, @Const(Q1), @Const(Q2), @Const(rows), tf, α)
    i, j, r = @index(Global, NTuple)
    @inbounds out[i, j, rows[r]] += tf * ((1 - α) * Q1[i, j, r] + α * Q2[i, j, r])
end
@kernel function ramp4!(Pb, @Const(rp))
    i, j, r, c = @index(Global, NTuple)
    @inbounds Pb[i, j, r, c] *= rp[i, j]
end

# ---- explicit-stencil form of the staggered operators (used by step!) ------------------------
# D = A^{-1} B is applied as ONE explicit stencil: the compact4 inverse A^{-1} (tridiagonal, α = 1/22)
# has entries decaying like 0.0455^|d|, so its Green's function truncated at |d| <= KG reproduces the
# operator to < 1e-12 (Float64-level): D_f f[m] = Σ_j c_j f[m+j] (output half point m+1/2),
# D_b = -D_f^T.  The TFSF rows (added to B f before the solve) enter as Σ_r g_{|r-m|} v_r.  On the
# Bloch-periodic axes the stencil wraps with the Bloch phase; on z it is zero-padded (D_b = -D_f^T
# still holds exactly, so the leapfrog keeps its discrete energy and the CFL limit).
@inline function bwrap(q, n, ph)
    w = fld(q - 1, n)
    idx = q - w * n
    f = one(ph)
    if w > 0
        for _ in 1:w; f *= ph; end
    elseif w < 0
        cph = conj(ph)
        for _ in 1:(-w); f *= cph; end
    end
    idx, f
end
@inline function stx(F, i, j, k, c, c0, nc, n, ph)
    acc = zero(eltype(F))
    @inbounds for t in 1:nc
        q = i + c0 + t - 1
        if 1 <= q <= n
            acc += c[t] * F[q, j, k]
        else
            idx, f = bwrap(q, n, ph)
            acc += c[t] * f * F[idx, j, k]
        end
    end
    acc
end
@inline function sty(F, i, j, k, c, c0, nc, n, ph)
    acc = zero(eltype(F))
    @inbounds for t in 1:nc
        q = j + c0 + t - 1
        if 1 <= q <= n
            acc += c[t] * F[i, q, k]
        else
            idx, f = bwrap(q, n, ph)
            acc += c[t] * f * F[i, idx, k]
        end
    end
    acc
end
@inline function stz(F, i, j, k, c, c0, nc, n)
    acc = zero(eltype(F))
    @inbounds for t in 1:nc
        q = k + c0 + t - 1
        if 1 <= q <= n
            acc += c[t] * F[i, j, q]
        end
    end
    acc
end
# TFSF rows of input component cc seen by output row k through the truncated Green's function g
@inline function tfsf_g(Pt, Q1, Q2, i, j, k, cc, rt0, nrt, rb0, nrb, stp, tf, α, g, ng)
    v = zero(eltype(Pt))
    @inbounds for r in rt0:rt0+nrt-1
        d = abs(r - k)
        d < ng && (v += g[d+1] * stp * Pt[i, j, r - rt0 + 1, cc])
    end
    @inbounds for r in rb0:rb0+nrb-1
        d = abs(r - k)
        if d < ng
            q = r - rb0 + 1
            v += g[d+1] * tf * ((1 - α) * Q1[i, j, q, cc] + α * Q2[i, j, q, cc])
        end
    end
    v
end
"H -= dt curl E (all components, one launch): stencils cf (offset c0, nc taps), TFSF rows rws = (Ex, Ey) row ranges."
@kernel function updH_st!(Hx, Hy, Hz, @Const(Ex), @Const(Ey), @Const(Ez), @Const(cf), c0, nc, @Const(g), ng,
                          @Const(phx), @Const(phy), yinv, @Const(ky), nx, ny, nz, ψ1, ψ2, @Const(bzv), @Const(azv), dt, np,
                          @Const(Pt), @Const(Q1), @Const(Q2), r1, r2, stp, tf, α)
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        dzEy = stz(Ey, i, j, k, cf, c0, nc, nz) + tfsf_g(Pt, Q1, Q2, i, j, k, 2, r2[1], r2[2], r2[3], r2[4], stp, tf, α, g, ng)
        dzEx = stz(Ex, i, j, k, cf, c0, nc, nz) + tfsf_g(Pt, Q1, Q2, i, j, k, 1, r1[1], r1[2], r1[3], r1[4], stp, tf, α, g, ng)
        p = phx[j]
        dxEz = stx(Ez, i, j, k, cf, c0, nc, nx, p); dxEy = stx(Ey, i, j, k, cf, c0, nc, nx, p)
        if yinv
            dyEz = im * ky[j] * Ez[i, j, k]; dyEx = im * ky[j] * Ex[i, j, k]
        else
            dyEz = sty(Ez, i, j, k, cf, c0, nc, ny, phy[1]); dyEx = sty(Ex, i, j, k, cf, c0, nc, ny, phy[1])
        end
        dzEy = cpml_z(ψ1, bzv, azv, dzEy, i, j, k, np, nz)
        dzEx = cpml_z(ψ2, bzv, azv, dzEx, i, j, k, np, nz)
        Hx[i, j, k] -= dt * (dyEz - dzEy)
        Hy[i, j, k] -= dt * (dzEx - dxEz)
        Hz[i, j, k] -= dt * (dxEy - dyEx)
    end
end
"E = ca E + cb dt curl H (all components, one launch); TFSF rows r3 = Hx, r4 = Hy."
@kernel function updE_st!(Ex, Ey, Ez, @Const(Hx), @Const(Hy), @Const(Hz), @Const(cbk), c0, nc, @Const(g), ng,
                          @Const(phx), @Const(phy), yinv, @Const(ky), nx, ny, nz, ψ3, ψ4, @Const(bzv), @Const(azv), dt, np,
                          @Const(Pt), @Const(Q1), @Const(Q2), r3, r4, stp, tf, α,
                          @Const(ca1), @Const(cb1), @Const(ca2), @Const(cb2), @Const(ca3), @Const(cb3))
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        dzHy = stz(Hy, i, j, k, cbk, c0, nc, nz) + tfsf_g(Pt, Q1, Q2, i, j, k, 4, r4[1], r4[2], r4[3], r4[4], stp, tf, α, g, ng)
        dzHx = stz(Hx, i, j, k, cbk, c0, nc, nz) + tfsf_g(Pt, Q1, Q2, i, j, k, 3, r3[1], r3[2], r3[3], r3[4], stp, tf, α, g, ng)
        p = phx[j]
        dxHz = stx(Hz, i, j, k, cbk, c0, nc, nx, p); dxHy = stx(Hy, i, j, k, cbk, c0, nc, nx, p)
        if yinv
            dyHz = im * ky[j] * Hz[i, j, k]; dyHx = im * ky[j] * Hx[i, j, k]
        else
            dyHz = sty(Hz, i, j, k, cbk, c0, nc, ny, phy[1]); dyHx = sty(Hx, i, j, k, cbk, c0, nc, ny, phy[1])
        end
        dzHy = cpml_z(ψ3, bzv, azv, dzHy, i, j, k, np, nz)
        dzHx = cpml_z(ψ4, bzv, azv, dzHx, i, j, k, np, nz)
        Ex[i, j, k] = ca1[i, j, k] * Ex[i, j, k] + cb1[i, j, k] * dt * (dyHz - dzHy)
        Ey[i, j, k] = ca2[i, j, k] * Ey[i, j, k] + cb2[i, j, k] * dt * (dzHx - dxHz)
        Ez[i, j, k] = ca3[i, j, k] * Ez[i, j, k] + cb3[i, j, k] * dt * (dxHy - dyHx)
    end
end
"Explicit stencil (offset, taps) of D_f = A^{-1}B_f, of D_b = -D_f^T, and the Green's function g of A (h folded in)."
function stencils(s, h; tol = 1e-14)
    n = 96; m = 48
    A = Matrix{Float64}(I, n, n); Bf = zeros(n, n)
    P(i) = mod1(i, n)
    for i in 1:n
        A[i, P(i - 1)] += s.α; A[i, P(i + 1)] += s.α
        Bf[i, P(i + 1)] += s.a / h; Bf[i, i] -= s.a / h
        Bf[i, P(i + 2)] += s.b / 3h; Bf[i, P(i - 1)] -= s.b / 3h
    end
    G = inv(A); Df = G * Bf
    cfull = [Df[m, P(m + j)] for j in -40:41]
    keep = findall(x -> abs(x) > tol / h, cfull)
    jlo = -40 + keep[1] - 1; jhi = -40 + keep[end] - 1
    cf = [Df[m, P(m + j)] for j in jlo:jhi]
    cb = [-Df[m, P(m - j)] for j in -jhi:-jlo]           # out[m] = Σ_j cb_j f[m+j], j = -jhi..-jlo
    gfull = [G[m, P(m + d)] for d in 0:40]
    ng = findlast(x -> abs(x) > tol, gfull)
    (cf = cf, c0f = jlo, cb = cb, c0b = -jhi, g = gfull[1:ng])
end

# ---- fused kernels used by step! -------------------------------------------------------------
# TFSF correction value for z-row m of input component c (top rows rt0.., bottom rows rb0..)
@inline function zcorr(Pt, Q1, Q2, i, j, m, c, rt0, nrt, stp, rb0, nrb, tf, α)
    v = zero(eltype(Pt))
    @inbounds if rt0 <= m < rt0 + nrt
        v += stp * Pt[i, j, m - rt0 + 1, c]
    end
    @inbounds if rb0 <= m < rb0 + nrb
        r = m - rb0 + 1
        v += tf * ((1 - α) * Q1[i, j, r, c] + α * Q2[i, j, r, c])
    end
    v
end
# compact z-derivative of one column (B-part + TFSF rows + Thomas), thread per (i, j)
@kernel function dzline!(out, @Const(f), @Const(az), @Const(bz_), hasb, n, fwd, @Const(lo), @Const(cp), @Const(iv),
                         @Const(Pt), @Const(Q1), @Const(Q2), c, rt0, nrt, stp, rb0, nrb, tf, α)
    i, j = @index(Global, NTuple)
    o1, o0, o2, om = fwd ? (1, 0, 2, -1) : (0, -1, 1, -2)
    prev = zero(eltype(out))
    @inbounds for m in 1:n
        r = az[m] * (bz(f, i, j, m + o1, n) - bz(f, i, j, m + o0, n))
        if hasb
            r += bz_[m] * (bz(f, i, j, m + o2, n) - bz(f, i, j, m + om, n))
        end
        r += zcorr(Pt, Q1, Q2, i, j, m, c, rt0, nrt, stp, rb0, nrb, tf, α)
        prev = m == 1 ? r * iv[1] : (r - lo[m] * prev) * iv[m]
        out[i, j, m] = prev
    end
    @inbounds for m in n-1:-1:1
        prev = out[i, j, m] - cp[m] * prev; out[i, j, m] = prev
    end
end
# explicit (yee2 / exp4) z-derivative with TFSF rows, thread per point
@kernel function dzpt!(out, @Const(f), @Const(az), @Const(bz_), hasb, n, fwd,
                       @Const(Pt), @Const(Q1), @Const(Q2), c, rt0, nrt, stp, rb0, nrb, tf, α)
    i, j, m = @index(Global, NTuple)
    o1, o0, o2, om = fwd ? (1, 0, 2, -1) : (0, -1, 1, -2)
    @inbounds begin
        r = az[m] * (bz(f, i, j, m + o1, n) - bz(f, i, j, m + o0, n))
        if hasb
            r += bz_[m] * (bz(f, i, j, m + o2, n) - bz(f, i, j, m + om, n))
        end
        out[i, j, m] = r + zcorr(Pt, Q1, Q2, i, j, m, c, rt0, nrt, stp, rb0, nrb, tf, α)
    end
end
# compact Bloch-cyclic x-derivative of one line, thread per (j, k)
@kernel function dxline!(out, @Const(f), @Const(ph), a, b, hasb, n, fwd, @Const(lo), @Const(cp), @Const(iv),
                         @Const(Z), @Const(vn), @Const(den))
    j, k = @index(Global, NTuple)
    o1, o0, o2, om = fwd ? (1, 0, 2, -1) : (0, -1, 1, -2)
    prev = zero(eltype(out))
    @inbounds for m in 1:n
        r = a * (bx(f, m + o1, j, k, n, ph) - bx(f, m + o0, j, k, n, ph))
        if hasb
            r += b * (bx(f, m + o2, j, k, n, ph) - bx(f, m + om, j, k, n, ph))
        end
        prev = m == 1 ? r * iv[1] : (r - lo[m] * prev) * iv[m]
        out[m, j, k] = prev
    end
    @inbounds begin
        for m in n-1:-1:1
            prev = out[m, j, k] - cp[m] * prev; out[m, j, k] = prev
        end
        s = (out[1, j, k] + vn[j] * out[n, j, k]) / den[j]
        for m in 1:n
            out[m, j, k] -= s * Z[m, j]
        end
    end
end
@kernel function dyline!(out, @Const(f), @Const(ph), a, b, hasb, n, fwd, @Const(lo), @Const(cp), @Const(iv),
                         @Const(Z), @Const(vn), @Const(den))
    i, k = @index(Global, NTuple)
    o1, o0, o2, om = fwd ? (1, 0, 2, -1) : (0, -1, 1, -2)
    prev = zero(eltype(out))
    @inbounds for m in 1:n
        r = a * (by(f, i, m + o1, k, n, ph) - by(f, i, m + o0, k, n, ph))
        if hasb
            r += b * (by(f, i, m + o2, k, n, ph) - by(f, i, m + om, k, n, ph))
        end
        prev = m == 1 ? r * iv[1] : (r - lo[m] * prev) * iv[m]
        out[i, m, k] = prev
    end
    @inbounds begin
        for m in n-1:-1:1
            prev = out[i, m, k] - cp[m] * prev; out[i, m, k] = prev
        end
        s = (out[i, 1, k] + vn[1] * out[i, n, k]) / den[1]
        for m in 1:n
            out[i, m, k] -= s * Z[m, 1]
        end
    end
end
@inline function cpml_z(ψ, bzv, azv, w, i, j, k, np, nz)
    p = pslab(k, np, nz)
    p > 0 || return w
    @inbounds q = bzv[k] * ψ[i, j, p] + azv[k] * w
    @inbounds ψ[i, j, p] = q
    w + q
end
@inline dyv(yinv, ky, F, Dy, i, j, k) = yinv ? (@inbounds im * ky[j] * F[i, j, k]) : (@inbounds Dy[i, j, k])
"H -= dt curl E, all three components; z-derivatives zA = ∂zEy, zB = ∂zEx; x: xA = ∂xEz, xB = ∂xEy; y: yA = ∂yEz, yB = ∂yEx."
@kernel function updH3!(Hx, Hy, Hz, @Const(Ex), @Const(Ez), @Const(zA), @Const(zB), @Const(xA), @Const(xB),
                        @Const(yA), @Const(yB), yinv, @Const(ky), ψ1, ψ2, @Const(bzv), @Const(azv), dt, np, nz)
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        dyEz = dyv(yinv, ky, Ez, yA, i, j, k); dyEx = dyv(yinv, ky, Ex, yB, i, j, k)
        dzEy = cpml_z(ψ1, bzv, azv, zA[i, j, k], i, j, k, np, nz)
        dzEx = cpml_z(ψ2, bzv, azv, zB[i, j, k], i, j, k, np, nz)
        Hx[i, j, k] -= dt * (dyEz - dzEy)
        Hy[i, j, k] -= dt * (dzEx - xA[i, j, k])
        Hz[i, j, k] -= dt * (xB[i, j, k] - dyEx)
    end
end
"E = ca E + cb dt curl H; zA = ∂zHy, zB = ∂zHx; xA = ∂xHz, xB = ∂xHy; yA = ∂yHz, yB = ∂yHx."
@kernel function updE3!(Ex, Ey, Ez, @Const(Hx), @Const(Hz), @Const(zA), @Const(zB), @Const(xA), @Const(xB),
                        @Const(yA), @Const(yB), yinv, @Const(ky), ψ3, ψ4, @Const(bzv), @Const(azv), dt, np, nz,
                        @Const(ca1), @Const(cb1), @Const(ca2), @Const(cb2), @Const(ca3), @Const(cb3))
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        dyHz = dyv(yinv, ky, Hz, yA, i, j, k); dyHx = dyv(yinv, ky, Hx, yB, i, j, k)
        dzHy = cpml_z(ψ3, bzv, azv, zA[i, j, k], i, j, k, np, nz)
        dzHx = cpml_z(ψ4, bzv, azv, zB[i, j, k], i, j, k, np, nz)
        Ex[i, j, k] = ca1[i, j, k] * Ex[i, j, k] + cb1[i, j, k] * dt * (dyHz - dzHy)
        Ey[i, j, k] = ca2[i, j, k] * Ey[i, j, k] + cb2[i, j, k] * dt * (dzHx - xA[i, j, k])
        Ez[i, j, k] = ca3[i, j, k] * Ez[i, j, k] + cb3[i, j, k] * dt * (xB[i, j, k] - dyHx)
    end
end

# ======================================================================= simulation object
struct LatOp{V, CM, CV}
    a::Float64; b::Float64; hasb::Bool; tri::Bool
    lo::V; cp::V; iv::V; Z::CM; vn::CV; den::CV; ph::CV
end
struct ZOp{V}
    a::V; b::V; hasb::Bool; tri::Bool; lo::V; cp::V; iv::V
end

mutable struct EUVSim{T, CA, RA, RV, CV, C4, XO, ZO}
    prob::EUVProblem
    incs::Vector{Incidence}
    scheme::Symbol
    nx::Int; ny::Int; nz::Int; h::Float64; dt::Float64; w0::Float64; ws::Float64
    yinv::Bool
    z::Vector{Float64}                 # node z coordinates
    kb::Int; kt::Int; ke::Int; npml::Int; zref::Float64
    E::NTuple{3, CA}; H::NTuple{3, CA}; wA::CA; wB::CA; w::NTuple{6, CA}
    ca::NTuple{3, RA}; cb::NTuple{3, RA}
    ψ::NTuple{4, CA}                    # Hx(∂zEy), Hy(∂zEx), Ex(∂zHy), Ey(∂zHx)
    bE::RV; aE::RV; bH::RV; aH::RV
    xf::XO; xb::XO; yf::Any; yb::Any
    kyv::CV                            # exact ky per batch (yinv)
    zf::ZO; zb::ZO
    stc::Any; cfd::RV; cbd::RV; gd::RV; phy::CV
    # TFSF: component order (Ex, Ey, Hx, Hy)
    Ptop::C4; rows_top::Any; Pb::C4; rows_bot::Any
    W1::C4; W2::C4; S::CA; acc::C4; nblk::Int; wslot::RV; Q1::C4; Q2::C4; Nper::Int; tq::Float64; deramp::Any; ramp::Any
    fftS::Any; bfftP::Any
    # extraction
    orders::Any                        # host info of propagating orders per batch
    t::Float64; nstep::Int
    backend::Any
    ramp_T::Float64
    info::Dict{Symbol, Any}
end

todev(backend, ::Type{T}, v::AbstractArray) where {T} = (d = KA.allocate(backend, T, size(v)); copyto!(d, T.(v)); d)

"Bloch-cyclic lateral operator for n points, phases φ[j] (one per line index j)."
function LatOp(backend, T, C, n, s, h, φs::Vector{Float64}, fwd::Bool)
    tri = s.α != 0
    nb = length(φs)
    if tri
        n >= 3 || error("compact lateral operator needs n >= 3")
        F = TriFactor(n, s.α; periodic = true)
        Z = zeros(ComplexF64, n, nb); vn = zeros(ComplexF64, nb); den = zeros(ComplexF64, nb)
        for (j, φ) in enumerate(φs)
            u = zeros(ComplexF64, n); u[1] = -1; u[n] = s.α * cis(φ)
            z = thomas_c!(u, F.lower, F.cprime, F.invden)
            Z[:, j] = z; vn[j] = -s.α * cis(-φ); den[j] = 1 + z[1] + vn[j] * z[n]
        end
        lo, cp, iv = F.lower, F.cprime, F.invden
    else
        Z = zeros(ComplexF64, 1, nb); vn = zeros(ComplexF64, nb); den = ones(ComplexF64, nb)
        lo = cp = iv = zeros(1)
    end
    LatOp(s.a / h, s.b / 3 / h, s.b != 0, tri, todev(backend, T, lo), todev(backend, T, cp), todev(backend, T, iv),
          todev(backend, C, Z), todev(backend, C, vn), todev(backend, C, den), todev(backend, C, cis.(φs)))
end
function thomas_c!(d, lo, cp, iv)
    n = length(d)
    d[1] *= iv[1]
    for i in 2:n; d[i] = (d[i] - lo[i] * d[i-1]) * iv[i]; end
    for i in n-1:-1:1; d[i] -= cp[i] * d[i+1]; end
    d
end
function ZOp(backend, T, n, s, h, fwd)
    a = fill(s.a / h, n); b = fill(s.b / 3 / h, n)
    expl = fwd ? [1, n - 1, n] : [1, 2, n]
    for r in expl; a[r] = 1 / h; b[r] = 0; end
    F = TriFactor(n, s.α; periodic = false, explicit_rows = expl)
    ZOp(todev(backend, T, a), todev(backend, T, b), s.b != 0, s.α != 0, todev(backend, T, F.lower),
        todev(backend, T, F.cprime), todev(backend, T, F.invden))
end

# ---------------------------------------------------------------- material averaging (host, Float64)
"∫_0^u of the cardinal function of 4-point cubic interpolation (1 at 0, 0 at the other integers, support [-2, 2])"
function cardinal_int(u)
    a = abs(u)
    v = a >= 2 ? 0.5 : a <= 1 ? a - a^2 / 4 - a^3 / 3 + a^4 / 8 : 1 / 6 + a - 11a^2 / 12 + a^3 / 3 - a^4 / 24
    copysign(v, u)
end
"The same for the box of width 1."
box_int(u) = clamp(u, -0.5, 0.5)
"Weights at the nodes `x` (spacing h) of the intervals between the breakpoints `b` (b[end] = b[1] + L, periodic with L)."
function periodic_weights(x, b, L, h, I)
    W = zeros(length(x), length(b) - 1); s = -ceil(Int, 2h / L)-1:ceil(Int, 2h / L)+1
    for a in 1:length(b)-1, i in eachindex(x), q in s
        W[i, a] += I((b[a+1] + q * L - x[i]) / h) - I((b[a] + q * L - x[i]) / h)
    end
    W
end

"""
Permittivity of each E component on the grid.  Component c ∈ 1:3 sits at lateral offsets (δx, δy) = (c==1 ? 1/2 : 0, c==2 ? 1/2 : 0)
and z offset (c==3 ? 1/2 : 0).  Laminate rule: arithmetic mean over the two transverse directions, then harmonic mean along the
component: ε_aa = 1 / < 1 / <ε>_⊥ >_a.  The integrals over the rectangles and layers are exact.

`average`: weight function of the means in each direction.
 `:box`    mean over one cell.  A wave scattered at an interface with wave number change K gets the factor sin(Kh/2)/(Kh/2), and an
           edge that is not on a cell boundary adds an error of the same order: second order in h, whatever the stencil.
 `:cubic`  weight = cardinal function of 4-point cubic interpolation.  Then Σ_n ε_n f(x_n) h = ∫ ε f dx up to O(h⁴) for smooth f and
           any edge position, so to first order in the contrast (small for EUV materials) scattering at interfaces is as accurate as
           the 4th-order stencil.  Second-order errors remain at second order in the contrast.  The weight is negative between 1 and 2 cells
           from the node: ε overshoots by up to 4.2 % of the contrast next to an interface, including a slightly negative ε'',
           which `EUVSim` takes out of the time stepping.
`smooth = false`: value at the node (staircase).
"""
function smoothed_eps(p::EUVProblem, nx, ny, h, z::Vector{Float64}, yinv::Bool; average = :cubic, smooth = true)
    average in (:cubic, :box) || error("average must be :cubic or :box (got $average)")
    nz = length(z); out = ntuple(_ -> zeros(ComplexF64, nx, ny, nz), 3); nl = length(p.layers)
    zt = ztop(p); zbt = zbot(p); buf = p.ml[1][1]
    node(c, d) = c == d ? 0.5 : 0.0
    xs(c) = [(i - 1 + node(c, 1)) * h for i in 1:nx]; ys(c) = yinv ? [0.0] : [(j - 1 + node(c, 2)) * h for j in 1:ny]
    if !smooth
        for c in 1:3, k in 1:nz, (j, y) in enumerate(ys(c)), (i, x) in enumerate(xs(c)); out[c][i, yinv ? (:) : j, k] .= eps_point(p, x, y, z[k] + node(c, 3) * h); end
        return out
    end
    I = average == :cubic ? cardinal_int : box_int
    # the absorber as a tensor grid of the rectangle edges
    breaks(L, v) = (q = sort(unique(round.(mod.(v, L); digits = 9))); isempty(q) && push!(q, 0.0); vcat(q, q[1] + L))
    bx = breaks(p.Lx, [e for l in p.layers for (r, _) in l.shapes for e in (r.x0, r.x1)])
    by = yinv ? [0.0, 1.0] : breaks(p.Ly, [e for l in p.layers for (r, _) in l.shapes for e in (r.y0, r.y1) if isfinite(e)])
    mid(b) = (b[1:end-1] .+ b[2:end]) ./ 2
    ε = [layer_eps(l, x, yinv ? 0.0 : y, p.Lx, p.Ly) for x in mid(bx), y in mid(by), l in p.layers]
    wz(zc, z0, z1) = I((z1 - zc) / h) - I((z0 - zc) / h)
    for c in 1:3
        Wx = periodic_weights(xs(c), bx, p.Lx, h, I); Wy = yinv ? ones(ny, 1) : periodic_weights(ys(c), by, p.Ly, h, I)
        for k in 1:nz
            zc = z[k] + node(c, 3) * h; wa = wz(zc, zt, Inf); wb = wz(zc, -Inf, zbt); w = [wz(zc, l.z0, l.z1) for l in p.layers]
            if c == 3
                M = fill(wa / p.eps_above + wb / buf, nx, ny)
                for l in 1:nl; w[l] == 0 || (M .+= w[l] ./ (Wx * ε[:, :, l] * transpose(Wy))); end
                out[3][:, :, k] .= 1 ./ M
            else
                m = fill(wa * p.eps_above + wb * buf, length(bx) - 1, length(by) - 1)
                for l in 1:nl; w[l] == 0 || (m .+= w[l] .* ε[:, :, l]); end
                out[c][:, :, k] .= c == 1 ? 1 ./ (Wx * (1 ./ (m * transpose(Wy)))) : yinv ? (Wx * m) * transpose(Wy) : 1 ./ ((1 ./ (Wx * m)) * transpose(Wy))
            end
        end
    end
    out
end

# ---------------------------------------------------------------- TFSF coefficients
"""
Row coefficients of the exact discrete TFSF correction v = B(s_in U) - A(s_out D U) for a z-derivative
(fwd: integer -> half planes; bwd: half -> integer), for the discrete plane wave U(z) = U_ref e^{iθ e},
e = (z - z(kref))/h.  `sfi(q)`, `sfh(r)` are the scattered-field indicators of integer plane q / half plane r
(half plane r lies at z(r) + h/2).  Returns (rows, coeffs) with v_row = coeff * U_ref.
"""
function tfsf_rows(s, h, θ, fwd::Bool, kref, sfi, sfh)
    kt = mwc(s, θ) / h
    λ(e) = exp(im * θ * e)
    a = s.a / h; b = s.b / 3 / h; α = s.α
    rows = Int[]; cs = ComplexF64[]
    for r in kref-6:kref+6
        if fwd
            qs = s.b != 0 ? (r - 1, r, r + 1, r + 2) : (r, r + 1)
            hs = α != 0 ? (r - 1, r, r + 1) : (r,)
            ind = vcat([sfi(q) for q in qs], [sfh(q) for q in hs])
            all(==(ind[1]), ind) && continue
            fi(q) = sfi(q) * λ(q - kref)
            fh(q) = sfh(q) * λ(q - kref + 0.5)
            B = a * (fi(r + 1) - fi(r)) + (s.b != 0 ? b * (fi(r + 2) - fi(r - 1)) : 0)
            A = im * kt * (α * fh(r - 1) + fh(r) + α * fh(r + 1))
        else
            qs = s.b != 0 ? (r - 2, r - 1, r, r + 1) : (r - 1, r)
            is_ = α != 0 ? (r - 1, r, r + 1) : (r,)
            ind = vcat([sfh(q) for q in qs], [sfi(q) for q in is_])
            all(==(ind[1]), ind) && continue
            gh(q) = sfh(q) * λ(q - kref + 0.5)
            gi(q) = sfi(q) * λ(q - kref)
            B = a * (gh(r) - gh(r - 1)) + (s.b != 0 ? b * (gh(r + 1) - gh(r - 2)) : 0)
            A = im * kt * (α * gi(r - 1) + gi(r) + α * gi(r + 1))
        end
        push!(rows, r); push!(cs, B - A)
    end
    rows, cs
end

# ---------------------------------------------------------------- constructor
"""
    EUVSim(backend, T, prob, incs; h, scheme=:compact4, npml=24, pml_R, cfl=0.95, smooth=true, average, zshift=0.0,
           relax=0.1, relax_after=20)
`incs`: incidences.  For a 2D mask (prob.Ly === nothing) they form the batch (ny = length(incs)); for a 3D
mask exactly one incidence.  Lateral grid nx = round(Lx/h) (h is adjusted so that nx h = Lx exactly).
`average`: material averaging at interfaces, `:cubic` or `:box` (`smoothed_eps`); the default is `:box` for the 2nd-order scheme.
`npml`, `pml_R`: cells of the absorbing layers and their theoretical amplitude reflection at normal incidence.  At angle θ it is
pml_R^cos θ, so orders near grazing are reflected; by default pml_R falls with npml (10^(-npml/2)).  Orders just beyond
grazing decay slowly and need thickness in nm.  Either error shows up at 1e-4 or below in the other orders; raise npml for less.
`relax`: under-relaxation β of the multilayer injection after the first `relax_after` periods (full feedback before, which
shortens the start-up).  1 is the undamped loop, which diverges for most lateral periods; 0.2 is not enough for some.
"""
function EUVSim(backend, ::Type{T}, prob::EUVProblem, incs::Vector{Incidence}; h = 0.5, scheme = :compact4,
                npml = 24, pml_R = exp10(-npml / 2), cfl = 0.95, smooth = true, average = scheme == :yee2 ? :box : :cubic, zshift = 0.0, ramp_periods = 6,
                zgap_top = 0.0, zgap_bot = 0.0, feedback = true, incident = true, win_periods = 6, dispcomp = true,
                relax = 0.1, relax_after = 20) where {T}
    C = Complex{T}
    0 < relax <= 1 || error("relax must be in (0, 1] (got $relax)")
    s = STAGGERED[scheme]
    yinv = prob.Ly === nothing
    nx = round(Int, prob.Lx / h); hx = prob.Lx / nx
    abs(hx - h) / h < 1e-9 || error("Lx/h must be an integer (got Lx = $(prob.Lx), h = $h)")
    if yinv
        ny = length(incs)
    else
        length(incs) == 1 || error("3D mask: one incidence per run")
        ny = round(Int, prob.Ly / h); abs(prob.Ly / ny - h) / h < 1e-9 || error("Ly/h must be an integer")
    end
    λ = prob.λ; w0 = 2π / λ; k0 = w0
    # ---- z grid: nodes at zshift*h + m h
    εbuf = prob.ml[1][1]
    reach = 3.5                       # rows touched by the TFSF stencils (+ smoothing half cell)
    mref = floor(Int, (zbot(prob) - zgap_bot - reach * h - zshift * h) / h)
    zref = zshift * h + mref * h
    drem = prob.ml[1][2] - (zbot(prob) - zref)
    drem > 0 || error("bottom TFSF plane below the buffer layer (h too large): drem = $drem")
    mt = ceil(Int, (ztop(prob) + zgap_top + reach * h - zshift * h) / h)
    kb = npml + 6
    m1 = mref - (kb - 1)
    kt = mt - m1 + 1
    ke = kt + 4
    nz = ke + 2 + npml
    z = [zshift * h + (m1 + k - 1) * h for k in 1:nz]
    # ---- materials
    εc = smoothed_eps(prob, nx, ny, h, z, yinv; average, smooth)
    # optional dispersion compensation: eps -> eps (mw(θ)/θ)^2, θ = w0 sqrt(eps) h, so that a wave travelling
    # along a grid axis has the exact phase velocity in every material (the residual spatial error is the
    # angular anisotropy of the stencil and the interface error).  Applied to every eps of the discrete model.
    epsd(e) = dispcomp ? (θ = w0 * sqrt(complex(e)) * h; e * (mwc(s, θ) / θ)^2) : complex(e)
    dispcomp && (εc = map(a -> epsd.(a), εc))
    εabove_d = epsd(prob.eps_above); εbuf_d = epsd(εbuf)
    εinf_min = minimum(minimum(real.(e)) for e in εc)
    minimum(imag, eps_values(prob)) >= 0 || error("negative eps''")
    # Negative loss next to interfaces (`:cubic` weights) would make the stepping grow: step with ε'' >= 0 and give the rest to
# `steady!`, which adds it as a source, fixed within a block, that is part of the linear system.
rest = map(e -> (i = findall(x -> imag(x) < 0, e); (i, imag.(e[i]))), εc)
εc = map(e -> complex.(real.(e), max.(imag.(e), 0.0)), εc)
# ---- time step: stability (max discrete wavenumbers) with min eps_inf
    ρ = stability_rho(s)
    kmax2 = (2ρ / h)^2 * (yinv ? 2 : 3)
    if yinv
        kmax2 += maximum(abs2(kpar(inc, k0)[2]) for inc in incs)
    end
    dtmax = cfl * 2 / sqrt(kmax2 / εinf_min)
    # quantise dt so that one period is exactly Nper steps:  ws dt = 2π/Nper,  ws = (2/dt) asin(w0 dt/2)
    Nper = 4 * ceil(Int, 2π / (2 * asin(w0 * dtmax / 2)) / 4)      # multiple of 4 (quarter-period blocks)
    dt = 2 * sin(π / Nper) / w0
    ws = 2π / (Nper * dt)
    Ω = w0
    cfac = cos(ws * dt / 2)
    ca = ntuple(3) do c
        e = εc[c]; σ = imag.(e) .* Ω ./ cfac; ei = real.(e)
        todev(backend, T, (ei .- σ .* dt ./ 2) ./ (ei .+ σ .* dt ./ 2))
    end
    cb = ntuple(3) do c
        e = εc[c]; σ = imag.(e) .* Ω ./ cfac; ei = real.(e)
        todev(backend, T, 1 ./ (ei .+ σ .* dt ./ 2))
    end
    lin = LinearIndices((nx, ny, nz))
late = [(c = c, idx = todev(backend, Int32, Int32.(lin[i])), coef = todev(backend, C, ComplexF64.(-dt * Ω .* v .* cis(-ws * dt / 2) ./ (real.(εc[c][i])))),
         U = KA.zeros(backend, C, length(i))) for (c, (i, v)) in enumerate(rest) if !isempty(i)]
# ---- operators
    kx0 = [kpar(incs[yinv ? j : 1], k0)[1] for j in 1:ny]
    ky0 = [kpar(incs[yinv ? j : 1], k0)[2] for j in 1:ny]
    φx = kx0 .* prob.Lx
    xf = LatOp(backend, T, C, nx, s, h, φx, true); xb = LatOp(backend, T, C, nx, s, h, φx, false)
    yf = yb = nothing
    if !yinv
        φy = [ky0[1] * prob.Ly]
        yf = LatOp(backend, T, C, ny, s, h, φy, true); yb = LatOp(backend, T, C, ny, s, h, φy, false)
    end
    kyv = todev(backend, C, ComplexF64.(ky0))
    zf = ZOp(backend, T, nz, s, h, true); zb = ZOp(backend, T, nz, s, h, false)
    bE, aE = cpml_profile(nz, npml, h, dt; half = false, R = pml_R)
    bH, aH = cpml_profile(nz, npml, h, dt; half = true, R = pml_R)
    Zc() = KA.zeros(backend, C, nx, ny, nz)
    ψ = ntuple(_ -> KA.zeros(backend, C, nx, ny, 2npml), 4)
    # ---- per-order lateral data (FFT index p, q)
    dims = yinv ? (1,) : (1, 2)
    N = yinv ? nx : nx * ny
    kxm = zeros(nx, ny); kym = zeros(nx, ny); mi = zeros(Int, nx, ny); ni = zeros(Int, nx, ny)
    wrap(k) = (u = mod(k * h + π, 2π) - π; u / h)
    for q in 1:ny, p in 1:nx
        m = p - 1 < nx / 2 ? p - 1 : p - 1 - nx
        kxm[p, q] = wrap(kx0[yinv ? q : 1] + 2π * m / prob.Lx); mi[p, q] = m
        if yinv
            kym[p, q] = ky0[q]; ni[p, q] = 0
        else
            n = q - 1 < ny / 2 ? q - 1 : q - 1 - ny
            kym[p, q] = wrap(ky0[1] + 2π * n / prob.Ly); ni[p, q] = n
        end
    end
    ktx = [mwc(s, kxm[p, q] * h) / h for p in 1:nx, q in 1:ny]
    kty = yinv ? copy(kym) : [mwc(s, kym[p, q] * h) / h for p in 1:nx, q in 1:ny]
    # lateral offsets (δx, δy) of Ex, Ey, Hx, Hy
    offs = ((0.5, 0.0), (0.0, yinv ? 0.0 : 0.5), (0.0, yinv ? 0.0 : 0.5), (0.5, 0.0))
    offph(c) = [cis(kxm[p, q] * offs[c][1] * h + kym[p, q] * offs[c][2] * h) for p in 1:nx, q in 1:ny]
    rampI = [cis(kx0[yinv ? j : 1] * (i - 1) * h + (yinv ? 0.0 : ky0[1] * (j - 1) * h)) for i in 1:nx, j in 1:ny]
    # ---- top incident TFSF (single order per batch: m = n = 0)
    sfi_t(q) = q > kt ? 1.0 : 0.0; sfh_t(r) = r >= kt ? 1.0 : 0.0
    sfi_b(q) = q < kb ? 1.0 : 0.0; sfh_b(r) = r < kb ? 1.0 : 0.0
    zabs = ztop(prob)                       # reference plane of incident/reflected amplitudes
    rowsT = Vector{Vector{Int}}(undef, 4); PT = nothing
    incinfo = []
    tops = Dict{Int, Any}()
    for j in 1:ny
        inc = incs[yinv ? j : 1]
        kx, ky = kx0[j], ky0[j]
        tkx = mwc(s, wrap(kx) * h) / h; tky = yinv ? ky : mwc(s, wrap(ky) * h) / h
        tkz2 = w0^2 * εabove_d - tkx^2 - tky^2
        θ, ok = solve_theta(s, sqrt(complex(tkz2)) * h); ok || error("incident θ solve failed")
        tkz = mwc(s, θ) / h
        kp = hypot(kx, ky); kz = sqrt(k0^2 - kp^2)
        kh = kp > 1e-12 * k0 ? (kx / kp, ky / kp) : (1.0, 0.0)
        es = (-kh[2], kh[1])
        # tangential E of the incident wave at z = zabs: Es e_s + Ep e_p-,  e_p-_t = -(kz/k0) k^
        Ex = inc.Es * es[1] - inc.Ep * kz / k0 * kh[1]
        Ey = inc.Es * es[2] - inc.Ep * kz / k0 * kh[2]
        # discrete down wave: K = (tkx, tky, -tkz), K.E = 0
        Ez = (tkx * Ex + tky * Ey) / tkz
        Kz = -tkz
        Hx = (tky * Ez - Kz * Ey) / w0; Hy = (Kz * Ex - tkx * Ez) / w0
        # amplitudes at z(kt): U(z) = U(zabs) e^{-iθ (z - zabs)/h}
        sh = exp(-im * θ * (z[kt] - zabs) / h)
        amp = (Ex * sh, Ey * sh, Hx * sh, Hy * sh)
        tops[j] = (θ = θ, amp = amp, tkx = tkx, tky = tky, tkz = tkz)
    end
    # rows are identical for all batches (structural); coefficients depend on θ
    for c in 1:4
        rr, _ = tfsf_rows(s, h, tops[1].θ, c <= 2, kt, sfi_t, sfh_t); rowsT[c] = rr
    end
    RT = maximum(length.(rowsT))
    PTh = zeros(ComplexF64, nx, ny, RT, 4)
    for j in 1:ny, c in 1:4
        rr, cs = tfsf_rows(s, h, -tops[j].θ, c <= 2, kt, sfi_t, sfh_t)
        rr == rowsT[c] || error("TFSF row mismatch")
        o = offs[c]
        for (ir, cc) in enumerate(cs), i in 1:nx
            x = (i - 1 + o[1]) * h
            y = yinv ? 0.0 : (j - 1 + o[2]) * h
            if yinv
                PTh[i, j, ir, c] = cc * tops[j].amp[c] * cis(kx0[j] * x)
            else
                PTh[i, j, ir, c] = cc * tops[1].amp[c] * cis(kx0[1] * x + ky0[1] * y)
            end
        end
    end
    if !yinv   # identical for all j: recompute using tops[1] (loop above used tops[j] = tops[1] anyway)
    end
    # ---- bottom: per-order reflection Γ and injection weights
    mlrest = vcat([(εbuf, drem)], prob.ml[2:end])
    RB = 0; rowsB = Vector{Vector{Int}}(undef, 4)
    θb = zeros(ComplexF64, nx, ny); keep = falses(nx, ny)
    Γs = zeros(ComplexF64, nx, ny); Γp = zeros(ComplexF64, nx, ny)
    for q in 1:ny, p in 1:nx
        kp = hypot(kxm[p, q], kym[p, q])
        gs = tmm_gamma(εbuf, mlrest, prob.eps_sub, k0, kp, :s); gp = tmm_gamma(εbuf, mlrest, prob.eps_sub, k0, kp, :p)
        kzc = kzof(εbuf, k0, kp^2)
        gain = max(abs(gs), abs(gp)) * exp(imag(kzc) * h)
        gain < 1e-13 && continue
        tkz2 = w0^2 * εbuf_d - ktx[p, q]^2 - kty[p, q]^2
        θ, ok = solve_theta(s, sqrt(complex(tkz2)) * h)
        if !ok || abs(exp(im * θ)) > 1 + 1e-12
            gain > 1e-9 && @warn "bottom order ($(mi[p,q]),$(ni[p,q])) dropped: θ solve failed, gain = $gain"
            continue
        end
        θb[p, q] = θ; keep[p, q] = true; Γs[p, q] = gs; Γp[p, q] = gp
    end
    feedback || (keep .= false)
    θany = θb[findfirst(keep) === nothing ? CartesianIndex(1, 1) : findfirst(keep)]
    for c in 1:4
        rr, _ = tfsf_rows(s, h, θany, c <= 2, kb, sfi_b, sfh_b); rowsB[c] = rr
    end
    RB = maximum(length.(rowsB))
    W1 = zeros(ComplexF64, nx, ny, RB, 4); W2 = zeros(ComplexF64, nx, ny, RB, 4)
    of = [offph(c) for c in 1:4]
    for q in 1:ny, p in 1:nx
        keep[p, q] || continue
        θ = θb[p, q]; tkz = mwc(s, θ) / h; tkx = ktx[p, q]; tky = kty[p, q]
        qq = hypot(tkx, tky); (ux, uy) = qq > 1e-12 / h ? (tkx / qq, tky / qq) : (1.0, 0.0)
        # measured X (at plane kb-1, after 1/N and -offset) -> down amplitudes at zref: × e^{-iθ}
        g = exp(-im * θ)
        # map (Ax, Ay) -> up (Ux, Uy, Uz) -> (Hx, Hy)
        # As = -uy Ax + ux Ay ; At = ux Ax + uy Ay ; Bs = Γs As ; Bt = Γp At
        # Ux = -uy Bs + ux Bt ; Uy = ux Bs + uy Bt ; Uz = -qq Bt / tkz
        Ms = Γs[p, q]; Mp = Γp[p, q]
        UxAx = uy * uy * Ms + ux * ux * Mp; UxAy = -uy * ux * Ms + ux * uy * Mp
        UyAx = -ux * uy * Ms + uy * ux * Mp; UyAy = ux * ux * Ms + uy * uy * Mp
        UzAx = -qq * ux * Mp / tkz; UzAy = -qq * uy * Mp / tkz
        HxA = ((tky * UzAx - tkz * UyAx) / w0, (tky * UzAy - tkz * UyAy) / w0)
        HyA = ((tkz * UxAx - tkx * UzAx) / w0, (tkz * UxAy - tkx * UzAy) / w0)
        hph = cis(-ws * dt / 2)       # H lives half a step later
        maps = ((UxAx, UxAy), (UyAx, UyAy), (HxA[1] * hph, HxA[2] * hph), (HyA[1] * hph, HyA[2] * hph))
        mx = g / N / of[1][p, q]; my = g / N / of[2][p, q]       # measurement: Ex, Ey de-offset
        for c in 1:4
            rr, cs = tfsf_rows(s, h, θ, c <= 2, kb, sfi_b, sfh_b)
            rr == rowsB[c] || error("bottom TFSF row mismatch")
            for (ir, cc) in enumerate(cs)
                W1[p, q, ir, c] = maps[c][1] * mx * cc * of[c][p, q]
                W2[p, q, ir, c] = maps[c][2] * my * cc * of[c][p, q]
            end
        end
    end
    deramp = conj.(rampI)
    S_ = KA.zeros(backend, C, nx, ny, 2); nblk = 4 * win_periods; acc = KA.zeros(backend, C, nx, ny, 4, nblk)
    Pb = KA.zeros(backend, C, nx, ny, RB, 4)
    fftS = plan_fft!(S_, dims); bfftP = plan_bfft!(Pb, dims)
    # ---- extraction data: propagating orders per batch
    orders = []
    for q in 1:ny, p in 1:nx
        kp2 = kxm[p, q]^2 + kym[p, q]^2
        kp2 < k0^2 * real(prob.eps_above) || continue
        jb = yinv ? q : 1
        tkz2 = w0^2 * εabove_d - ktx[p, q]^2 - kty[p, q]^2
        θ, ok = solve_theta(s, sqrt(complex(tkz2)) * h); ok || error("extraction θ failed")
        push!(orders, (p = p, q = q, batch = yinv ? q : 1, m = mi[p, q], n = ni[p, q], kx = kxm[p, q], ky = kym[p, q],
                       kz = sqrt(k0^2 - kp2), θ = θ, ofx = of[1][p, q], ofy = of[2][p, q]))
    end
    rowsT_d = ntuple(c -> todev(backend, Int32, Int32.(rowsT[c])), 4)
    rowsB_d = ntuple(c -> todev(backend, Int32, Int32.(rowsB[c])), 4)
    # pad Ptop rows
    info = Dict{Symbol, Any}(:nx => nx, :ny => ny, :nz => nz, :drem => drem, :zref => zref, :rowsT => rowsT,
                             :rowsB => rowsB, :kept_orders => count(keep), :epsinf_min => εinf_min, :dims => dims, :N => N,
                             :zabs => zabs, :tops => tops, :relax => Float64(relax), :relax_after => Int(relax_after),
                             :feedback => any(keep), :late => late, :qmax => Float64[])
    rowcheck(r) = (isempty(r) || r == collect(r[1]:r[end])) || error("TFSF rows not contiguous: $r")
    foreach(rowcheck, rowsT); foreach(rowcheck, rowsB)
    info[:rowsT_rng] = [(isempty(r) ? 0 : r[1], length(r)) for r in rowsT]
    info[:rowsB_rng] = [(isempty(r) ? 0 : r[1], length(r)) for r in rowsB]
    info[:rows4] = [(Int32(info[:rowsT_rng][c][1]), Int32(info[:rowsT_rng][c][2]), Int32(info[:rowsB_rng][c][1]),
                     Int32(info[:rowsB_rng][c][2])) for c in 1:4]
    wz = KA.zeros(backend, C, 1, 1, 1)          # (work arrays of the old split kernels: unused by step!)
    ww = (wz, wz, wz, wz, wz, wz)
    Q1_ = KA.zeros(backend, C, nx, ny, RB, 4); Q2_ = KA.zeros(backend, C, nx, ny, RB, 4)
    Pt_ = todev(backend, C, PTh); W1_ = todev(backend, C, W1); W2_ = todev(backend, C, W2)
    bE_ = todev(backend, T, bE)
    stc_ = stencils(s, h; tol = T == Float32 ? 1e-8 : 1e-14)
    info[:taps] = length(stc_.cf); info[:ng] = length(stc_.g)
    EUVSim{T, typeof(wz), typeof(ca[1]), typeof(bE_), typeof(kyv), typeof(Pb), typeof(xf), typeof(zf)}(
        prob, incs, scheme, nx, ny, nz, h, dt, w0, ws, yinv, z, kb, kt, ke, npml, zref,
        (Zc(), Zc(), Zc()), (Zc(), Zc(), Zc()), ww[1], ww[2], ww, ca, cb, ψ,
        bE_, todev(backend, T, aE), todev(backend, T, bH), todev(backend, T, aH),
        xf, xb, yf, yb, kyv, zf, zb, stc_, todev(backend, T, stc_.cf), todev(backend, T, stc_.cb), todev(backend, T, stc_.g),
        todev(backend, C, ComplexF64[yinv ? 1.0 + 0im : cis(ky0[1] * prob.Ly)]),
        Pt_, rowsT_d, Pb, rowsB_d, W1_, W2_, S_, acc, nblk, KA.zeros(backend, T, nblk), Q1_, Q2_, Nper, 0.0,
        todev(backend, C, deramp), todev(backend, C, rampI), fftS, bfftP, orders, 0.0, 0, backend,
        round(Int, ramp_periods) * Nper * dt, info)
end

# ---------------------------------------------------------------- derivatives
function derivx!(st::EUVSim, out, f, fwd)
    op = fwd ? st.xf : st.xb
    dx!(st.backend)(out, f, op.ph, real(eltype(out))(op.a), real(eltype(out))(op.b), op.hasb, st.nx, fwd; ndrange = size(out))
    op.tri && trix!(st.backend)(out, op.lo, op.cp, op.iv, op.Z, op.vn, op.den, st.nx; ndrange = (st.ny, st.nz))
    out
end
function derivy!(st::EUVSim, out, f, fwd)
    if st.yinv
        iky!(st.backend)(out, f, st.kyv; ndrange = size(out)); return out
    end
    op = fwd ? st.yf : st.yb
    dy!(st.backend)(out, f, op.ph, real(eltype(out))(op.a), real(eltype(out))(op.b), op.hasb, st.ny, fwd; ndrange = size(out))
    op.tri && triy!(st.backend)(out, op.lo, op.cp, op.iv, op.Z, op.vn, op.den, st.ny; ndrange = (st.nx, st.nz))
    out
end
"z-derivative with TFSF corrections for input component c (1 Ex, 2 Ey, 3 Hx, 4 Hy) added before the solve."
function derivz!(st::EUVSim{T}, out, f, fwd, c, stop) where {T}
    op = fwd ? st.zf : st.zb
    dz!(st.backend)(out, f, op.a, op.b, op.hasb, st.nz, fwd; ndrange = size(out))
    nr = length(st.rows_top[c])
    addrows!(st.backend)(out, view(st.Ptop, :, :, :, c), st.rows_top[c], Complex{T}(stop); ndrange = (st.nx, st.ny, nr))
    nb = length(st.rows_bot[c])
    α = T(clamp((st.t - st.tq) / (st.Nper * st.dt), 0.0, 1.0))
    addrows2!(st.backend)(out, view(st.Q1, :, :, :, c), view(st.Q2, :, :, :, c), st.rows_bot[c],
                          Complex{T}(cis(-st.ws * st.t)), α; ndrange = (st.nx, st.ny, nb))
    op.tri && triz!(st.backend)(out, op.lo, op.cp, op.iv, st.nz; ndrange = (st.nx, st.ny))
    out
end

# Turn-on A(t) = integral of a 4-term Blackman-Harris window over Tr = M periods (M >= 4 integer).
#  * The TFSF residual of a modulated plane wave is ∝ A'(t) e^{-i ws t}; the window's DFT has only
#    bins 0..±3, so its sum over [0, Tr] vanishes exactly: no static charge is deposited.
#  * Its spectrum is below ~1e-4 beyond ~5 bins, so almost nothing is launched near the Bloch cutoff
#    w = c |k_par| (0.1 ws at 6 deg), where waves are trapped for very long times (grazing group
#    velocity) and would leak into the one-period DFT monitors.
const BH4 = (0.35875, 0.48829, 0.14128, 0.01168)
function ramp(st::EUVSim, t)
    t >= st.ramp_T && return 1.0
    t <= 0 && return 0.0
    u = t / st.ramp_T
    a0, a1, a2, a3 = BH4
    (a0 * u - a1 * sin(2π * u) / 2π + a2 * sin(4π * u) / 4π - a3 * sin(6π * u) / 6π) / a0
end

"""
    check_growth(q; from = 60, lag = 10, ratio = 1.05, jump = 5)
Throw if the history `q` (max|Q| after each period) shows a diverging multilayer loop: a non-finite value, more than `jump` times
the largest value of periods 20 to 40, or growth by more than `ratio` over each of the last three stretches of `lag` periods.
A stable run is flat to about 1 % after period 60.
"""
function check_growth(q; from = 60, lag = 10, ratio = 1.05, jump = 5)
    n = length(q); n == 0 && return
    bad = !isfinite(q[n]) || (n > 40 && q[n] > jump * maximum(@view q[20:40])) ||
          (n >= from && all(q[n-j*lag] > ratio * q[n-(j+1)*lag] for j in 0:2))
    bad && error("EUV FDTD diverges: the multilayer injection max|Q| = $(q[n]) after $n periods and grows. " *
                 "The result is not usable; lower `relax` (EUVSim keyword) or use RCWA for this mask.")
    nothing
end

"""
End of a period.  Monitors: the planes are accumulated in quarter-period DFT blocks (ring of 4W blocks);
the phasor is the Blackman-Harris-weighted sum over the last W periods.  This rejects static fields,
negative frequencies and the long-lived near-cutoff Bloch waves (w ≈ c|k_par|, offset ~0.9 ws at 6 deg)
to ~1e-5, which a one-period DFT (sinc sidelobes, 0.11 at that offset) does not.
Top -> reflected orders; bottom -> downward-wave phasor D -> new injection profile Q = ramp * bfft(W ⊙ D)
(Q1 <- Q2, Q2 <- (1 - β) Q2 + β new; the injected amplitude is interpolated linearly from Q1 to Q2 over the next period).
Throws when the injection grows (`check_growth`).
"""
function period_update!(st::EUVSim{T}) where {T}
    bk = st.backend
    bs = st.Nper ÷ 4; btot = st.nstep ÷ bs; nb = st.nblk
    a0, a1, a2, a3 = BH4
    wh = zeros(nb)
    for q in btot-nb:btot-1
        q < 0 && continue
        age = q - (btot - nb); u = (age + 0.5) / nb
        wh[mod(q, nb) + 1] = a0 - a1 * cos(2π * u) + a2 * cos(4π * u) - a3 * cos(6π * u)
    end
    wn = sum(a0 - a1 * cos(2π * (a + 0.5) / nb) + a2 * cos(4π * (a + 0.5) / nb) - a3 * cos(6π * (a + 0.5) / nb) for a in 0:nb-1)
    copyto!(st.wslot, T.(4 .* wh ./ wn))
    wsum!(bk)(st.S, st.acc, st.wslot, 2, nb; ndrange = size(st.S))
    st.fftS * st.S
    st.Q1, st.Q2 = st.Q2, st.Q1
    bottom_spec!(bk)(st.Pb, st.S, st.W1, st.W2, one(eltype(st.S)); ndrange = size(st.Pb))
    st.bfftP * st.Pb
    ramp4!(bk)(st.Pb, st.ramp; ndrange = size(st.Pb))
    β = st.nstep <= st.info[:relax_after] * st.Nper ? 1.0 : st.info[:relax]
    β == 1 ? copyto!(st.Q2, st.Pb) : (st.Q2 .= T(1 - β) .* st.Q1 .+ T(β) .* st.Pb)
    if st.info[:feedback]
        push!(st.info[:qmax], maximum(abs, st.Q2)); check_growth(st.info[:qmax])
    end
    st.tq = st.t
    wsum!(bk)(st.S, st.acc, st.wslot, 0, nb; ndrange = size(st.S))
    st.fftS * st.S
    extract(st, Array(st.S))
end

"Derivative along x into `out` (fused B-part + Bloch-cyclic Thomas for compact schemes)."
function dX!(st::EUVSim{T}, out, f, fwd) where {T}
    op = fwd ? st.xf : st.xb
    if op.tri
        dxline!(st.backend)(out, f, op.ph, T(op.a), T(op.b), op.hasb, st.nx, fwd, op.lo, op.cp, op.iv, op.Z, op.vn, op.den;
                            ndrange = (st.ny, st.nz))
    else
        dx!(st.backend)(out, f, op.ph, T(op.a), T(op.b), op.hasb, st.nx, fwd; ndrange = size(out))
    end
    out
end
function dY!(st::EUVSim{T}, out, f, fwd) where {T}
    st.yinv && return out                    # exact i ky, applied inside the update kernels
    op = fwd ? st.yf : st.yb
    if op.tri
        dyline!(st.backend)(out, f, op.ph, T(op.a), T(op.b), op.hasb, st.ny, fwd, op.lo, op.cp, op.iv, op.Z, op.vn, op.den;
                            ndrange = (st.nx, st.nz))
    else
        dy!(st.backend)(out, f, op.ph, T(op.a), T(op.b), op.hasb, st.ny, fwd; ndrange = size(out))
    end
    out
end
"z-derivative with the TFSF rows of input component c (1 Ex, 2 Ey, 3 Hx, 4 Hy) added before the solve."
function dZ!(st::EUVSim{T}, out, f, fwd, c, stop) where {T}
    op = fwd ? st.zf : st.zb
    rt0, nrt = st.info[:rowsT_rng][c]; rb0, nrb = st.info[:rowsB_rng][c]
    α = T(clamp((st.t - st.tq) / (st.Nper * st.dt), 0.0, 1.0))
    tf = Complex{T}(cis(-st.ws * st.t))
    if op.tri
        dzline!(st.backend)(out, f, op.a, op.b, op.hasb, st.nz, fwd, op.lo, op.cp, op.iv, st.Ptop, st.Q1, st.Q2, c,
                            rt0, nrt, Complex{T}(stop), rb0, nrb, tf, α; ndrange = (st.nx, st.ny))
    else
        dzpt!(st.backend)(out, f, op.a, op.b, op.hasb, st.nz, fwd, st.Ptop, st.Q1, st.Q2, c,
                          rt0, nrt, Complex{T}(stop), rb0, nrb, tf, α; ndrange = size(out))
    end
    out
end

function step!(st::EUVSim{T}) where {T}
    bk = st.backend; n = (st.nx, st.ny, st.nz); dt = T(st.dt); np = st.npml; nz = st.nz
    t = st.t
    bs = st.Nper ÷ 4
    slot = (st.nstep ÷ bs) % st.nblk + 1
    st.nstep % bs == 0 && fill!(view(st.acc, :, :, :, slot), 0)
    accum!(bk)(st.acc, st.E[1], st.E[2], st.deramp, st.ke, st.kb - 1, Complex{T}(cis(st.ws * t) / st.Nper), slot;
               ndrange = (st.nx, st.ny))
    sE = Complex{T}(ramp(st, t) * cis(-st.ws * t))                 # incident E phasor time factor at t^n
    sH = Complex{T}(ramp(st, t + st.dt / 2) * cis(-st.ws * (t + st.dt / 2)))
    α = T(clamp((t - st.tq) / (st.Nper * st.dt), 0.0, 1.0))
    tf = Complex{T}(cis(-st.ws * t))
    R = st.info[:rows4]
    E = st.E; H = st.H; c = st.stc
    updH_st!(bk)(H[1], H[2], H[3], E[1], E[2], E[3], st.cfd, c.c0f, length(c.cf), st.gd, length(c.g),
                 st.xf.ph, st.phy, st.yinv, st.kyv, st.nx, st.ny, nz, st.ψ[1], st.ψ[2], st.bH, st.aH, dt, np,
                 st.Ptop, st.Q1, st.Q2, R[1], R[2], sE, tf, α; ndrange = n)
    updE_st!(bk)(E[1], E[2], E[3], H[1], H[2], H[3], st.cbd, c.c0b, length(c.cb), st.gd, length(c.g),
                 st.xf.ph, st.phy, st.yinv, st.kyv, st.nx, st.ny, nz, st.ψ[3], st.ψ[4], st.bE, st.aE, dt, np,
                 st.Ptop, st.Q1, st.Q2, R[3], R[4], sH, tf, α, st.ca[1], st.cb[1], st.ca[2], st.cb[2], st.ca[3], st.cb[3];
                 ndrange = n)
    st.t += st.dt; st.nstep += 1
    st
end

"Reflected orders (r_s, r_p at z = habs) from the FFT'd one-period DFT Sh (host) of the top monitor."
function extract(st::EUVSim, Sh)
    N = st.info[:N]; zabs = st.info[:zabs]
    res = Dict{Tuple{Int, Int, Int}, NTuple{2, ComplexF64}}()
    for o in st.orders
        Ax = Sh[o.p, o.q, 1] / N / o.ofx; Ay = Sh[o.p, o.q, 2] / N / o.ofy
        # up wave: A(z) = A(zabs) e^{iθ (z - zabs)/h}
        back = exp(-im * o.θ * (st.z[st.ke] - zabs) / st.h)
        Ax *= back; Ay *= back
        kp = hypot(o.kx, o.ky); kh = kp > 1e-12 ? (o.kx / kp, o.ky / kp) : (1.0, 0.0)
        rs = -kh[2] * Ax + kh[1] * Ay
        rp = (kh[1] * Ax + kh[2] * Ay) * st.w0 / o.kz
        res[(o.batch, o.m, o.n)] = (rs, rp)
    end
    res
end

"Largest change of any reflected amplitude between two results of `period_update!`."
maxchange(a, b) = maximum(max(abs(a[k][1] - b[k][1]), abs(a[k][2] - b[k][2])) for k in keys(a))

"""
    tail_error(past) -> estimated distance of the last result in `past` from the steady state
Three times the largest distance between the last result and any of the results of the last max(20, n/4) periods (`past`: one
result per period from the first on, n = length(past)).  Waves near a Bloch cutoff leave an oscillating tail that falls very
slowly, so the change between two periods says little: it can be 100 times smaller than the error.  An estimate, not a
bound: on 31 line pitches (64 to 424 nm, 12 incidence-polarisations), against runs of 800 periods, the true error was below it in
99 % of the periods 40 to 400 and at most 1.48 times it (results/euv_fdtd/stability.txt).
"""
function tail_error(past)
    n = length(past); w = max(20, n ÷ 4)
    n > w || return Inf
    3 * maximum(maxchange(past[n], past[m]) for m in n-w:n-1)
end

"""
    run!(st; tol=1e-4, maxper=600, minper=25) -> orders Dict (batch, m, n) => (r_s, r_p)
Time-step period by period until the estimated distance of every reflected order from its steady state (`tail_error`; absolute,
unit incidence) is below `tol`, or, in single precision, until it is down to round-off.  `st.info` gets `:converged`, `:err` (the
estimate), `:periods` and `:hist` (change per period).  Warns when `maxper` is reached first; throws when the run diverges.
"""
function run!(st::EUVSim{T}; tol = 1e-4, maxper = 600, minper = 25, verbose = false) where {T}
    isempty(st.info[:late]) || error("run! cannot step the negative loss of average = :cubic: use steady! or average = :box")
    past = Any[]; hist = Float64[]; res = nothing; err = Inf; conv = false
    t0 = time(); noise = T == Float64 ? 0.0 : 12 * Float64(eps(T))
    for per in 1:maxper
        for _ in 1:st.Nper; step!(st); end
        res = period_update!(st)
        any(v -> !(isfinite(v[1]) && isfinite(v[2])), values(res)) && error("EUV FDTD: non-finite result after $per periods")
        isempty(past) || push!(hist, maxchange(res, past[end]))
        push!(past, res); n = length(past); n - max(20, n ÷ 4) > 1 && (past[n-max(20, n ÷ 4)-1] = nothing)      # out of the window
        err = tail_error(past); conv = err < max(tol, noise)
        verbose && per > 1 && @printf("  period %3d  max|Δr| = %.3e  estimated error %.3e\n", per, hist[end], err)
        per >= minper && conv && break
    end
    KA.synchronize(st.backend)
    st.info[:wall] = time() - t0; st.info[:steps] = st.nstep; st.info[:hist] = hist
    st.info[:periods] = st.nstep / st.Nper; st.info[:err] = err; st.info[:converged] = conv
    conv || @warn "EUV FDTD: not converged to tol = $tol after $maxper periods; estimated error of the orders $(round(err; sigdigits = 2))"
    res
end

# ---------------------------------------------------------------- steady state without a feedback loop in time
# State vector u = (E, H, ψ) as phasors at t = 0 (E on integer, H half a step earlier): one column per batch entry.
fields(st) = (st.E..., st.H..., st.ψ...)
nbatch(st) = st.yinv ? st.ny : 1
"Pairs (field array, its part of the state matrix `u`)."
function state_blocks(st, u)
    out = Any[]; o = 0
    for a in fields(st)
        if st.yinv
            m = size(a, 3); v = view(reshape(u, st.nx, :, st.ny), :, o+1:o+m, :); push!(out, (a, PermutedDimsArray(v, (1, 3, 2)))); o += m
        else
            push!(out, (a, reshape(view(u, o+1:o+length(a), 1), size(a)))); o += length(a)
        end
    end
    out
end
load_state!(st, u) = foreach(((a, v),) -> a .= v, state_blocks(st, u))
"Lateral spectrum of the tangential E in the field arrays at plane k, in the slots of `st.S`."
function plane_spec!(st, k)
    for c in 1:2; view(st.S, :, :, c) .= st.deramp .* view(st.E[c], :, :, k); end
    st.fftS * st.S
end
state_orders(st) = (plane_spec!(st, st.ke); extract(st, Array(st.S)))

"""
    block_map!(out, st, k, incident)
`out` = Π(u) for the state u in the field arrays: fix the multilayer injection Q = Γ × (downward wave of u) and the source for the
negative part of the loss, -iω (i min(ε'', 0)) u, step k periods with them (and with the incident wave if `incident`), and take the DFT of the state at the source frequency over the last period.  A steady
state is a fixed point of Π.  Within a block neither changes, so there is no feedback and no gain in the time stepping.
"""
function block_map!(out, st::EUVSim{T}, k, incident) where {T}
    plane_spec!(st, st.kb - 1)
    bottom_spec!(st.backend)(st.Pb, st.S, st.W1, st.W2, one(eltype(st.S)); ndrange = size(st.Pb))
    st.bfftP * st.Pb
    ramp4!(st.backend)(st.Pb, st.ramp; ndrange = size(st.Pb))
    copyto!(st.Q1, st.Pb); copyto!(st.Q2, st.Pb)
    for l in st.info[:late]; gather!(st.backend)(l.U, st.E[l.c], l.idx; ndrange = length(l.idx)); end
    ramp_T = st.ramp_T; st.ramp_T = incident ? 0.0 : Inf           # no turn-on: the DFT removes the static field it leaves
    st.t = 0.0; st.tq = 0.0; st.nstep = 0; fill!(out, 0); B = state_blocks(st, out)
    for n in 0:k*st.Nper-1
        if n >= (k - 1) * st.Nper
            c = Complex{T}(cis(2π * n / st.Nper) / st.Nper)
            for (a, v) in B; v .+= c .* a; end
        end
        tf = Complex{T}(cis(-st.ws * st.t)); step!(st)
        for l in st.info[:late]; addat!(st.backend)(st.E[l.c], l.U, l.coef, l.idx, tf; ndrange = length(l.idx)); end
    end
    st.ramp_T = ramp_T
    out
end
colnorms(w) = [Float64(norm(view(w, :, b))) for b in axes(w, 2)]

"""
    steady!(st; tol=1e-4, maxper=600, block=8, basis) -> orders Dict (batch, m, n) => (r_s, r_p)
Steady state by restarted GMRES on u - Π(u) = 0 (`block_map!`), `block` periods per iteration, `basis` iterations per restart (default
25, fewer if the basis would need more than 16 GB; one vector is the whole field).

Why it cannot diverge: inside a block the injection is fixed, so the stepping is the FDTD without the multilayer loop, and the
multilayer enters only through the linear system, whose residual GMRES never increases, whatever the loop gain.  What can go wrong
is that it stalls or that the system is singular; then `st.info[:converged]` is false.

Stops when the estimated distance of every reflected order from the steady state is below `tol`: 3 times the largest distance to the
results of the last 4 iterations.  An estimate, not a bound; measured in results/euv_fdtd/stability.txt.
`st.info` gets `:converged`, `:err`, `:periods`, `:hist` (change per iteration), `:resid` (relative residual, after each iteration),
`:wall`.  The fields are left at the steady state (phasors at t = 0).
"""
function steady!(st::EUVSim{T}; tol = 1e-4, maxper = 600, block = 8, basis = nothing, verbose = false) where {T}
    block >= 1 || error("block must be at least 1 (got $block)")
    C = Complex{T}; nb = nbatch(st); n = sum(length, fields(st)) ÷ nb; new(k...) = KA.zeros(st.backend, C, k...)
    m = basis === nothing ? clamp(floor(Int, 16e9 / (n * nb * sizeof(C))), 8, 25) : Int(basis); m >= 1 || error("basis must be at least 1 (got $m)")
    x = new(n, nb); w = new(n, nb); V = [new(n, m + 1) for _ in 1:nb]
    past = Any[]; hist = Float64[]; resid = Float64[]; err = Inf; conv = false; per = 0; b0 = Float64[]; res = nothing; t0 = time()
    while !conv && per + 2block <= maxper
        load_state!(st, x); base = state_orders(st)
        block_map!(w, st, block, true); per += block; w .-= x
        β = colnorms(w); all(isfinite, β) || error("EUV FDTD: non-finite field after $per periods")
        isempty(b0) && (b0 = β)
        live = [β[b] > 4eps(T) * b0[b] for b in 1:nb]               # false: solved to round-off (or nothing incident)
        res === nothing && (res = base)
        any(live) || (conv = true; err = isempty(past) ? 0.0 : min(err, tol); break)
        for b in 1:nb; live[b] ? (view(V[b], :, 1) .= view(w, :, b) ./ T(β[b])) : fill!(view(V[b], :, 1), 0); end
        Hb = [zeros(ComplexF64, m + 1, m) for _ in 1:nb]; Y = [ComplexF64[] for _ in 1:nb]; L = Any[]; rel = zeros(nb)
        for j in 1:m
            per + block <= maxper || break
            for b in 1:nb; copyto!(view(w, :, b), view(V[b], :, j)); end
            load_state!(st, w); push!(L, state_orders(st))
            block_map!(w, st, block, false); per += block
            for b in 1:nb
                live[b] || continue
                wb = view(w, :, b); Vb = view(V[b], :, 1:j); wb .= view(V[b], :, j) .- wb
                for _ in 1:2; h = Vb' * wb; mul!(wb, Vb, h, -one(C), one(C)); Hb[b][1:j, j] .+= Array(h); end      # Gram-Schmidt, twice
                η = Float64(norm(wb)); isfinite(η) || error("EUV FDTD: non-finite field after $per periods")
                Hb[b][j+1, j] = η
                A = Hb[b][1:j+1, 1:j]; e = zeros(ComplexF64, j + 1); e[1] = β[b]; Y[b] = qr(A) \ e; rel[b] = norm(e - A * Y[b]) / b0[b]
                if η <= 4eps(T) * norm(view(Hb[b], 1:j, j)); live[b] = false; fill!(view(V[b], :, j + 1), 0)       # invariant subspace: exact
                else; view(V[b], :, j + 1) .= wb ./ T(η); end
            end
            # orders of the present iterate: linear in the state
            res = Dict(k => ntuple(c -> base[k][c] + sum(Y[k[1]][i] * L[i][k][c] for i in eachindex(Y[k[1]]); init = 0.0im), 2) for k in keys(base))
            isempty(past) || push!(hist, maxchange(res, past[end]))
            push!(past, res); length(past) > 5 && popfirst!(past); push!(resid, maximum(rel))
            length(past) == 5 && (err = 3 * maximum(maxchange(res, q) for q in past[1:4]))
            conv = err < tol || !any(live)
            verbose && @printf("  period %3d  relative residual %.2e  estimated error %.2e\n", per, resid[end], err)
            conv && break
        end
        for b in 1:nb; isempty(Y[b]) || mul!(view(x, :, b), view(V[b], :, 1:length(Y[b])), todev(st.backend, C, Y[b]), one(C), one(C)); end
    end
    load_state!(st, x); KA.synchronize(st.backend)
    res === nothing && error("maxper = $maxper is below two blocks of $block periods")
    st.info[:wall] = time() - t0; st.info[:steps] = per * st.Nper; st.info[:hist] = hist; st.info[:resid] = resid
    st.info[:periods] = Float64(per); st.info[:err] = err; st.info[:converged] = conv
    conv || @warn "EUV FDTD: not converged to tol = $tol after $per periods; estimated error of the orders $(round(err; sigdigits = 2))"
    res
end

# ---------------------------------------------------------------- the shared EUV stack
"""
    euv_problem(; Lx, Ly=nothing, lines=..., ...) — default EUV mask from the shared spec:
TaBN 60 nm (n = 0.9497+0.0310i), Ru 2.5 nm, 40 × (Si 4.17 / Mo 2.78, Si first), substrate 0.978+0.0108i.
`shapes`: list of (Rect, eps) inside the absorber layer whose background is `absorber_bg`
(vacuum for openings, or TaBN with vacuum rects for contacts).
"""
const N_TaBN = 0.9497 + 0.0310im
const N_Ru = 0.8864 + 0.0170im
const N_Si = 0.9990 + 0.0018im
const N_Mo = 0.9238 + 0.0064im
const N_SUB = 0.978 + 0.0108im
function euv_problem(; Lx, Ly = nothing, shapes = Tuple{Rect, ComplexF64}[], absorber_bg = 1.0 + 0im, habs = 60.0,
                     nabs = N_TaBN, ncap = N_Ru, dcap = 2.5, nsi = N_Si, nmo = N_Mo, dsi = 4.17, dmo = 2.78, npairs = 40,
                     nsub = N_SUB, λ = 13.5)
    ml = Tuple{ComplexF64, Float64}[]
    for _ in 1:npairs
        push!(ml, (nsi^2, dsi)); push!(ml, (nmo^2, dmo))
    end
    layers = [Layer(0.0, habs, absorber_bg, shapes), Layer(-dcap, 0.0, ncap^2)]
    EUVProblem(λ = λ, Lx = Lx, Ly = Ly, habs = habs, layers = layers, ml = ml, eps_sub = nsub^2)
end

"""
    solve_euv(backend, T, prob, incs; method=:gmres, tol=1e-4, maxper, kw...) -> (orders, sim)
Build and solve.  `:gmres` is `steady!` (keywords `block`, `basis`), `:march` is `run!` (time stepping with the relaxed multilayer
loop, keyword `minper`; it needs `average = :box`, which is then the default).  Other keywords go to `EUVSim`.
"""
function solve_euv(backend, T, prob, incs; method = :gmres, tol = 1e-4, maxper = 600, minper = 25, block = 8,
                   basis = nothing, kw...)
    method in (:gmres, :march) || error("method must be :gmres or :march (got $method)")
    st = method == :march ? EUVSim(backend, T, prob, incs; average = :box, kw...) : EUVSim(backend, T, prob, incs; kw...)
    res = method == :march ? run!(st; tol, maxper, minper) : steady!(st; tol, maxper, block, basis)
    res, st
end

# ======================================================================= euv_bench spec / FMMAX reference I/O
"Minimal JSON reader (objects -> Dict{String,Any}, arrays -> Vector{Any}, numbers -> Float64)."
function read_json(path::AbstractString)
    s = read(path, String); i = Ref(1)
    ws() = (while i[] <= ncodeunits(s) && isspace(s[i[]]); i[] += 1; end)
    function val()
        ws(); c = s[i[]]
        if c == '{'
            d = Dict{String, Any}(); i[] += 1; ws()
            s[i[]] == '}' && (i[] += 1; return d)
            while true
                ws(); k = val(); ws(); s[i[]] == ':' || error("json :"); i[] += 1
                d[k] = val(); ws()
                s[i[]] == ',' ? (i[] += 1) : (s[i[]] == '}' ? (i[] += 1; return d) : error("json }"))
            end
        elseif c == '['
            a = Any[]; i[] += 1; ws()
            s[i[]] == ']' && (i[] += 1; return a)
            while true
                push!(a, val()); ws()
                s[i[]] == ',' ? (i[] += 1) : (s[i[]] == ']' ? (i[] += 1; return a) : error("json ]"))
            end
        elseif c == '"'
            j = i[] + 1; buf = IOBuffer()
            while s[j] != '"'
                if s[j] == '\\'
                    j += 1; write(buf, s[j] == 'n' ? '\n' : s[j])
                else
                    write(buf, s[j])
                end
                j = nextind(s, j)
            end
            i[] = j + 1; return String(take!(buf))
        elseif startswith(SubString(s, i[]), "true"); i[] += 4; return true
        elseif startswith(SubString(s, i[]), "false"); i[] += 5; return false
        elseif startswith(SubString(s, i[]), "null"); i[] += 4; return nothing
        else
            j = i[]
            while j <= ncodeunits(s) && (isdigit(s[j]) || s[j] in "+-.eE"); j += 1; end
            v = parse(Float64, s[i[]:j-1]); i[] = j; return v
        end
    end
    val()
end
spec_n(spec, name) = (v = spec["materials"][name]; complex(v[1], v[2]))
spec_eps(spec, name) = spec_n(spec, name)^2
"EUVProblem for spec case `case` (exact rectangles; 1D cases -> y-invariant)."
function spec_problem(spec, case::AbstractString)
    c = spec["cases"][case]
    oned = c["dim"] == 1
    shapes = Tuple{Rect, ComplexF64}[]
    for r in c["rects"]
        push!(shapes, (oned ? Rect(r[1], r[2]) : Rect(r[1], r[2], r[3], r[4]), spec_eps(spec, r[5])))
    end
    st = spec["stack_below"]["top_to_bottom"]
    st[1][1] == "Ru" || error("expected Ru cap first")
    layers = [Layer(0.0, spec["absorber"]["thickness"], spec_eps(spec, c["background"]), shapes),
              Layer(-st[1][2], 0.0, spec_eps(spec, "Ru"))]
    ml = Tuple{ComplexF64, Float64}[(spec_eps(spec, m), d) for (m, d) in st[2:end]]
    EUVProblem(λ = spec["wavelength"], Lx = c["Lx"], Ly = oned ? nothing : c["Ly"], habs = spec["absorber"]["thickness"],
               layers = layers, ml = ml, eps_sub = spec_eps(spec, spec["stack_below"]["substrate"]))
end
"Direction sines of a named incidence or incidence set."
function spec_sines(spec, name)
    haskey(spec["incidences"], name) && return [Tuple(Float64.(spec["incidences"][name]["s"]))], [name]
    v = spec["incidence_sets"][name]
    if v isa AbstractVector
        return [Tuple(Float64.(spec["incidences"][k]["s"])) for k in v], String.(v)
    end
    [Tuple(Float64.(x)) for x in v["s"]], ["$(name)_$i" for i in 1:length(v["s"])]
end
"""
Read an FMMAX reference text file (fmmax_ref.py `ref`): returns Dict (ib, pol, m, n) => (rs, rp) using the
spec polarisation basis (pol 1 = s, 2 = p incidence), and the header line.
"""
function read_fmmax_ref(path, spec, sines)
    k0 = 2π / spec["wavelength"]
    out = Dict{NTuple{4, Int}, NTuple{2, ComplexF64}}()
    hdr = ""
    c = nothing
    for ln in eachline(path)
        startswith(ln, "# case") && (hdr = ln)
        startswith(ln, "#") && continue
        f = split(ln); length(f) < 10 && continue
        ib, pol, m, n = parse.(Int, f[1:4]); v = parse.(Float64, f[5:10])
        up = (complex(v[1], v[2]), complex(v[3], v[4]), complex(v[5], v[6]))
        out[(ib, pol, m, n)] = (0im, 0im)
        out[(ib, pol, m, n)] = (up[1], up[2])     # store tangential E; converted below by caller with Lx,Ly
    end
    out, hdr
end
"r_s, r_p of an upgoing order from its tangential E (Ex, Ey) (spec basis)."
function rsp_from_Et(Ex, Ey, kx, ky, k0)
    kr = hypot(kx, ky); (ux, uy) = kr > 1e-12 * k0 ? (kx / kr, ky / kr) : (1.0, 0.0)
    kz = sqrt(complex(k0^2 - kr^2))
    rs = -uy * Ex + ux * Ey
    rp = (ux * Ex + uy * Ey) * k0 / kz        # e_p+ . up with up_z from transversality
    rs, rp
end

end # module
