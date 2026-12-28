# Exact 3D Bohren–Huffman Mie theory for a homogeneous sphere + 3D scattered-field FDTD3D driver
# with closed 6-face Poynting flux monitor (add-on file; include after `using MetaFD` and `src/fdtd3d.jl`).
#
# Normalised units: c = eps0 = mu0 = 1, lengths in um, e^{-i w t} convention (Im eps > 0 for loss).
#
#   * mie_sphere(eps, nh, a, λ)           exact 3D Mie efficiencies (Qext, Qsca, Qabs) via stable downward D_n
#   * pec_cavity_freq(L, mnp, eps)        exact 3D rectangular PEC cavity eigenfrequency omega_{mnp}
#   * slab_airy(n1, n2, n3, d, λ)         exact 1D/3D normal-incidence Airy/Fresnel complex (r, t, R, T, A)
#   * FluxBox3D / run_scatter3d!          3D scattered-field FDTD3D with exact 6-face Poynting energy conservation
using SpecialFunctions, LinearAlgebra, Printf

# ------------------------------------------------------------------ exact 3D Mie theory (sphere)
"""
    mie_sphere(eps, nh, a, λ; nmax=nothing) -> (Qext, Qsca, Qabs)

Exact 3D Mie efficiencies (Q = sigma / (pi a^2)) of a homogeneous sphere of radius `a` (um) and
complex permittivity `eps` in a lossless host of refractive index `nh`, at free-space wavelength `λ` (um).
Uses Bohren & Huffman Ch. 4 with downward recurrence for the logarithmic derivative D_n(mx) so that
arbitrary lossy metals and large size parameters are numerically stable to machine precision.
"""
function mie_sphere(eps, nh, a, λ; nmax = nothing)
    x = 2π * nh * a / λ
    m = sqrt(complex(eps)) / nh
    mx = m * x
    N = nmax === nothing ? ceil(Int, x + 4 * x^(1 / 3) + 4) + 2 : nmax
    Nmx = max(N, ceil(Int, abs(mx))) + 25
    D = zeros(ComplexF64, Nmx + 1)          # D[n+1] = D_n(mx)
    for n in Nmx:-1:1
        nz = n / mx
        D[n] = nz - 1 / (D[n + 1] + nz)
    end
    pref = sqrt(π * x / 2)
    ψ(n) = pref * besselj(n + 0.5, x)
    ξ(n) = pref * hankelh1(n + 0.5, x)
    se = 0.0; ss = 0.0
    ψm = ψ(0); ξm = ξ(0)
    for n in 1:N
        ψn = ψ(n); ξn = ξ(n)
        Dn = D[n + 1]
        ta = Dn / m + n / x
        tb = m * Dn + n / x
        an = (ta * ψn - ψm) / (ta * ξn - ξm)
        bn = (tb * ψn - ψm) / (tb * ξn - ξm)
        w = 2n + 1
        se += w * real(an + bn)
        ss += w * (abs2(an) + abs2(bn))
        ψm = ψn; ξm = ξn
    end
    Qe = 2 / x^2 * se
    Qs = 2 / x^2 * ss
    Qe, Qs, Qe - Qs
end

# ------------------------------------------------------------------ closed-form 1D/3D analytical references
"Exact 3D rectangular PEC cavity eigenfrequency omega_{mnp} for box L = (Lx, Ly, Lz) filled with eps."
pec_cavity_freq(L::NTuple{3, Real}, mnp::NTuple{3, Int}, eps::Real = 1.0) =
    π / sqrt(eps) * sqrt((mnp[1] / L[1])^2 + (mnp[2] / L[2])^2 + (mnp[3] / L[3])^2)

"""
Exact normal-incidence Fresnel/Airy solution for a homogeneous slab of complex index n2 and thickness d
between lossless media n1 (incident) and n3 (transmitted). Returns `(r, t, R, T, A)`.
"""
function slab_airy(n1, n2, n3, d, λ)
    k0 = 2π / λ; δ = k0 * complex(n2) * d
    r12 = (n1 - n2) / (n1 + n2); t12 = 2n1 / (n1 + n2)
    r23 = (n2 - n3) / (n2 + n3); t23 = 2n2 / (n2 + n3)
    e2 = exp(2im * δ); e1 = exp(im * δ)
    den = 1 + r12 * r23 * e2
    r = (r12 + r23 * e2) / den
    t = t12 * t23 * e1 / den
    R = abs2(r)
    T = real(n3) / real(n1) * abs2(t)
    (r = r, t = t, R = R, T = T, A = 1 - R - T)
end

# ------------------------------------------------------------------ 3D scattered-field FDTD3D + 6-face FluxBox
"""
Closed 6-face rectangular Poynting flux box on integer indices [iL, iR] x [jB, jT] x [kD, kU]
for 3D scattered-field scattering in vacuum background (incident along +x, E_inc || z, H_inc || -y).
Accumulates running DFTs of the tangential E and spatially centered H on all 6 faces at their
exact staggered time stamps (E at t_n, H at t_{n+1/2}).
"""
mutable struct FluxBox3D
    iL::Int; iR::Int; jB::Int; jT::Int; kD::Int; kU::Int
    ω::Vector{Float64}
    stride::Int
    # 6 faces: xR, xL (Ey, Ez, Hy, Hz); yT, yB (Ex, Ez, Hx, Hz); zU, zD (Ex, Ey, Hx, Hy)
    # Each array has shape (n1, n2, nf)
    xR_Ey::Array{ComplexF64, 3}; xR_Hz::Array{ComplexF64, 3}; xR_Ez::Array{ComplexF64, 3}; xR_Hy::Array{ComplexF64, 3}
    xL_Ey::Array{ComplexF64, 3}; xL_Hz::Array{ComplexF64, 3}; xL_Ez::Array{ComplexF64, 3}; xL_Hy::Array{ComplexF64, 3}
    yT_Ez::Array{ComplexF64, 3}; yT_Hx::Array{ComplexF64, 3}; yT_Ex::Array{ComplexF64, 3}; yT_Hz::Array{ComplexF64, 3}
    yB_Ez::Array{ComplexF64, 3}; yB_Hx::Array{ComplexF64, 3}; yB_Ex::Array{ComplexF64, 3}; yB_Hz::Array{ComplexF64, 3}
    zU_Ex::Array{ComplexF64, 3}; zU_Hy::Array{ComplexF64, 3}; zU_Ey::Array{ComplexF64, 3}; zU_Hx::Array{ComplexF64, 3}
    zD_Ex::Array{ComplexF64, 3}; zD_Hy::Array{ComplexF64, 3}; zD_Ey::Array{ComplexF64, 3}; zD_Hx::Array{ComplexF64, 3}
end

function FluxBox3D(iL::Int, iR::Int, jB::Int, jT::Int, kD::Int, kU::Int, ω::AbstractVector; stride::Int = 1)
    nf = length(ω)
    nx = iR - iL; ny = jT - jB; nz = kU - kD
    Z(a, b) = zeros(ComplexF64, a, b, nf)
    FluxBox3D(iL, iR, jB, jT, kD, kU, collect(Float64, ω), stride,
              Z(ny, nz + 1), Z(ny, nz + 1), Z(ny + 1, nz), Z(ny + 1, nz),
              Z(ny, nz + 1), Z(ny, nz + 1), Z(ny + 1, nz), Z(ny + 1, nz),
              Z(nx + 1, nz), Z(nx + 1, nz), Z(nx, nz + 1), Z(nx, nz + 1),
              Z(nx + 1, nz), Z(nx + 1, nz), Z(nx, nz + 1), Z(nx, nz + 1),
              Z(nx, ny + 1), Z(nx, ny + 1), Z(nx + 1, ny), Z(nx + 1, ny),
              Z(nx, ny + 1), Z(nx, ny + 1), Z(nx + 1, ny), Z(nx + 1, ny))
end

@inline function _acc2d!(A::Array{ComplexF64, 3}, v::Float64, a::Int, b::Int, ph::Vector{ComplexF64})
    @inbounds for f in eachindex(ph)
        A[a, b, f] += v * ph[f]
    end
end

function dft3_H!(fb::FluxBox3D, st::FDTD3D, t::Float64, ph::Vector{ComplexF64})
    wgt = fb.stride * Float64(st.dt)
    @inbounds for f in eachindex(fb.ω); ph[f] = cis(fb.ω[f] * t) * wgt; end
    Hx, Hy, Hz = st.H[1], st.H[2], st.H[3]
    iL, iR, jB, jT, kD, kU = fb.iL, fb.iR, fb.jB, fb.jT, fb.kD, fb.kU
    nx = iR - iL; ny = jT - jB; nz = kU - kD
    # x faces
    @inbounds for kk in 1:nz+1, jj in 1:ny
        j = jB + jj - 1; k = kD + kk - 1
        _acc2d!(fb.xR_Hz, 0.5 * (Float64(Hz[iR - 1, j, k]) + Float64(Hz[iR, j, k])), jj, kk, ph)
        _acc2d!(fb.xL_Hz, 0.5 * (Float64(Hz[iL - 1, j, k]) + Float64(Hz[iL, j, k])), jj, kk, ph)
    end
    @inbounds for kk in 1:nz, jj in 1:ny+1
        j = jB + jj - 1; k = kD + kk - 1
        _acc2d!(fb.xR_Hy, 0.5 * (Float64(Hy[iR - 1, j, k]) + Float64(Hy[iR, j, k])), jj, kk, ph)
        _acc2d!(fb.xL_Hy, 0.5 * (Float64(Hy[iL - 1, j, k]) + Float64(Hy[iL, j, k])), jj, kk, ph)
    end
    # y faces
    @inbounds for kk in 1:nz, ii in 1:nx+1
        i = iL + ii - 1; k = kD + kk - 1
        _acc2d!(fb.yT_Hx, 0.5 * (Float64(Hx[i, jT - 1, k]) + Float64(Hx[i, jT, k])), ii, kk, ph)
        _acc2d!(fb.yB_Hx, 0.5 * (Float64(Hx[i, jB - 1, k]) + Float64(Hx[i, jB, k])), ii, kk, ph)
    end
    @inbounds for kk in 1:nz+1, ii in 1:nx
        i = iL + ii - 1; k = kD + kk - 1
        _acc2d!(fb.yT_Hz, 0.5 * (Float64(Hz[i, jT - 1, k]) + Float64(Hz[i, jT, k])), ii, kk, ph)
        _acc2d!(fb.yB_Hz, 0.5 * (Float64(Hz[i, jB - 1, k]) + Float64(Hz[i, jB, k])), ii, kk, ph)
    end
    # z faces
    @inbounds for jj in 1:ny+1, ii in 1:nx
        i = iL + ii - 1; j = jB + jj - 1
        _acc2d!(fb.zU_Hy, 0.5 * (Float64(Hy[i, j, kU - 1]) + Float64(Hy[i, j, kU])), ii, jj, ph)
        _acc2d!(fb.zD_Hy, 0.5 * (Float64(Hy[i, j, kD - 1]) + Float64(Hy[i, j, kD])), ii, jj, ph)
    end
    @inbounds for jj in 1:ny, ii in 1:nx+1
        i = iL + ii - 1; j = jB + jj - 1
        _acc2d!(fb.zU_Hx, 0.5 * (Float64(Hx[i, j, kU - 1]) + Float64(Hx[i, j, kU])), ii, jj, ph)
        _acc2d!(fb.zD_Hx, 0.5 * (Float64(Hx[i, j, kD - 1]) + Float64(Hx[i, j, kD])), ii, jj, ph)
    end
end

function dft3_E!(fb::FluxBox3D, st::FDTD3D, t::Float64, ph::Vector{ComplexF64})
    wgt = fb.stride * Float64(st.dt)
    @inbounds for f in eachindex(fb.ω); ph[f] = cis(fb.ω[f] * t) * wgt; end
    Ex, Ey, Ez = st.E[1], st.E[2], st.E[3]
    iL, iR, jB, jT, kD, kU = fb.iL, fb.iR, fb.jB, fb.jT, fb.kD, fb.kU
    nx = iR - iL; ny = jT - jB; nz = kU - kD
    @inbounds for kk in 1:nz+1, jj in 1:ny
        j = jB + jj - 1; k = kD + kk - 1
        _acc2d!(fb.xR_Ey, Float64(Ey[iR, j, k]), jj, kk, ph)
        _acc2d!(fb.xL_Ey, Float64(Ey[iL, j, k]), jj, kk, ph)
    end
    @inbounds for kk in 1:nz, jj in 1:ny+1
        j = jB + jj - 1; k = kD + kk - 1
        _acc2d!(fb.xR_Ez, Float64(Ez[iR, j, k]), jj, kk, ph)
        _acc2d!(fb.xL_Ez, Float64(Ez[iL, j, k]), jj, kk, ph)
    end
    @inbounds for kk in 1:nz, ii in 1:nx+1
        i = iL + ii - 1; k = kD + kk - 1
        _acc2d!(fb.yT_Ez, Float64(Ez[i, jT, k]), ii, kk, ph)
        _acc2d!(fb.yB_Ez, Float64(Ez[i, jB, k]), ii, kk, ph)
    end
    @inbounds for kk in 1:nz+1, ii in 1:nx
        i = iL + ii - 1; k = kD + kk - 1
        _acc2d!(fb.yT_Ex, Float64(Ex[i, jT, k]), ii, kk, ph)
        _acc2d!(fb.yB_Ex, Float64(Ex[i, jB, k]), ii, kk, ph)
    end
    @inbounds for jj in 1:ny+1, ii in 1:nx
        i = iL + ii - 1; j = jB + jj - 1
        _acc2d!(fb.zU_Ex, Float64(Ex[i, j, kU]), ii, jj, ph)
        _acc2d!(fb.zD_Ex, Float64(Ex[i, j, kD]), ii, jj, ph)
    end
    @inbounds for jj in 1:ny, ii in 1:nx+1
        i = iL + ii - 1; j = jB + jj - 1
        _acc2d!(fb.zU_Ey, Float64(Ey[i, j, kU]), ii, jj, ph)
        _acc2d!(fb.zD_Ey, Float64(Ey[i, j, kD]), ii, jj, ph)
    end
end

"""
    run_scatter3d!(st, fb, eps_z; x0, f0, tw, t0, T_end, nh=1.0) -> (σsca, σabs, σext, residual)

Scattered-field 3D FDTD in a uniform host of index `nh` (default 1.0), incident plane wave along +x
polarized along z: E_inc,z(x, t) = exp(-((τ - t0)/tw)^2) sin(2π f0 (τ - t0)), τ = t - nh (x - x0).
The scattered-field source -((eps_z - nh^2) * dE_inc) acts ONLY at cells where eps_z != nh^2.
Returns cross sections (σsca, σabs, σext) at frequencies `fb.ω` (um^2) and final field residual.
"""
function run_scatter3d!(st::FDTD3D{T}, fb::FluxBox3D, eps_z::Array{<:Real, 3};
                        x0::Float64, f0::Float64, tw::Float64, t0::Float64, T_end::Float64, nh::Float64 = 1.0) where {T}
    st.backend isa CPU || error("run_scatter3d! currently runs on CPU backend")
    nx, ny, nz = st.n; h = Float64(st.h); dt = Float64(st.dt); eb = nh^2
    # Pre-index active scatterer cells where eps_z != eb (sparse list -> tiny source cost!)
    act_i = Int[]; act_j = Int[]; act_k = Int[]; act_de = T[]
    for k in 1:nz, j in 1:ny, i in 1:nx
        de = Float64(eps_z[i, j, k]) - eb
        if abs(de) > 1e-14
            push!(act_i, i); push!(act_j, j); push!(act_k, k); push!(act_de, T(de))
        end
    end
    nact = length(act_i)
    deinc = zeros(T, nx)
    ginc(τ) = (u = (τ - t0) / tw; abs(u) < 9.0 ? exp(-u * u) * sinpi(2 * f0 * (τ - t0)) : 0.0)
    e_prev = [ginc(-nh * ((i - 1) * h - x0)) for i in 1:nx]
    e_curr = similar(e_prev)
    ph = zeros(ComplexF64, length(fb.ω))
    nsteps = ceil(Int, T_end / dt)
    peak = 0.0
    Ez = st.E[3]; dDz = st.dD[3]
    for n in 1:nsteps
        update_H!(st)
        synchronize(st)
        n % fb.stride == 0 && dft3_H!(fb, st, st.t + 0.5dt, ph)
        tn1 = st.t + dt
        @inbounds for i in 1:nx
            v = ginc(tn1 - nh * ((i - 1) * h - x0))
            deinc[i] = T(v - e_prev[i])
            e_curr[i] = v
        end
        e_prev, e_curr = e_curr, e_prev
        if !st.nonlinear && !st.bop[1].tri && !st.green && sum(st.npa) == 0 && sum(st.nda) == 0 && st.has_eps
            # Fast fused explicit path: advance E linearly, then apply sparse scattered-field source directly to Ez
            _advance_E_lin!(st, st.dt)
            synchronize(st)
            ec3 = st.eps_comp[3]
            @inbounds for m in 1:nact
                i = act_i[m]; j = act_j[m]; k = act_k[m]
                Ez[i, j, k] -= act_de[m] * deinc[i] / ec3[i, j, k]
            end
        else
            curl_H!(st)
            synchronize(st)
            @inbounds for m in 1:nact
                dDz[act_i[m], act_j[m], act_k[m]] -= act_de[m] * deinc[act_i[m]]
            end
            constitutive!(st)
            synchronize(st)
        end
        st.t = tn1
        n % fb.stride == 0 && dft3_E!(fb, st, st.t, ph)
        if n % 20 == 0
            peak = max(peak, Float64(maximum(abs, Ez)))
        end
    end
    res = Float64(maximum(abs, Ez)) / max(peak, 1e-30)
    # Continuous FT of incident waveform G(ω) = ∫ g(τ) e^{iωτ} dτ
    τs = range(t0 - 9tw, t0 + 9tw; length = 20001); dτ = step(τs)
    G = [sum(ginc(τ) * cis(w * τ) for τ in τs) * dτ for w in fb.ω]
    σs, σa = flux3d_cross_sections(fb, h, x0, nh, G)
    σs, σa, σs .+ σa, res
end

function flux3d_cross_sections(fb::FluxBox3D, h::Float64, x0::Float64, nh::Float64, G::Vector{ComplexF64})
    nf = length(fb.ω); h2 = h * h
    iL, iR, jB, jT, kD, kU = fb.iL, fb.iR, fb.jB, fb.jT, fb.kD, fb.kU
    nx = iR - iL; ny = jT - jB; nz = kU - kD
    wt(m, M) = (m == 1 || m == M) ? 0.5 : 1.0
    σs = zeros(nf); σa = zeros(nf)
    for f in 1:nf
        w = fb.ω[f]; Gf = G[f]; I0 = 0.5 * nh * abs2(Gf)
        phx(x) = Gf * cis(w * nh * (x - x0))
        xR_e = phx((iR - 1) * h); xR_h = -nh * xR_e
        xL_e = phx((iL - 1) * h); xL_h = -nh * xL_e
        xi_e = [phx((iL + ii - 2) * h) for ii in 1:nx+1]
        xh_h = [-nh * phx((iL + ii - 1.5) * h) for ii in 1:nx]

        Ps = 0.0; Pt = 0.0
        # ±x faces: Sx = 0.5 Re(Ey Hz* - Ez Hy*)
        @inbounds for kk in 1:nz+1
            wk = wt(kk, nz + 1)
            for jj in 1:ny
                Ps += wk * real(fb.xR_Ey[jj, kk, f] * conj(fb.xR_Hz[jj, kk, f]) -
                                fb.xL_Ey[jj, kk, f] * conj(fb.xL_Hz[jj, kk, f]))
                Pt += wk * real(fb.xR_Ey[jj, kk, f] * conj(fb.xR_Hz[jj, kk, f]) -
                                fb.xL_Ey[jj, kk, f] * conj(fb.xL_Hz[jj, kk, f]))
            end
        end
        @inbounds for kk in 1:nz, jj in 1:ny+1
            wj = wt(jj, ny + 1)
            Ps += wj * real(-fb.xR_Ez[jj, kk, f] * conj(fb.xR_Hy[jj, kk, f]) +
                             fb.xL_Ez[jj, kk, f] * conj(fb.xL_Hy[jj, kk, f]))
            Pt += wj * real(-(fb.xR_Ez[jj, kk, f] + xR_e) * conj(fb.xR_Hy[jj, kk, f] + xR_h) +
                             (fb.xL_Ez[jj, kk, f] + xL_e) * conj(fb.xL_Hy[jj, kk, f] + xL_h))
        end
        # ±y faces: Sy = 0.5 Re(Ez Hx* - Ex Hz*)
        @inbounds for kk in 1:nz, ii in 1:nx+1
            wi = wt(ii, nx + 1); ei = xi_e[ii]
            Ps += wi * real(fb.yT_Ez[ii, kk, f] * conj(fb.yT_Hx[ii, kk, f]) -
                            fb.yB_Ez[ii, kk, f] * conj(fb.yB_Hx[ii, kk, f]))
            Pt += wi * real((fb.yT_Ez[ii, kk, f] + ei) * conj(fb.yT_Hx[ii, kk, f]) -
                            (fb.yB_Ez[ii, kk, f] + ei) * conj(fb.yB_Hx[ii, kk, f]))
        end
        @inbounds for kk in 1:nz+1
            wk = wt(kk, nz + 1)
            for ii in 1:nx
                d = wk * real(-fb.yT_Ex[ii, kk, f] * conj(fb.yT_Hz[ii, kk, f]) +
                               fb.yB_Ex[ii, kk, f] * conj(fb.yB_Hz[ii, kk, f]))
                Ps += d; Pt += d
            end
        end
        # ±z faces: Sz = 0.5 Re(Ex Hy* - Ey Hx*)
        @inbounds for jj in 1:ny+1
            wj = wt(jj, ny + 1)
            for ii in 1:nx
                hi = xh_h[ii]
                Ps += wj * real(fb.zU_Ex[ii, jj, f] * conj(fb.zU_Hy[ii, jj, f]) -
                                fb.zD_Ex[ii, jj, f] * conj(fb.zD_Hy[ii, jj, f]))
                Pt += wj * real(fb.zU_Ex[ii, jj, f] * conj(fb.zU_Hy[ii, jj, f] + hi) -
                                fb.zD_Ex[ii, jj, f] * conj(fb.zD_Hy[ii, jj, f] + hi))
            end
        end
        @inbounds for jj in 1:ny, ii in 1:nx+1
            wi = wt(ii, nx + 1)
            d = wi * real(-fb.zU_Ey[ii, jj, f] * conj(fb.zU_Hx[ii, jj, f]) +
                           fb.zD_Ey[ii, jj, f] * conj(fb.zD_Hx[ii, jj, f]))
            Ps += d; Pt += d
        end
        σs[f] = 0.5 * h2 * Ps / I0
        σa[f] = -0.5 * h2 * Pt / I0
    end
    σs, σa
end
