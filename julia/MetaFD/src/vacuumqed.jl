# VacuumQED: planar Lifshitz / Green's-function engine on the imaginary-frequency axis.
# Add-on file (not part of the MetaFD module):  include(".../src/vacuumqed.jl"); using .VacuumQED
#
# Units: natural units hbar = c = 1, Heaviside-Lorentz fields, lengths in um, imaginary frequency
# xi in um^-1 (= xi_SI / c).  Energy densities / stresses come out in um^-4; multiply by
# HBARC_J_UM4 (= hbar c / (1 um)^4 = 0.0316 J/m^3 = 0.0316 Pa) for SI.
#
# Geometry.  A vacuum region (the "gap") 0 < z < a between a lower side (z < 0) and an upper side
# (z > a); `upper = nothing` gives a vacuum half-space z > 0 above an isolated lower side.  Each side is
# a list of layers (from the gap outward) on a back medium (half-space, PEC or PMC).
#
# Plane-wave basis in the vacuum region (per xi, k = k(cos phi, sin phi), w = i xi, kz = i kappa,
# kappa = sqrt(xi^2 + k^2); "up" = +z):
#   s:  E = s_hat,                B = k_pm x s_hat / w          (s_hat = z_hat x k_hat)
#   p:  B = s_hat,                E = -k_pm x s_hat / w          k_pm = k k_hat +- kz z_hat
# r_s is the E-amplitude ratio, r_p the B-amplitude ratio, so PEC: r_s = -1, r_p = +1.
# R1 (2x2, s/p) maps down-going amplitudes at z = 0 to up-going ones; R2 maps up-going amplitudes at
# z = a to down-going ones.
#
# Scattered (vacuum-subtracted) equal-time correlators at z (T = 0, symmetrised), obtained from the
# fluctuation-dissipation theorem and the Wick rotation w -> i xi of the real-frequency mode sum:
#   <X_i Y_j>(z) = Int dxi d^2k / (2pi)^3  w(xi,k) Re[ (C_XY + C_YX^T)/2 ]_ij ,   w = i w^2/kz = -xi^2/kappa
#   C_XY = X+ N1 rho1 rho2 Y+^T + X+ N1 rho1 Y-^T + X- N2 rho2 rho1 Y-^T + X- N2 rho2 Y+^T
#   rho1 = R1 e^{-2 kappa z},  rho2 = R2 e^{-2 kappa (a - z)},  N1 = (I - rho1 rho2)^-1,  N2 = (I - rho2 rho1)^-1
# X+- (3x2) are the up/down basis vectors of field X in {E, B}.  For PEC plates this reproduces
# Brown-Maclay diag(-1, 1, 1, -3) pi^2/(720 a^4) and <E^2> = 3/(16 pi^2 z^4) near one plate.
# Stress tensor (signature -+++ indices up): T00 = (E^2 + B^2)/2, T0i = (E x B)_i,
# Tij = delta_ij T00 - E_i E_j - B_i B_j.  The normal stress P = Tzz; P1 = Txx, P2 = Tyy.
# NOTE: with this construction the trace -T00 + sum Tii vanishes identically (algebraically), so
# "tracelessness" is a consistency check of the assembly only; dP/dz = 0 is a non-trivial check.
#
# Media.  Isotropic and uniaxial (optic axis normal or in-plane at angle phi_c) permittivities eps(i xi).
# Anisotropic sides use a 4x4 Berreman matrix for psi = (Ex, Ey, Bx, By):  d psi/dz = i M psi, the
# mode subspace that is bounded inside the side is carried from the back medium to the gap with the
# stable ratio rho = c_up c_dn^-1 (all exponentials decay).  The upper side is obtained from the lower
# routine by the z-mirror (s -> s, p -> -p), valid for permittivity tensors with eps_xz = eps_yz = 0.
#
# Finite temperature: Int_0^inf dxi/(2pi) -> T sum'_n over Matsubara xi_n = 2 pi n T (T in um^-1),
# plus the free blackbody tensor (pi^2 T^4 / 45) diag(3, 1, 1, 1) if `blackbody = true`.
module VacuumQED
using LinearAlgebra, Printf

export Medium, PEC, PMC, Iso, Uniaxial, Side, Planar, eps_tensor, nondispersive, plasma, drude_metal,
       LN_eps, LN_medium, sio2_eps, si_eps, au_drude, reflection, correlators, stress_tensor,
       casimir_pressure, lifshitz_energy, casimir_torque, vacuum_invariants, qei_check, scattered_two_point,
       HBARC_J_UM4, HBARC_EV_UM, ev2k, cm2k, kelvin2k, ln_index_check, LN_LO, LN_OSC, LN_PH_LEGACY

const HBARC_J_UM4 = 1.054571817e-34 * 299_792_458.0 / 1e-24   # J/m^3 per um^-4
const HBARC_EV_UM = 0.19732698041                                 # eV um
ev2k(E) = E / HBARC_EV_UM                     # photon energy (eV) -> um^-1
cm2k(nu) = 2π * nu * 1e-4                     # wavenumber (cm^-1) -> angular um^-1
kelvin2k(T) = 8.617333262e-5 * T / HBARC_EV_UM  # k_B T / (hbar c) in um^-1

# ---------------------------------------------------------------- media
abstract type Medium end
struct PEC <: Medium end
struct PMC <: Medium end
"Isotropic medium with eps(i xi) given as a function of xi (um^-1)."
struct Iso{F} <: Medium
    ε::F
    name::String
end
"""Uniaxial medium: eps_o(xi), eps_e(xi); optic axis `axis = :normal` (c || z) or `:inplane` (c in the
xy plane at angle `φc` from x)."""
struct Uniaxial{F,G} <: Medium
    εo::F
    εe::G
    axis::Symbol
    φc::Float64
    name::String
end
Uniaxial(εo, εe, axis::Symbol; φc = 0.0, name = "uniaxial") = Uniaxial(εo, εe, axis, φc, name)

isiso(::Medium) = false
isiso(::Iso) = true
isiso(::PEC) = true
isiso(::PMC) = true

function eps_tensor(m::Iso, ξ)
    e = m.ε(ξ); Matrix{ComplexF64}(e * I, 3, 3)
end
function eps_tensor(m::Uniaxial, ξ)
    eo = m.εo(ξ); ee = m.εe(ξ)
    c = m.axis === :normal ? [0.0, 0.0, 1.0] : [cos(m.φc), sin(m.φc), 0.0]
    ComplexF64.(eo * I(3) .+ (ee - eo) .* (c * c'))
end

nondispersive(ε) = Iso(ξ -> ε, "eps=$(ε)")
plasma(ωp) = Iso(ξ -> 1 + ωp^2 / ξ^2, "plasma(wp=$(ωp))")
drude_metal(ωp, γ; name = "Drude") = Iso(ξ -> 1 + ωp^2 / (ξ * (ξ + γ)), name)
"Au Drude, wp = 9.0 eV, gamma = 35 meV (Lambrecht & Reynaud, EPJD 8, 309 (2000))."
au_drude() = drude_metal(ev2k(9.0), ev2k(0.035); name = "Au(Drude 9.0 eV, 35 meV)")
"Fused silica: Malitson (1965) 3-term Sellmeier evaluated at i xi (the IR term gives eps(0) = 3.0)."
function sio2_eps(ξ)
    BL = ((0.6961663, 0.0684043), (0.4079426, 0.1162414), (0.8974794, 9.896161))
    1 + sum(B * (2π / l)^2 / ((2π / l)^2 + ξ^2) for (B, l) in BL)
end
"Silicon: single-oscillator eps(i xi) = 1 + (11.87 - 1)/(1 + (xi/w0)^2), w0 = 4.34 eV (Bergstrom 1997)."
si_eps(ξ) = 1 + (11.87 - 1) / (1 + (ξ / ev2k(4.34))^2)

# LiNbO3: Zelmon (1997) UV Sellmeier terms (the third, effective-IR, term is dropped) PLUS a sum of damped Lorentz
# phonon oscillators (classical-oscillator fit of the IR reflectivity of Barker & Loudon, Phys. Rev. 158, 433 (1967);
# values as tabulated in arXiv:1904.09701 Tables 1-2), additive model
#     eps(w) = eps_UV(w) + sum_j S_j TO_j^2 / (TO_j^2 - w^2 - i G_j w),     S_j > 0, G_j > 0.
# A sum of positive-strength Lorentzians is passive and KK-consistent by construction; its LO frequencies (zeros of eps)
# are automatically interlaced with the TO poles.  eps_UV(0) = 4.58 (e) / 4.90 (o) plays the role of Barker & Loudon's
# eps_inf (4.6 / 5.0).  eps_e(0) = 24.29, eps_o(0) = 41.18 (measured clamped 26-29 / 44-46, DFPT 26.0 / 40.0).
# (Dec 2026) This REPLACES the factorised TO/LO product with Bernhardt et al. (2024) mode frequencies, whose TO/LO lists
# are not interlaced (LO_j > TO_{j+1}) and which therefore had negative oscillator strengths (-0.697 at TO 367 and -0.033
# at TO 660 cm^-1 (o), -0.195 at TO 331 (e)); that model is kept as LN_PH_LEGACY / phonons = :legacy for reproducibility.
const LN_UV = Dict(:e => ((2.9804, 0.02047), (0.5981, 0.0666)), :o => ((2.6734, 0.01764), (1.2290, 0.05914)))
"Barker & Loudon (1967) oscillators: (TO cm^-1, S, G cm^-1); A1 = extraordinary (e), E = ordinary (o)."
const LN_OSC = Dict(:e => [(248.0, 16.0, 21.0), (274.0, 1.0, 14.0), (307.0, 0.16, 25.0), (628.0, 2.55, 34.0)],
                    :o => [(152.0, 22.0, 14.0), (236.0, 0.8, 12.0), (265.0, 5.5, 12.0), (322.0, 2.2, 11.0),
                           (363.0, 2.3, 33.0), (431.0, 0.18, 12.0), (586.0, 3.3, 35.0)])
const LN_PH_LEGACY = Dict(:e => ([250.0, 275, 331, 632], [275.0, 333, 428, 873]),
                          :o => ([151.0, 236, 265, 321, 360, 367, 431, 579, 660], [194.0, 238, 296, 345, 369, 425, 457, 661, 880]))
const LN_PH = LN_PH_LEGACY          # backward-compatible name (legacy factorised model)
"""eps(w) of LiNbO3 (axis :e or :o) at complex angular frequency w (um^-1); w = i xi gives eps(i xi).
phonons = true (Barker-Loudon oscillators, default), false (UV only), :legacy (old factorised TO/LO product);
lossless = true drops the oscillator damping (on the imaginary axis the damping changes eps by < 1e-3 at xi > 0.1)."""
function LN_eps(axis::Symbol, ω; phonons = true, lossless = false)
    e = 1 + sum(B * (2π)^2 / C / ((2π)^2 / C - ω^2) for (B, C) in LN_UV[axis])
    if phonons === :legacy
        TO, LO = LN_PH_LEGACY[axis]
        for (t, l) in zip(TO, LO)
            e *= (cm2k(l)^2 - ω^2) / (cm2k(t)^2 - ω^2)
        end
    elseif phonons === true
        for (t, S, G) in LN_OSC[axis]
            w0 = cm2k(t); g = lossless ? 0.0 : cm2k(G)
            e += S * w0^2 / (w0^2 - ω^2 - im * g * ω)
        end
    end
    e
end
"LO frequencies (cm^-1) of the lossless oscillator model: zeros of eps(w) between consecutive TO poles (bisection)."
function LN_LO(axis::Symbol)
    TO = [t for (t, _, _) in LN_OSC[axis]]
    f(ν) = real(LN_eps(axis, cm2k(ν); lossless = true))
    edges = vcat(TO, 2000.0)
    map(1:length(TO)) do j
        lo, hi = edges[j] * (1 + 1e-9), edges[j+1] * (1 - 1e-9)
        f(hi) > 0 || return NaN
        for _ in 1:200
            m = (lo + hi) / 2; f(m) < 0 ? (lo = m) : (hi = m)
        end
        (lo + hi) / 2
    end
end
"(n_model, n_Zelmon) at wavelength λ (um) for axis :e or :o."
function ln_index_check(axis, λ)
    BC = axis === :e ? ((2.9804, 0.02047), (0.5981, 0.0666), (8.9543, 416.08)) :
                       ((2.6734, 0.01764), (1.2290, 0.05914), (12.614, 474.6))
    nz = sqrt(1 + sum(B * λ^2 / (λ^2 - C) for (B, C) in BC))
    sqrt(real(LN_eps(axis, 2π / λ))), nz
end
"LiNbO3 medium: cut = :z (optic axis normal) or :x (optic axis in plane at angle φc)."
LN_medium(cut::Symbol = :x; φc = 0.0, phonons = true) =      # imaginary axis: eps(iξ) real for the damped model
    Uniaxial(ξ -> real(LN_eps(:o, im * ξ; phonons)), ξ -> real(LN_eps(:e, im * ξ; phonons)),
             cut === :z ? :normal : :inplane, φc, "LiNbO3-$(cut)cut(phi_c=$(round(φc, digits = 3)))")

# ---------------------------------------------------------------- geometry
struct Side
    layers::Vector{Tuple{Medium,Float64}}     # (medium, thickness um), from the gap outward
    back::Medium
end
Side(m::Medium) = Side(Tuple{Medium,Float64}[], m)
struct Planar
    lower::Side
    upper::Union{Side,Nothing}
    a::Float64                                 # gap width (Inf for a half-space)
end
Planar(lower::Side) = Planar(lower, nothing, Inf)
Planar(lower::Medium, upper::Medium, a) = Planar(Side(lower), Side(upper), a)
Planar(lower::Medium) = Planar(Side(lower))
allmedia(s::Side) = vcat([m for (m, _) in s.layers], [s.back])
isiso(s::Side) = all(isiso, allmedia(s))

# ---------------------------------------------------------------- vacuum basis
@inline cross3(a, b) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
"""Vacuum basis (E+, B+, E-, B-), each 3x2 (columns s, p) at (xi, k, phi)."""
function vacuum_basis(ξ, k, φ)
    ω = im * ξ; κ = sqrt(ξ^2 + k^2); kz = im * κ
    kh = (cos(φ), sin(φ), 0.0); sh = (-sin(φ), cos(φ), 0.0)
    kp = (k * kh[1], k * kh[2], kz); km = (k * kh[1], k * kh[2], -kz)
    out = ntuple(_ -> zeros(ComplexF64, 3, 2), 4)
    for (j, kv) in enumerate((kp, km))
        E = out[2j-1]; B = out[2j]
        c = cross3(kv, sh)
        for i in 1:3
            E[i, 1] = sh[i]; B[i, 1] = c[i] / ω        # s
            B[i, 2] = sh[i]; E[i, 2] = -c[i] / ω       # p
        end
    end
    out
end
"4x4 matrix of psi = (Ex, Ey, Bx, By) columns [up_s up_p dn_s dn_p] of the vacuum basis."
function vacuum_psi(ξ, k, φ)
    Ep, Bp, Em, Bm = vacuum_basis(ξ, k, φ)
    V = zeros(ComplexF64, 4, 4)
    for c in 1:2
        V[:, c] .= (Ep[1, c], Ep[2, c], Bp[1, c], Bp[2, c])
        V[:, 2+c] .= (Em[1, c], Em[2, c], Bm[1, c], Bm[2, c])
    end
    V
end

# ---------------------------------------------------------------- Berreman
"Berreman matrix M (d psi/dz = i M psi, psi = (Ex, Ey, Hx, Hy)) for permittivity tensor ε at frequency ω."
function berreman(ε::AbstractMatrix, ω, kx, ky)
    M = zeros(ComplexF64, 4, 4)
    for c in 1:4
        ψ = zeros(ComplexF64, 4); ψ[c] = 1
        Ex, Ey, Hx, Hy = ψ
        Hz = (kx * Ey - ky * Ex) / ω
        Ez = (-(kx * Hy - ky * Hx) / ω - ε[3, 1] * Ex - ε[3, 2] * Ey) / ε[3, 3]
        Dx = ε[1, 1] * Ex + ε[1, 2] * Ey + ε[1, 3] * Ez
        Dy = ε[2, 1] * Ex + ε[2, 2] * Ey + ε[2, 3] * Ez
        M[:, c] .= (ω * Hy + kx * Ez, ky * Ez - ω * Hx, kx * Hz - ω * Dy, ky * Hz + ω * Dx)
    end
    M
end
"Eigenmodes of a homogeneous medium: (V (4x4, columns up1 up2 dn1 dn2), kz (4)); LAPACK fallback."
function medium_modes_numeric(m::Medium, ξ, kx, ky)
    ω = im * ξ
    F = eigen(berreman(eps_tensor(m, ξ), ω, kx, ky))
    up = findall(q -> imag(q) > 0, F.values); dn = findall(q -> imag(q) < 0, F.values)
    (length(up) == 2 && length(dn) == 2) || error("medium_modes: mode split failed $(F.values)")
    p = vcat(up, dn)
    F.vectors[:, p], F.values[p]
end
@inline function _putmode!(V, col, E, kv, ω)
    H = cross3(kv, E)
    V[1, col] = E[1]; V[2, col] = E[2]; V[3, col] = H[1] / ω; V[4, col] = H[2] / ω
    nothing
end
@inline _up(q) = imag(q) < 0 ? -q : q
"""Closed-form modes for isotropic and uniaxial media (optic axis normal or in-plane).  Ordinary wave
E_o = k x c, extraordinary D_e = k x (k x c), E_e = eps^-1 D_e; isotropic: E = s_hat and k x s_hat.
psi = (Ex, Ey, Hx, Hy), H = k x E / w."""
function medium_modes(m::Medium, ξ, kx, ky)
    (m isa Iso || m isa Uniaxial) || return medium_modes_numeric(m, ξ, kx, ky)
    ω = im * ξ; k2 = kx^2 + ky^2; k = sqrt(k2)
    V = zeros(ComplexF64, 4, 4); q = zeros(ComplexF64, 4)
    if m isa Iso
        e = m.ε(ξ)
        kz = _up(sqrt(complex(e * ω^2 - k2)))
        sh = k > 0 ? (-ky / k, kx / k, 0.0) : (0.0, 1.0, 0.0)
        for (j, sg) in ((0, 1), (2, -1))
            kv = (kx, ky, sg * kz)
            _putmode!(V, j + 1, sh, kv, ω); _putmode!(V, j + 2, cross3(kv, sh), kv, ω)
            q[j+1] = q[j+2] = sg * kz
        end
        return V, q
    end
    eo = m.εo(ξ); ee = m.εe(ξ); Δ = ee - eo
    c = m.axis === :normal ? (0.0, 0.0, 1.0) : (cos(m.φc), sin(m.φc), 0.0)
    kzo = _up(sqrt(complex(eo * ω^2 - k2)))
    kze = m.axis === :normal ? _up(sqrt(complex(eo * ω^2 - eo / ee * k2))) :
                               _up(sqrt(complex(ee * ω^2 - k2 - Δ * (c[1] * kx + c[2] * ky)^2 / eo)))
    for (j, sg) in ((0, 1), (2, -1))
        ko = (kx, ky, sg * kzo); ke = (kx, ky, sg * kze)
        Eo = cross3(ko, c)
        De = cross3(ke, cross3(ke, c))
        cD = c[1] * De[1] + c[2] * De[2] + c[3] * De[3]
        Ee = ntuple(i -> De[i] / eo + (1 / ee - 1 / eo) * c[i] * cD, 3)
        no = sqrt(abs2(Eo[1]) + abs2(Eo[2]) + abs2(Eo[3])); ne = sqrt(abs2(Ee[1]) + abs2(Ee[2]) + abs2(Ee[3]))
        (no < 1e-12 * (abs(kzo) + k) || ne < 1e-14) && return medium_modes_numeric(m, ξ, kx, ky)
        _putmode!(V, j + 1, Eo ./ no, ko, ω); _putmode!(V, j + 2, Ee ./ ne, ke, ω)
        q[j+1] = sg * kzo; q[j+2] = sg * kze
    end
    V, q
end

"""Reflection matrix (2x2, s/p vacuum basis) of a lower side at (xi, k, phi): up-going per down-going
amplitudes at the gap boundary.  General Berreman path."""
function reflection_berreman(side::Side, ξ, k, φ)
    kx = k * cos(φ); ky = k * sin(φ)
    # subspace allowed by the back medium, as 4x2 psi
    b = side.back
    Ψ = if b isa PEC
        ComplexF64[0 0; 0 0; 1 0; 0 1]
    elseif b isa PMC
        ComplexF64[1 0; 0 1; 0 0; 0 0]
    else
        V, _ = medium_modes(b, ξ, kx, ky); V[:, 3:4]
    end
    for j in length(side.layers):-1:1
        m, d = side.layers[j]
        V, q = medium_modes(m, ξ, kx, ky)
        c = V \ Ψ
        ρ = c[1:2, :] / c[3:4, :]                        # bottom of layer
        Eup = Diagonal(cis.(q[1:2] .* d)); Edn = Diagonal(cis.(-q[3:4] .* d))
        ρt = Eup * ρ * Edn                                # top of layer
        Ψ = V * vcat(ρt, Matrix{ComplexF64}(I, 2, 2))
    end
    V0 = vacuum_psi(ξ, k, φ)
    c = V0 \ Ψ
    c[1:2, :] / c[3:4, :]
end

"Isotropic fast path: (r_s, r_p) of a lower side (Fresnel + Airy recursion)."
function reflection_iso(side::Side, ξ, k)
    κ0 = sqrt(ξ^2 + k^2)
    function rif(e1, κ1, m2)        # interface from medium (e1, κ1) into m2
        m2 isa PEC && return (-1.0, 1.0), Inf, 0.0
        m2 isa PMC && return (1.0, -1.0), Inf, 0.0
        e2 = m2.ε(ξ); κ2 = sqrt(e2 * ξ^2 + k^2)
        ((κ1 - κ2) / (κ1 + κ2), (e2 * κ1 - e1 * κ2) / (e2 * κ1 + e1 * κ2)), e2, κ2
    end
    meds = allmedia(side); ds = [d for (_, d) in side.layers]
    # recursion from the back: r_n at the last interface
    eps = Float64[1.0]; κs = Float64[κ0]
    for m in meds[1:end-1]
        e = m.ε(ξ); push!(eps, e); push!(κs, sqrt(e * ξ^2 + k^2))
    end
    n = length(meds)
    (rs, rp), _, _ = rif(eps[n], κs[n], meds[n])
    for j in n-1:-1:1
        (as, ap), _, _ = rif(eps[j], κs[j], meds[j])
        ph = exp(-2κs[j+1] * ds[j])
        rs = (as + rs * ph) / (1 + as * rs * ph); rp = (ap + rp * ph) / (1 + ap * rp * ph)
    end
    rs, rp
end

const SMIR = Diagonal(ComplexF64[1, -1])
"""reflection(side, ξ, k, φ; upper=false) -> 2x2 R.  For the upper side, R2 = S R_lower(mirrored) S with
S = diag(1, -1) (the side's ε tensors must be z-mirror symmetric)."""
function reflection(side::Side, ξ, k, φ; upper::Bool = false, force_berreman::Bool = false)
    R = if isiso(side) && !force_berreman
        rs, rp = reflection_iso(side, ξ, k)
        ComplexF64[rs 0; 0 rp]
    else
        reflection_berreman(side, ξ, k, φ)
    end
    upper ? SMIR * R * SMIR : R
end

# ---------------------------------------------------------------- quadrature
"Gauss-Legendre nodes/weights on [a, b] (Golub-Welsch)."
function gauss(n, a, b)
    β = [i / sqrt(4i^2 - 1) for i in 1:n-1]
    F = eigen(SymTridiagonal(zeros(n), β))
    x = F.values; w = 2 .* F.vectors[1, :] .^ 2
    (b - a) / 2 .* x .+ (a + b) / 2, (b - a) / 2 .* w
end
"exp-sinh nodes/weights for Int_0^inf f(κ) dκ, centred at κ0, step h, |t| <= tmax."
function expsinh(κ0, h, tmax)
    ts = -tmax:h:tmax
    x = [κ0 * exp(π / 2 * sinh(t)) for t in ts]
    w = [h * κ0 * exp(π / 2 * sinh(t)) * π / 2 * cosh(t) for t in ts]
    x, w
end

Base.@kwdef struct Quad
    h::Float64 = 0.05          # exp-sinh step in κ
    tmax::Float64 = 3.6
    nθ::Int = 48               # Gauss-Legendre in θ (ξ = κ cos θ, k = κ sin θ)
    nφ::Int = 1                # trapezoid in φ (1 => rotational average, isotropic sides only)
end

# accumulate the integrand at one (ξ, k, φ) into EE, BB, EB (3x3 complex), scaled by `wt`
@inline function _addpair!(C, Xp, Xm, Yp, Ym, T1, T2, T3, T4, w)
    @inbounds for i in 1:3, j in 1:3
        s = zero(ComplexF64)
        for α in 1:2, β in 1:2
            # C_XY and C_YX^T
            s += Xp[i, α] * (T1[α, β] * Yp[j, β] + T2[α, β] * Ym[j, β]) + Xm[i, α] * (T3[α, β] * Ym[j, β] + T4[α, β] * Yp[j, β])
            s += Yp[j, α] * (T1[α, β] * Xp[i, β] + T2[α, β] * Xm[i, β]) + Ym[j, α] * (T3[α, β] * Xm[i, β] + T4[α, β] * Xp[i, β])
        end
        C[i, j] += w * s / 2
    end
    nothing
end
function accumulate!(EE, BB, EB, geom::Planar, z, ξ, k, φ, wt, R1, R2; z2 = z)
    κ = sqrt(ξ^2 + k^2)
    Ep, Bp, Em, Bm = vacuum_basis(ξ, k, φ)
    ω = im * ξ; kz = im * κ
    w = im * ω^2 / kz * wt
    e1 = exp(-κ * (z + z2))
    if geom.upper === nothing
        T1 = zeros(ComplexF64, 2, 2); T3 = T1; T4 = T1
        T2 = R1 .* e1
    else
        a = geom.a
        ea = exp(-2κ * a); e2 = exp(-κ * ((a - z) + (a - z2)))
        X12 = (R1 * R2) .* ea; X21 = (R2 * R1) .* ea
        N1 = inv(I - X12); N2 = inv(I - X21)
        T1 = N1 * X12; T2 = (N1 * R1) .* e1; T3 = N2 * X21; T4 = (N2 * R2) .* e2
    end
    _addpair!(EE, Ep, Em, Ep, Em, T1, T2, T3, T4, w)
    _addpair!(BB, Bp, Bm, Bp, Bm, T1, T2, T3, T4, w)
    _addpair!(EB, Ep, Em, Bp, Bm, T1, T2, T3, T4, w)
    nothing
end

isotropic(geom::Planar) = isiso(geom.lower) && (geom.upper === nothing || isiso(geom.upper))
rotavg(C) = (C2 = zeros(eltype(C), 3, 3); C2[1, 1] = C2[2, 2] = (C[1, 1] + C[2, 2]) / 2; C2[3, 3] = C[3, 3];
             C2[1, 2] = (C[1, 2] - C[2, 1]) / 2; C2[2, 1] = -C2[1, 2]; C2)

"""
    correlators(geom, z; quad = Quad(), T = 0.0, z2 = z) -> (EE, BB, EB)  (real 3x3, um^-4)

Vacuum-subtracted symmetrised <E_i E_j>, <B_i B_j>, <E_i B_j> at height z in the vacuum region
(z2 != z gives the normal-split two-point function, single side only).  T = temperature in um^-1
(Matsubara sum; the free blackbody part is NOT included here).
"""
struct Node
    ξ::Float64; k::Float64; φ::Float64; w::Float64
    R1::Matrix{ComplexF64}; R2::Matrix{ComplexF64}
end
"""Quadrature nodes with cached reflection matrices for length scale L (κ0 = 1/(2L)); T > 0 -> Matsubara nodes."""
function quad_nodes(geom::Planar, L; quad::Quad = Quad(), T::Float64 = 0.0)
    iso = isotropic(geom)
    nφ = iso ? 1 : max(quad.nφ, 8)
    φs = iso ? [0.0] : [2π * (j - 1) / nφ for j in 1:nφ]
    wφ = iso ? 2π : 2π / nφ
    pts = Tuple{Float64,Float64,Float64,Float64}[]
    if T == 0
        κs, wκ = expsinh(1 / (2L), quad.h, quad.tmax)
        θs, wθ = gauss(quad.nθ, 0.0, π / 2)
        for (κ, a) in zip(κs, wκ), (θ, b) in zip(θs, wθ), φ in φs
            # dξ k dk dφ/(2π)^3 = κ^2 sinθ dκ dθ dφ /(2π)^3
            push!(pts, (κ * cos(θ), κ * sin(θ), φ, a * b * κ^2 * sin(θ) * wφ / (2π)^3))
        end
    else
        ks, wk = expsinh(1 / (2L), quad.h, quad.tmax)
        ξ1 = 2π * T
        for n in 0:ceil(Int, 40 / (2L * ξ1)) + 2
            ξ = n == 0 ? 1e-9 * ξ1 : n * ξ1; fac = n == 0 ? 0.5 : 1.0
            for (k, a) in zip(ks, wk), φ in φs
                # T Σ' ∫ d²k/(2π)²  [replaces ∫dξ/(2π) ∫d²k/(2π)²]
                push!(pts, (ξ, k, φ, fac * T * a * k * wφ / (2π)^2))
            end
        end
    end
    Z = zeros(ComplexF64, 2, 2)
    map(pts) do (ξ, k, φ, w)
        Node(ξ, k, φ, w, reflection(geom.lower, ξ, k, φ),
             geom.upper === nothing ? Z : reflection(geom.upper, ξ, k, φ; upper = true))
    end
end

"""
    correlators(geom, z; quad = Quad(), T = 0.0, z2 = z, nodes = nothing) -> (EE, BB, EB)  (real 3x3, um^-4)

Vacuum-subtracted symmetrised <E_i E_j>, <B_i B_j>, <E_i B_j> at height z in the vacuum region
(z2 != z gives the normal-split two-point function).  T = temperature in um^-1 (Matsubara sum; the free
blackbody part is NOT included here).  `nodes` = precomputed `quad_nodes` (reused across z).
"""
function correlators(geom::Planar, z; quad::Quad = Quad(), T::Float64 = 0.0, z2 = z, nodes = nothing)
    L = geom.upper === nothing ? (z + z2) / 2 : min((z + z2) / 2, geom.a - (z + z2) / 2, geom.a)
    nodes === nothing && (nodes = quad_nodes(geom, L; quad, T))
    EE = zeros(ComplexF64, 3, 3); BB = zeros(ComplexF64, 3, 3); EB = zeros(ComplexF64, 3, 3)
    for n in nodes
        accumulate!(EE, BB, EB, geom, z, n.ξ, n.k, n.φ, n.w, n.R1, n.R2; z2)
    end
    if isotropic(geom)
        EE = rotavg(EE); BB = rotavg(BB); EB = rotavg(EB)
    end
    real.(EE), real.(BB), real.(EB)
end

"""stress_tensor(EE, BB, EB) -> 4x4 T^{μν} (um^-4); index 1 = t, 2..4 = x, y, z."""
function stress_tensor(EE, BB, EB)
    T = zeros(4, 4)
    ρ = (tr(EE) + tr(BB)) / 2
    T[1, 1] = ρ
    S = (EB[2, 3] - EB[3, 2], EB[3, 1] - EB[1, 3], EB[1, 2] - EB[2, 1])
    for i in 1:3
        T[1, i+1] = T[i+1, 1] = S[i]
        for j in 1:3
            T[i+1, j+1] = (i == j ? ρ : 0.0) - EE[i, j] - BB[i, j]
        end
    end
    T
end
"Free blackbody stress tensor at temperature T (um^-1)."
blackbody(T) = (π^2 * T^4 / 45) .* Diagonal([3.0, 1, 1, 1])

# ---------------------------------------------------------------- Lifshitz pressure / energy / torque
"""Lifshitz pressure (Tzz in the gap, um^-4, negative = attractive) from the round-trip formula
P = -Int dξ d²k/(2π)^3 2κ tr[(I - M)^-1 M],  M = R1 R2 e^{-2κa}."""
function casimir_pressure(geom::Planar; quad::Quad = Quad(), T::Float64 = 0.0)
    a = geom.a
    iso = isotropic(geom)
    nφ = iso ? 1 : max(quad.nφ, 8)
    φs = iso ? [0.0] : [2π * (j - 1) / nφ for j in 1:nφ]; wφ = iso ? 2π : 2π / nφ
    f(ξ, k, φ) = (κ = sqrt(ξ^2 + k^2);
                  M = reflection(geom.lower, ξ, k, φ) * reflection(geom.upper, ξ, k, φ; upper = true) .* exp(-2κ * a);
                  -2κ * real(tr((I - M) \ M)))
    s = 0.0
    if T == 0
        κs, wκ = expsinh(1 / (2a), quad.h, quad.tmax); θs, wθ = gauss(quad.nθ, 0.0, π / 2)
        for (κ, x) in zip(κs, wκ), (θ, y) in zip(θs, wθ), φ in φs
            s += x * y * κ^2 * sin(θ) * wφ / (2π)^3 * f(κ * cos(θ), κ * sin(θ), φ)
        end
    else
        ks, wk = expsinh(1 / (2a), quad.h, quad.tmax); ξ1 = 2π * T
        for n in 0:ceil(Int, 40 / (2a * ξ1)) + 2
            ξ = n == 0 ? 1e-9 * ξ1 : n * ξ1; fac = n == 0 ? 0.5 : 1.0
            for (k, x) in zip(ks, wk), φ in φs
                s += fac * T * x * k * wφ / (2π)^2 * f(ξ, k, φ)
            end
        end
    end
    s
end
"Lifshitz interaction energy per area (um^-3) E = Int dξ d²k/(2π)^3 ln det(I - R1 R2 e^{-2κa})."
function lifshitz_energy(geom::Planar; quad::Quad = Quad(nφ = 32))
    a = geom.a
    nφ = max(quad.nφ, 8); φs = [2π * (j - 1) / nφ for j in 1:nφ]; wφ = 2π / nφ
    κs, wκ = expsinh(1 / (2a), quad.h, quad.tmax); θs, wθ = gauss(quad.nθ, 0.0, π / 2)
    s = 0.0
    for (κ, x) in zip(κs, wκ), (θ, y) in zip(θs, wθ), φ in φs
        ξ = κ * cos(θ); k = κ * sin(θ)
        M = reflection(geom.lower, ξ, k, φ) * reflection(geom.upper, ξ, k, φ; upper = true) .* exp(-2κ * a)
        s += x * y * κ^2 * sin(θ) * wφ / (2π)^3 * real(log(det(I - M)))
    end
    s
end
"""Casimir torque per area (um^-3, i.e. hbar c / um^3 per unit area) between plates whose upper side is
built by `mk(θ)`: τ = -dE/dθ by a central difference of step dθ."""
function casimir_torque(lower::Side, mk::Function, a, θ; dθ = 1e-3, quad::Quad = Quad(nφ = 32))
    Ep = lifshitz_energy(Planar(lower, mk(θ + dθ), a); quad)
    Em = lifshitz_energy(Planar(lower, mk(θ - dθ), a); quad)
    -(Ep - Em) / (2dθ)
end

# ---------------------------------------------------------------- invariants / audit gate
"""
    vacuum_invariants(geom, z; quad, T = 0, dz = nothing, tol = 1e-6) -> NamedTuple

ρ, P (= Tzz), P1 (= Txx), P2 (= Tyy), T0i, trace, dPdz (finite difference over ±dz), the tangential
null projections T(k,k) for k = (1, ±x̂) and (1, ±ŷ), and flags:
  :nec_tangential  min T(k,k) >= -tol*scale     (claimed T(k,k) >= 0)
  :three_rho_P     3ρ - P >= -tol*scale
  :dPdz            |dP/dz| * dz <= tol*scale
  :rho_nonneg      ρ >= -tol*scale             (relevant for an isolated half-space)
  :T0i             |T0i| <= tol*scale
scale = max |T_μν|.  Units um^-4 (× HBARC_J_UM4 for J/m^3).
"""
function vacuum_invariants(geom::Planar, z; quad::Quad = Quad(), T::Float64 = 0.0, dz = nothing, tol = 1e-6,
                           blackbody_part::Bool = false)
    dz === nothing && (dz = geom.upper === nothing ? 0.05z : 0.05 * min(z, geom.a - z))
    L = geom.upper === nothing ? z : min(z, geom.a - z)
    nodes = quad_nodes(geom, L; quad, T)
    Tm = stress_tensor(correlators(geom, z; nodes)...)
    blackbody_part && T > 0 && (Tm .+= blackbody(T))
    ρ = Tm[1, 1]; P1 = Tm[2, 2]; P2 = Tm[3, 3]; P = Tm[4, 4]
    trace = -ρ + P1 + P2 + P
    Pp = stress_tensor(correlators(geom, z + dz; nodes)...)[4, 4]
    Pm = stress_tensor(correlators(geom, z - dz; nodes)...)[4, 4]
    dPdz = (Pp - Pm) / (2dz)
    # T(k,k) = T^{00} - 2 T^{0i} k_i + T^{ii} for k = (1, ±e_i)
    nulls = (ρ + P1 - 2Tm[1, 2], ρ + P1 + 2Tm[1, 2], ρ + P2 - 2Tm[1, 3], ρ + P2 + 2Tm[1, 3])
    scale = maximum(abs, Tm)
    flags = (nec_tangential = minimum(nulls) >= -tol * scale, three_rho_P = 3ρ - P >= -tol * scale,
             dPdz = abs(dPdz) * dz <= tol * scale, rho_nonneg = ρ >= -tol * scale,
             T0i = maximum(abs, Tm[1, 2:4]) <= tol * scale)
    (ρ = ρ, P = P, P1 = P1, P2 = P2, T0i = Tm[1, 2:4], trace = trace, dPdz = dPdz, Tkk = nulls,
     three_rho_minus_P = 3ρ - P, Tmunu = Tm, scale = scale, flags = flags)
end

"""
    qei_check(Tm, η, L; g = :cos4) -> (lhs, bound, ratio)

Worldline QEI for the EM field along u = (cosh η, sinh η, 0, 0) (tangential boost along x) at fixed z, with
a sampling function g of proper-time support L:  lhs = Int g² T(u,u) dτ,  bound = -(1/(8π²)) Int |g''|² dτ.
The QEI is guaranteed (Fewster-Pfenning type, Minkowski reference state) only when the double cone over
the sampled segment lies in the vacuum region: L <= 2 * (distance to the nearest boundary).
`ratio` = lhs / |bound| (>= -1 means satisfied).
"""
function qei_check(Tm::AbstractMatrix, η, L; n = 4000)
    u = (cosh(η), sinh(η), 0.0, 0.0)
    # T(u,u) = T_{μν} u^μ u^ν with T_{00} = T^{00}, T_{0i} = -T^{0i}, T_{ij} = T^{ij} (signature -+++)
    Tuu = Tm[1, 1] * u[1]^2 - 2 * Tm[1, 2] * u[1] * u[2] + Tm[2, 2] * u[2]^2
    τ, w = gauss(n, -L / 2, L / 2)
    g = cos.(π .* τ ./ L) .^ 4
    # g'' of cos^4(π τ / L)
    s = π / L
    g2 = s^2 .* (12 .* cos.(s .* τ) .^ 2 .* sin.(s .* τ) .^ 2 .- 4 .* cos.(s .* τ) .^ 4)
    lhs = Tuu * sum(w .* g .^ 2)
    bound = -sum(w .* g2 .^ 2) / (8π^2)
    (lhs = lhs, bound = bound, ratio = lhs / abs(bound), Tuu = Tuu)
end

"""Scattered (smooth) part of the normal-split two-point function <E(z)·E(z2)> for a single side, and the
free (Hadamard-singular) part, <E_i E_j>_free = (δ_ij - 2 n_i n_j)/(π² Δ^4) for a spatial split Δ along n,
whose trace is 1/(π² Δ^4)."""
function scattered_two_point(geom::Planar, z, z2; quad::Quad = Quad())
    EE, BB, _ = correlators(geom, z; quad, z2)
    tr(EE), tr(BB), 1 / (π^2 * abs(z - z2)^4)
end

end # module
