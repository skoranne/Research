# VacuumCell: periodic (RCWA) unit-cell vacuum correlators, explicit Hadamard point splitting, general
# (biaxial / rotated) permittivity tensors, material-fit diagnostics (passivity, Kramers-Kronig) and the
# TGTG log-det Casimir energy with an analytic pressure.
# Add-on file (not part of the MetaFD module):  include(".../src/vacuumcell.jl"); const VC = VacuumCell
# (exports nothing on purpose: names such as PEC, Uniaxial, Quad, stress_tensor, casimir_pressure clash with
#  VacuumQED / SPDC.  Always use qualified names VC.xxx.)
#
# PROVENANCE.  Ported from the HADAMARD session's clean-room `Casimir` module, DMRG repository,
# branch `hadamard-lifshitz`, commit 9b3bdbe (files src/casimir/{quadrature,materials,structure,optics,
# stress,hadamard,diagnostics}.jl).  The DMRG module itself is NOT imported; the code is copied and adapted:
#   * units changed to MetaFD/VacuumQED conventions: lengths in um, imaginary frequency xi in um^-1
#     (= xi_SI / c), hbar = c = 1, Heaviside-Lorentz; energy densities / stresses in um^-4, multiply by
#     HBARC_J_UM4 (= VacuumQED.HBARC_J_UM4) for J/m^3 = Pa; energies per area in um^-3 (x HBARC_J_UM4*1e-6 J/m^2).
#     The Cavity has no length unit field (Casimir's `L`); every ε model is evaluated directly at xi in um^-1.
#   * scalar models added: Pole2Model (MetaFD materials.jl Material: eps_inf + Pole2 + Debye, same
#     normalised frequency w = 2 pi / lambda[um]) and FactorizedTOLO (VacuumQED's LiNbO3 UV-Sellmeier x TO/LO
#     product), each with real-axis eps(w), causality / passivity checks and KK support.
#   * check_material: lossless pole models are checked through their partial-fraction oscillator strengths
#     (a lossless model is passive iff every strength is >= 0; KK then holds analytically).
#   * from the stratified solver only what VacuumQED lacks is kept: VacuumQED stays the planar engine.
#
# Physics (unchanged from the source):  dpsi/dz = i M psi, psi = (Ex, Ey, Hx, Hy) over N diffraction orders
# (4N x 4N Berreman / RCWA matrix, Laurent rule, Li's inverse rule for the epsilon_xx block of 1D gratings);
# stable reflection recursion from the substrate to the gap; dipole-source jumps give the scattered (Hadamard-
# subtracted) responses chi_EE, chi_BB, chi_EB at coincidence, cell-averaged (sum over the diagonal orders);
# <X_i Y_j> = (1/pi) Int_0^inf dxi chi^{XY}_ij(i xi).  The Bloch integral over the Brillouin zone is turned into an
# integral over all of (xi, kx, ky) space with a C^inf partition of unity w(k): sum_n w(k + n G) = 1.
module VacuumCell
using LinearAlgebra, Printf

const HBARC_J_UM4 = 1.054571817e-34 * 299_792_458.0 / 1e-24   # J/m^3 per um^-4 (same as VacuumQED)
const HBARC_EV_UM = 0.19732698041
ev2k(E) = E / HBARC_EV_UM                 # photon energy (eV) -> um^-1
rads2k(w) = w / 299_792_458.0 * 1e-6      # angular frequency (rad/s) -> um^-1
cm2k(nu) = 2π * nu * 1e-4                 # wavenumber (cm^-1) -> angular um^-1

# ================================================================ quadrature (source: quadrature.jl)
function gauss_legendre(n::Integer, a::Real = -1.0, b::Real = 1.0)
    n == 1 && return [0.5 * (a + b)], [float(b - a)]
    β = [k / sqrt(4k^2 - 1) for k in 1:n-1]
    F = eigen(SymTridiagonal(zeros(n), β))
    m, h = 0.5 * (a + b), 0.5 * (b - a)
    m .+ h .* F.values, h .* (2 .* F.vectors[1, :] .^ 2)
end
"Log-uniform trapezoid on r in [rlo, rhi] (r = e^s, step h in s)."
function log_trapezoid(rlo::Real, rhi::Real, h::Real)
    slo, shi = log(rlo), log(rhi)
    n = max(2, ceil(Int, (shi - slo) / h) + 1)
    s = range(slo, shi; length = n); hs = step(s)
    r = exp.(collect(s)); w = hs .* r
    w[1] *= 0.5; w[end] *= 0.5
    r, w
end
periodic_midpoint(n::Integer, a::Real, b::Real) = (h = (b - a) / n; ([a + (j - 0.5) * h for j in 1:n], fill(h, n)))

const _GK_X = [0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
               0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
               0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
               0.207784955007898467600689403773245, 0.0]
const _GK_WK = [0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
                0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
                0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
                0.204432940075298892414161999234649, 0.209482141084727828012999174891714]
const _GK_WG = [0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
                0.381830050505118944950369775488975, 0.417959183673469387755102040816327]
function _gk15(f, a, b)
    c, h = 0.5 * (a + b), 0.5 * (b - a)
    fc = f(c); K = _GK_WK[8] * fc; G = _GK_WG[4] * fc
    for j in 1:7
        x = h * _GK_X[j]; f1, f2 = f(c - x), f(c + x)
        K += _GK_WK[j] * (f1 + f2)
        iseven(j) && (G += _GK_WG[j÷2] * (f1 + f2))
    end
    K * h, abs((K - G) * h)
end
function adaptive_gk(f, a::Real, b::Real; rtol = 1e-10, atol = 0.0, maxeval = 200_000)
    segs = [(float(a), float(b), _gk15(f, a, b)...)]
    nev = 15
    while true
        I = sum(s[3] for s in segs); E = sum(s[4] for s in segs)
        (E <= max(atol, rtol * abs(I)) || nev >= maxeval) && return I, E
        k = argmax([s[4] for s in segs]); (lo, hi, _, _) = segs[k]; m = 0.5 * (lo + hi)
        deleteat!(segs, k)
        push!(segs, (lo, m, _gk15(f, lo, m)...), (m, hi, _gk15(f, m, hi)...))
        nev += 30
    end
end

# ================================================================ scalar dielectric models (source: materials.jl)
# eps_scalar(m, ξ)       ε(iξ), ξ in um^-1           eps_scalar_real(m, ω)  ε(ω), ω in um^-1 (= 2π/λ[um])
abstract type ScalarModel end
"""Drude-Lorentz: ε(ω) = ε∞ − ωp²/(ω(ω+iγp)) + Σ f ω0²/(ω0² − ω² − iγω); all frequencies in um^-1 (use ev2k)."""
struct DrudeLorentz <: ScalarModel
    εinf::Float64; ωp::Float64; γp::Float64
    f::Vector{Float64}; ω0::Vector{Float64}; γ::Vector{Float64}
end
DrudeLorentz(; εinf = 1.0, ωp = 0.0, γp = 0.0, f = Float64[], ω0 = Float64[], γ = zeros(length(f))) =
    DrudeLorentz(εinf, ωp, γp, collect(float.(f)), collect(float.(ω0)), collect(float.(γ)))
function eps_scalar(m::DrudeLorentz, ξ::Real)
    e = m.εinf
    m.ωp != 0 && (e += m.ωp^2 / (ξ * (ξ + m.γp)))
    for j in eachindex(m.f); e += m.f[j] * m.ω0[j]^2 / (m.ω0[j]^2 + ξ^2 + m.γ[j] * ξ); end
    e
end
function eps_scalar_real(m::DrudeLorentz, ω::Real)
    e = complex(m.εinf)
    m.ωp != 0 && (e -= m.ωp^2 / (ω * (ω + im * m.γp)))
    for j in eachindex(m.f); e += m.f[j] * m.ω0[j]^2 / (m.ω0[j]^2 - ω^2 - im * m.γ[j] * ω); end
    e
end
"Sellmeier n²(λ) = A + Σ B λ²/(λ² − C) (λ, √C in um): lossless Lorentz poles at ω_j = 2π/√C_j (um^-1)."
struct Sellmeier <: ScalarModel
    A::Float64; B::Vector{Float64}; C::Vector{Float64}
end
Sellmeier(B, C; A = 1.0) = Sellmeier(A, collect(float.(B)), collect(float.(C)))
sellmeier_ω(C) = 2π / sqrt(C)
eps_scalar(m::Sellmeier, ξ::Real) = m.A + sum((m.B[j] * sellmeier_ω(m.C[j])^2 / (sellmeier_ω(m.C[j])^2 + ξ^2) for j in eachindex(m.B)); init = 0.0)
eps_scalar_real(m::Sellmeier, ω::Real) = complex(m.A + sum((m.B[j] * sellmeier_ω(m.C[j])^2 / (sellmeier_ω(m.C[j])^2 - ω^2) for j in eachindex(m.B)); init = 0.0))
"Frequency-independent ε (tests only)."
struct ConstantEps <: ScalarModel
    ε::Float64
end
eps_scalar(m::ConstantEps, ξ::Real) = m.ε
eps_scalar_real(m::ConstantEps, ω::Real) = complex(m.ε)
"User ε(iξ) (ξ in um^-1) with optional real-axis ε(ω) for diagnostics (no pole information: numerical checks only)."
struct ScalarFunction <: ScalarModel
    f::Function
    real::Union{Function,Nothing}
end
ScalarFunction(f) = ScalarFunction(f, nothing)
eps_scalar(m::ScalarFunction, ξ::Real) = m.f(ξ)
eps_scalar_real(m::ScalarFunction, ω::Real) = m.real === nothing ? error("no real-axis model supplied") : complex(m.real(ω))
"""MetaFD `materials.jl` Material (fields eps_inf, poles::Vector{Pole2}(a0,a1,b0,b1), debye::Vector{Debye}(de,τ)),
normalised angular frequency ω = 2π/λ[um] = um^-1 (same units as ξ here).  χ(ω) = (a0 − iω a1)/(b0 − iω b1 − ω²)."""
struct Pole2Model <: ScalarModel
    εinf::Float64
    poles::Vector{NTuple{4,Float64}}
    debye::Vector{NTuple{2,Float64}}
    name::String
end
"Wrap a MetaFD.Material (duck-typed: eps_inf, poles[].a0/a1/b0/b1, debye[].de/τ)."
Pole2Model(m) = Pole2Model(m.eps_inf, [(p.a0, p.a1, p.b0, p.b1) for p in m.poles], [(d.de, d.τ) for d in m.debye], m.name)
eps_scalar(m::Pole2Model, ξ::Real) = real(eps_scalar_real(m, im * ξ))
eps_scalar_real(m::Pole2Model, ω::Number) = m.εinf + sum(((a0 - im * ω * a1) / (b0 - im * ω * b1 - ω^2) for (a0, a1, b0, b1) in m.poles); init = 0.0im) +
                                            sum((de / (1 - im * ω * τ) for (de, τ) in m.debye); init = 0.0im)
"""VacuumQED LiNbO3 form: ε(ω) = [1 + Σ B (2π)²/C /((2π)²/C − ω²)] Π (LO² − ω²)/(TO² − ω²) (TO/LO in cm^-1)."""
struct FactorizedTOLO <: ScalarModel
    B::Vector{Float64}; C::Vector{Float64}
    TO::Vector{Float64}; LO::Vector{Float64}
end
function _fac(m::FactorizedTOLO, ω::Number)
    e = 1 + sum((B * (2π)^2 / C / ((2π)^2 / C - ω^2) for (B, C) in zip(m.B, m.C)); init = 0.0)
    for (t, l) in zip(m.TO, m.LO); e *= (cm2k(l)^2 - ω^2) / (cm2k(t)^2 - ω^2); end
    e
end
eps_scalar(m::FactorizedTOLO, ξ::Real) = real(_fac(m, im * ξ))
eps_scalar_real(m::FactorizedTOLO, ω::Real) = complex(_fac(m, ω))

# ================================================================ tensor materials
abstract type Material end
struct Isotropic <: Material
    m::ScalarModel
end
"General anisotropic medium: principal models (a, b, c) along the columns of rotation Q (lab ε = Q diag Qᵀ)."
struct Anisotropic <: Material
    principal::NTuple{3,ScalarModel}
    Q::Matrix{Float64}
end
"Uniaxial crystal with optic axis along `axis` (lab frame)."
function Uniaxial(ord::ScalarModel, ext::ScalarModel, axis::AbstractVector)
    c = collect(float.(axis)) / norm(axis)
    t = abs(c[3]) < 0.9 ? [0.0, 0, 1] : [1.0, 0, 0]
    a = normalize(cross(t, c)); b = cross(c, a)
    Anisotropic((ord, ord, ext), hcat(a, b, c))
end
"Biaxial (general orthorhombic-or-lower) medium: principal models along the columns of Q (default lab axes)."
Biaxial(mx::ScalarModel, my::ScalarModel, mz::ScalarModel, Q = Matrix(1.0I, 3, 3)) = Anisotropic((mx, my, mz), Matrix{Float64}(Q))
struct PEC <: Material end
struct Vacuum <: Material end
Rz(θ) = [cos(θ) -sin(θ) 0; sin(θ) cos(θ) 0; 0 0 1]
Ry(θ) = [cos(θ) 0 sin(θ); 0 1 0; -sin(θ) 0 cos(θ)]
rotate_z(m::Anisotropic, θ) = Anisotropic(m.principal, Rz(θ) * m.Q)
rotate_z(m::Material, θ) = m
"Rotate rigidly about lab ŷ (tilts an optic axis out of the plane: produces ε_xz ≠ 0)."
rotate_y(m::Anisotropic, θ) = Anisotropic(m.principal, Ry(θ) * m.Q)
epsilon(m::Isotropic, ξ) = eps_scalar(m.m, ξ) * Matrix(1.0I, 3, 3)
epsilon(m::Vacuum, ξ) = Matrix(1.0I, 3, 3)
epsilon(m::Anisotropic, ξ) = m.Q * Diagonal([eps_scalar(p, ξ) for p in m.principal]) * m.Q'
epsilon_real(m::Isotropic, ω) = eps_scalar_real(m.m, ω) * Matrix{ComplexF64}(I, 3, 3)
epsilon_real(m::Vacuum, ω) = Matrix{ComplexF64}(I, 3, 3)
epsilon_real(m::Anisotropic, ω) = m.Q * Diagonal([eps_scalar_real(p, ω) for p in m.principal]) * m.Q'
isinplane_isotropic(m::Isotropic) = true
isinplane_isotropic(::Union{PEC,Vacuum}) = true
function isinplane_isotropic(m::Anisotropic)
    e = epsilon(m, 3.0)
    abs(e[1, 1] - e[2, 2]) + abs(e[1, 2]) + abs(e[1, 3]) + abs(e[2, 3]) < 1e-12 * abs(e[1, 1])
end

# ---------------- library (same literature fits as the source; frequencies converted to um^-1)
gold_drude() = Isotropic(DrudeLorentz(ωp = ev2k(9.0), γp = ev2k(0.035)))
gold_plasma() = Isotropic(DrudeLorentz(ωp = ev2k(9.0)))
"Si single oscillator ε(iξ) = 1 + 10.87/(1 + ξ²/ω0²), ω0 = 6.6e15 rad/s (source value; VacuumQED uses 4.34 eV)."
silicon() = Isotropic(DrudeLorentz(f = [10.87], ω0 = [rads2k(6.6e15)], γ = [0.0]))
silica_model() = Sellmeier([0.6961663, 0.4079426, 0.8974794], [0.0684043^2, 0.1162414^2, 9.896161^2])
silica() = Isotropic(silica_model())
"Congruent LiNbO3, Zelmon (1997) 3-term Sellmeier (incl. the effective-IR term), ordinary / extraordinary."
linbo3_o() = Sellmeier([2.6734, 1.2290, 12.614], [0.01764, 0.05914, 474.60])
linbo3_e() = Sellmeier([2.9804, 0.5981, 8.9543], [0.02047, 0.0666, 416.08])
linbo3(axis = [1.0, 0, 0]) = Uniaxial(linbo3_o(), linbo3_e(), axis)

# ================================================================ geometry (source: structure.jl)
struct Lattice
    Λx::Float64; Λy::Float64; nx::Int; ny::Int
end
Lattice() = Lattice(Inf, Inf, 0, 0)
Lattice1D(Λx, nx) = Lattice(Λx, Inf, nx, 0)
Lattice2D(Λx, Λy, nx, ny) = Lattice(Λx, Λy, nx, ny)
isplanar(l::Lattice) = isinf(l.Λx) && isinf(l.Λy)
function orders(l::Lattice)
    mx = isinf(l.Λx) ? (0:0) : (-l.nx:l.nx); my = isinf(l.Λy) ? (0:0) : (-l.ny:l.ny)
    [(i, j) for j in my for i in mx]
end
function reciprocal(l::Lattice)
    os = orders(l)
    [isinf(l.Λx) ? 0.0 : 2π * o[1] / l.Λx for o in os], [isinf(l.Λy) ? 0.0 : 2π * o[2] / l.Λy for o in os], os
end
abstract type Shape end
"Interval [x0, x0+w) along x (1D gratings), um."
struct Strip <: Shape
    x0::Float64; w::Float64
end
"Axis-aligned rectangle centred at (cx, cy), widths (wx, wy), um."
struct Rect <: Shape
    cx::Float64; cy::Float64; wx::Float64; wy::Float64
end
struct Disk <: Shape
    cx::Float64; cy::Float64; R::Float64
end
inside(s::Strip, x, y, Λx, Λy) = mod(x - s.x0, Λx) < s.w
function inside(s::Rect, x, y, Λx, Λy)
    dx = mod(x - s.cx + Λx / 2, Λx) - Λx / 2
    dy = isinf(Λy) ? 0.0 : mod(y - s.cy + Λy / 2, Λy) - Λy / 2
    abs(dx) <= s.wx / 2 && abs(dy) <= s.wy / 2
end
function inside(s::Disk, x, y, Λx, Λy)
    dx = mod(x - s.cx + Λx / 2, Λx) - Λx / 2; dy = mod(y - s.cy + Λy / 2, Λy) - Λy / 2
    dx^2 + dy^2 <= s.R^2
end
"Laterally patterned layer: background with regions painted in order (later wins), indicator Fourier data on `grid` points."
struct Patterned
    background::Material
    regions::Vector{Pair{Shape,Material}}
    grid::Int
end
Patterned(bg::Material, regions::Vector; grid = 512) = Patterned(bg, Vector{Pair{Shape,Material}}(regions), grid)
const Medium = Union{Material,Patterned}
struct Layer
    medium::Medium
    d::Float64                      # um
end
"Half-space structure, layers listed from the gap outward, terminated by `substrate`."
struct Stack
    layers::Vector{Layer}
    substrate::Material
end
Stack(sub::Material) = Stack(Layer[], sub)
Stack(layers::Vector, sub::Material) = Stack(Vector{Layer}(layers), sub)
isvacuum(s::Stack) = isempty(s.layers) && s.substrate isa Vacuum
"Vacuum gap 0 < z < a (um) between `lower` (z < 0) and `upper` (z > a)."
struct Cavity
    lower::Stack; upper::Stack
    a::Float64
    lattice::Lattice
end
Cavity(lower::Stack, upper::Stack, a; lattice = Lattice()) = Cavity(lower, upper, float(a), lattice)
"Single structure below a semi-infinite vacuum."
Interface(lower::Stack; lattice = Lattice()) = Cavity(lower, Stack(Vacuum()), Inf, lattice)

function indicator_coeffs(p::Patterned, lat::Lattice)
    Λx, Λy = lat.Λx, lat.Λy
    nxg = isinf(Λx) ? 1 : p.grid; nyg = isinf(Λy) ? 1 : p.grid
    xs = isinf(Λx) ? [0.0] : [(i - 0.5) * Λx / nxg for i in 1:nxg]
    ys = isinf(Λy) ? [0.0] : [(j - 0.5) * Λy / nyg for j in 1:nyg]
    nreg = length(p.regions)
    lab = zeros(Int, nxg, nyg)
    for j in 1:nyg, i in 1:nxg, k in 1:nreg
        inside(p.regions[k].first, xs[i], ys[j], Λx, Λy) && (lab[i, j] = k)
    end
    dmx = isinf(Λx) ? (0:0) : (-2lat.nx:2lat.nx); dmy = isinf(Λy) ? (0:0) : (-2lat.ny:2lat.ny)
    C = Dict{Tuple{Int,Int},Vector{ComplexF64}}()
    for qx in dmx, qy in dmy
        v = zeros(ComplexF64, nreg + 1)
        for j in 1:nyg, i in 1:nxg
            v[lab[i, j]+1] += cis(-(isinf(Λx) ? 0.0 : 2π * qx * xs[i] / Λx) - (isinf(Λy) ? 0.0 : 2π * qy * ys[j] / Λy))
        end
        C[(qx, qy)] = v ./ (nxg * nyg)
    end
    C
end
function eps_blocks(med::Material, lat::Lattice, ξ, N, cache)
    e = epsilon(med, ξ)
    [Matrix{ComplexF64}(e[i, j] * I, N, N) for i in 1:3, j in 1:3], Matrix{ComplexF64}((1 / e[3, 3]) * I, N, N)
end
"Permittivity blocks of a patterned layer (Laurent; Li's inverse rule for εxx of 1D-x gratings)."
function eps_blocks(med::Patterned, lat::Lattice, ξ, N, cache)
    C = get!(() -> indicator_coeffs(med, lat), cache, med)
    mats = [med.background; [r.second for r in med.regions]]
    es = [epsilon(m, ξ) for m in mats]
    os = orders(lat)
    E = [zeros(ComplexF64, N, N) for i in 1:3, j in 1:3]
    oneD = !isinf(lat.Λx) && isinf(lat.Λy)
    Ainv = zeros(ComplexF64, N, N)
    for b in 1:N, a in 1:N
        v = C[(os[a][1] - os[b][1], os[a][2] - os[b][2])]
        for i in 1:3, j in 1:3
            E[i, j][a, b] = sum(v[r] * es[r][i, j] for r in eachindex(es))
        end
        oneD && (Ainv[a, b] = sum(v[r] / es[r][1, 1] for r in eachindex(es)))
    end
    oneD && (E[1, 1] = inv(Ainv))
    E, inv(E[3, 3])
end

# ================================================================ optics (source: optics.jl)
function berreman(E, Ezzinv, Kx::Vector{Float64}, Ky::Vector{Float64}, ω::ComplexF64)
    N = length(Kx)
    DX, DY = Diagonal(Kx), Diagonal(Ky)
    Z = zeros(ComplexF64, N, N); Id = Matrix{ComplexF64}(I, N, N)
    HzM = hcat(-DY / ω, DX / ω, Z, Z)
    EzM = Ezzinv * hcat(-E[3, 1], -E[3, 2], DY / ω, -DX / ω)
    ExM = hcat(Id, Z, Z, Z); EyM = hcat(Z, Id, Z, Z); HxM = hcat(Z, Z, Id, Z); HyM = hcat(Z, Z, Z, Id)
    vcat(ω * HyM + DX * EzM, DY * EzM - ω * HxM,
         DX * HzM - ω * (E[2, 1] * ExM + E[2, 2] * EyM + E[2, 3] * EzM),
         DY * HzM + ω * (E[1, 1] * ExM + E[1, 2] * EyM + E[1, 3] * EzM))
end
function layer_modes(M)
    F = eigen(M)
    up = findall(imag.(F.values) .> 0); dn = findall(imag.(F.values) .<= 0)
    n2 = size(M, 1) ÷ 2
    (length(up) == n2 && length(dn) == n2) ||
        error("mode split failed: $(length(up)) up / $(length(dn)) down (non-passive medium at imaginary frequency?)")
    F.vectors[:, vcat(up, dn)], F.values[up], F.values[dn]
end
function vacuum_basis(Kx, Ky, ω::ComplexF64)
    N = length(Kx); ξ = imag(ω)
    U = zeros(ComplexF64, 4N, 2N); D = zeros(ComplexF64, 4N, 2N); κ2 = zeros(2N)
    for n in 1:N
        kx, ky = Kx[n], Ky[n]; k = hypot(kx, ky); κ = sqrt(k^2 + ξ^2)
        κ2[2n-1] = κ2[2n] = κ
        hx, hy = k > 1e-14 * max(κ, 1e-300) ? (kx / k, ky / k) : (1.0, 0.0)
        for (B, kz) in ((U, im * κ), (D, -im * κ))
            Ex, Ey, Ez = -hy, hx, 0.0
            Hx, Hy = (ky * Ez - kz * Ey) / ω, (kz * Ex - kx * Ez) / ω
            v = ComplexF64[Ex, Ey, Hx, Hy]; v ./= norm(v)
            B[[n, N + n, 2N + n, 3N + n], 2n-1] = v
            Hx, Hy, Hz = -hy, hx, 0.0
            Ex, Ey = -(ky * Hz - kz * Hy) / ω, -(kz * Hx - kx * Hz) / ω
            v = ComplexF64[Ex, Ey, Hx, Hy]; v ./= norm(v)
            B[[n, N + n, 2N + n, 3N + n], 2n] = v
        end
    end
    U, D, κ2
end
function medium_modes(med::Patterned, lat, Kx, Ky, ω, ξphys, cache)
    E, Ezi = eps_blocks(med, lat, ξphys, length(Kx), cache)
    layer_modes(berreman(E, Ezi, Kx, Ky, ω))
end
function medium_modes(med::Material, lat, Kx, Ky, ω, ξphys, cache)
    N = length(Kx); e = epsilon(med, ξphys)
    E1 = [fill(complex(e[i, j]), 1, 1) for i in 1:3, j in 1:3]; Ezi = fill(complex(1 / e[3, 3]), 1, 1)
    V = zeros(ComplexF64, 4N, 4N); λu = zeros(ComplexF64, 2N); λd = zeros(ComplexF64, 2N)
    for n in 1:N
        v, lu, ld = layer_modes(berreman(E1, Ezi, [Kx[n]], [Ky[n]], ω))
        V[[n, N + n, 2N + n, 3N + n], [2n - 1, 2n, 2N + 2n - 1, 2N + 2n]] = v
        λu[2n-1:2n] = lu; λd[2n-1:2n] = ld
    end
    V, λu, λd
end
function substrate_subspace(sub::Material, lat, Kx, Ky, ω, ξphys, side, cache)
    N = length(Kx)
    sub isa PEC && return vcat(zeros(ComplexF64, 2N, 2N), Matrix{ComplexF64}(I, 2N, 2N))
    if sub isa Vacuum
        U, D, _ = vacuum_basis(Kx, Ky, ω); return side === :upper ? U : D
    end
    V, _, _ = medium_modes(sub, lat, Kx, Ky, ω, ξphys, cache)
    side === :upper ? V[:, 1:2N] : V[:, 2N+1:end]
end
"Reflection matrix (2N x 2N, TE/TM per order) of a Stack seen from the gap (side :lower or :upper)."
function reflection(st::Stack, lat::Lattice, Kx, Ky, ω::ComplexF64, ξphys, side::Symbol, cache)
    N = length(Kx)
    U, D, _ = vacuum_basis(Kx, Ky, ω)
    isvacuum(st) && return zeros(ComplexF64, 2N, 2N)
    X = substrate_subspace(st.substrate, lat, Kx, Ky, ω, ξphys, side, cache)
    Id = Matrix{ComplexF64}(I, 2N, 2N)
    for layer in reverse(st.layers)
        V, λu, λd = medium_modes(layer.medium, lat, Kx, Ky, ω, ξphys, cache)
        c = V \ X; cu, cd = c[1:2N, :], c[2N+1:end, :]; d = layer.d
        if side === :upper
            X = V * vcat(Id, Diagonal(exp.(-im .* λd .* d)) * (cd / cu) * Diagonal(exp.(im .* λu .* d)))
        else
            X = V * vcat(Diagonal(exp.(im .* λu .* d)) * (cu / cd) * Diagonal(exp.(-im .* λd .* d)), Id)
        end
    end
    c = hcat(U, D) \ X; cu, cd = c[1:2N, :], c[2N+1:end, :]
    side === :upper ? cd / cu : cu / cd
end
struct GapNode
    U::Matrix{ComplexF64}; D::Matrix{ComplexF64}; κ::Vector{Float64}
    R1::Matrix{ComplexF64}; R2::Matrix{ComplexF64}
    Kx::Vector{Float64}; Ky::Vector{Float64}; ω::ComplexF64
end
function gap_node(cav::Cavity, ξ, kx, ky; upper = cav.upper, cache = IdDict())
    Gx, Gy, _ = reciprocal(cav.lattice)
    Kx = kx .+ Gx; Ky = ky .+ Gy; ω = complex(0.0, ξ)
    U, D, κ = vacuum_basis(Kx, Ky, ω)
    R1 = reflection(cav.lower, cav.lattice, Kx, Ky, ω, ξ, :lower, cache)
    R2 = reflection(upper, cav.lattice, Kx, Ky, ω, ξ, :upper, cache)
    GapNode(U, D, κ, R1, R2, Kx, Ky, ω)
end
function source_jumps(Kx, Ky, ω, kind::Symbol)
    N = length(Kx); J = zeros(ComplexF64, 4N, 3N)
    for n in 1:N
        ix, iy, ihx, ihy = n, N + n, 2N + n, 3N + n
        if kind === :E
            J[ihy, n] = im * ω; J[ihx, N+n] = -im * ω; J[ix, 2N+n] = -im * Kx[n]; J[iy, 2N+n] = -im * Ky[n]
        else
            J[iy, n] = -im * ω; J[ix, N+n] = im * ω; J[ihx, 2N+n] = -im * Kx[n]; J[ihy, 2N+n] = -im * Ky[n]
        end
    end
    J
end
function full_fields(ψ, Kx, Ky, ω)
    N = length(Kx)
    Ex, Ey, Hx, Hy = ψ[1:N, :], ψ[N+1:2N, :], ψ[2N+1:3N, :], ψ[3N+1:4N, :]
    (Ex, Ey, -(Kx .* Hy .- Ky .* Hx) ./ ω), (Hx, Hy, (Kx .* Ey .- Ky .* Ex) ./ ω)
end
"Scattered (Hadamard-subtracted) cell-averaged responses χEE, χBB, χEB at height z (in-plane split Δρ optional)."
function scattered_response(g::GapNode, z, a; Δρ = (0.0, 0.0))
    N = length(g.Kx)
    ez = exp.(-g.κ .* z); ea = isinf(a) ? zeros(2N) : exp.(-g.κ .* (a - z))
    P1 = Diagonal(ez) * g.R1 * Diagonal(ez); P2 = Diagonal(ea) * g.R2 * Diagonal(ea)
    S = hcat(g.U, -g.D)
    F = lu(Matrix{ComplexF64}(I, 2N, 2N) - P1 * P2)
    ph = cis.(g.Kx .* Δρ[1] .+ g.Ky .* Δρ[2])
    out = Dict{Symbol,Matrix{ComplexF64}}()
    for kind in (:E, :B)
        ab = S \ source_jumps(g.Kx, g.Ky, g.ω, kind)
        av, bv = ab[1:2N, :], ab[2N+1:end, :]
        x = F \ (P1 * bv + P1 * (P2 * av)); y = P2 * (av + x)
        Ef, Hf = full_fields(g.U * x + g.D * y, g.Kx, g.Ky, g.ω)
        χE = zeros(ComplexF64, 3, 3); χH = zeros(ComplexF64, 3, 3)
        for i in 1:3, j in 1:3, n in 1:N
            χE[i, j] += ph[n] * Ef[i][n, (j-1)*N+n]; χH[i, j] += ph[n] * Hf[i][n, (j-1)*N+n]
        end
        kind === :E ? (out[:EE] = χE) : (out[:BB] = χH; out[:EB] = χE)
    end
    out[:EE], out[:BB], out[:EB]
end

# ================================================================ stress tensor, Bloch integration (source: stress.jl)
function blas_serial(f)
    nb = BLAS.get_num_threads(); BLAS.set_num_threads(1)
    try
        return f()
    finally
        BLAS.set_num_threads(nb)
    end
end
"Quadrature over (ξ, kx, ky) in spherical coordinates (log-trapezoid radius, GL polar, midpoint azimuth)."
Base.@kwdef struct Quad
    h::Float64 = 0.08
    nθ::Int = 32
    nφ::Int = 48
    rlo_fac::Float64 = 2e-3
    rhi_fac::Float64 = 25.0
end
materials(s::Stack) = vcat([l.medium isa Patterned ? [l.medium.background; [r.second for r in l.medium.regions]] : [l.medium] for l in s.layers]..., [s.substrate])
inplane_isotropic(cav::Cavity) = isplanar(cav.lattice) && all(isinplane_isotropic, vcat(materials(cav.lower), materials(cav.upper)))
fold(k, G) = isinf(G) ? k : k - G * round(k / G)
_bump(t) = t > 0 ? exp(-1 / t) : 0.0
"C^inf partition of unity: Σ_n w(k + nG) = 1, supp w = (−G, G)."
function bloch_weight(k, G)
    isinf(G) && return 1.0
    t = abs(k) / G
    t >= 1 && return 0.0
    _bump(1 - t) / (_bump(1 - t) + _bump(t))
end
"Nodes (ξ, kx, ky, w): Σ w f ≈ ∫0^∞ dξ ∫ d²k/(2π)² f (Bloch-folded with the partition of unity for lattices)."
function knodes(cav::Cavity, dmin, dmax, q::Quad; force_φ = false)
    lat = cav.lattice
    r, wr = log_trapezoid(q.rlo_fac / dmax, q.rhi_fac / dmin, q.h)
    θ, wθ = gauss_legendre(q.nθ, 0.0, π / 2)
    nodes = NTuple{4,Float64}[]
    if isplanar(lat)
        φ, wφ = (inplane_isotropic(cav) && !force_φ) ? ([0.0], [2π]) : periodic_midpoint(q.nφ, 0.0, 2π)
        for i in eachindex(r), j in eachindex(θ), l in eachindex(φ)
            ξ, k = r[i] * cos(θ[j]), r[i] * sin(θ[j])
            push!(nodes, (ξ, k * cos(φ[l]), k * sin(φ[l]), wr[i] * r[i]^2 * sin(θ[j]) * wθ[j] * wφ[l] / (2π)^2))
        end
    else
        φ, wφ = periodic_midpoint(q.nφ, 0.0, 2π)
        Gx = isinf(lat.Λx) ? Inf : 2π / lat.Λx; Gy = isinf(lat.Λy) ? Inf : 2π / lat.Λy
        for i in eachindex(r), j in eachindex(θ), l in eachindex(φ)
            ξ, k = r[i] * cos(θ[j]), r[i] * sin(θ[j]); kx, ky = k * cos(φ[l]), k * sin(φ[l])
            w = bloch_weight(kx, Gx) * bloch_weight(ky, Gy)
            w == 0 && continue
            push!(nodes, (ξ, fold(kx, Gx), fold(ky, Gy), w * wr[i] * r[i]^2 * sin(θ[j]) * wθ[j] * wφ[l] / (2π)^2))
        end
    end
    nodes
end
"""Renormalised, cell-averaged <T^{μν}> at height z (um).  T in um^-4 (x SI = HBARC_J_UM4 -> J/m^3, Pa).
T[1,1] = ρ, T[1,2:4] = Poynting, T[4,4] = P = T^zz (negative = attraction)."""
struct StressResult
    z::Float64
    EE::Matrix{Float64}; BB::Matrix{Float64}; EB::Matrix{Float64}
    T::Matrix{Float64}
    SI::Float64
    imag_residual::Float64
end
energy_density(r::StressResult) = r.T[1, 1]
normal_pressure(r::StressResult) = r.T[4, 4]
function build_T(EE, BB, EB)
    ρ = (tr(EE) + tr(BB)) / 2
    T = zeros(4, 4); T[1, 1] = ρ
    S = [EB[2, 3] - EB[3, 2], EB[3, 1] - EB[1, 3], EB[1, 2] - EB[2, 1]]
    T[1, 2:4] = S; T[2:4, 1] = S
    T[2:4, 2:4] = -(EE + BB) + ρ * I
    T
end
function azavg(A)
    B = zeros(eltype(A), 3, 3)
    B[1, 1] = B[2, 2] = (A[1, 1] + A[2, 2]) / 2
    B[1, 2] = (A[1, 2] - A[2, 1]) / 2; B[2, 1] = -B[1, 2]; B[3, 3] = A[3, 3]
    B
end
"""stress_tensor(cav, zs; quad) -> Vector{StressResult}: cell-averaged ρ̄(z), P̄(z), ... (zs in um, inside the gap)."""
function stress_tensor(cav::Cavity, zs::AbstractVector; quad::Quad = Quad(), threaded = true) blas_serial() do
    a = cav.a
    all(z -> 0 < z < a, zs) || error("probe heights must lie inside the vacuum gap (0, a)")
    dmin = minimum(min(z, a - z) for z in zs); dmax = isinf(a) ? maximum(zs) : a
    nodes = knodes(cav, dmin, dmax, quad)
    nz = length(zs); nt = threaded ? Threads.nthreads() : 1
    acc = [zeros(ComplexF64, 3, 3, 3, nz) for _ in 1:nt]
    chunks = collect(Iterators.partition(eachindex(nodes), cld(length(nodes), nt)))
    Threads.@threads for c in eachindex(chunks)
        A = acc[c]; cache = IdDict()
        for i in chunks[c]
            ξ, kx, ky, w = nodes[i]
            g = gap_node(cav, ξ, kx, ky; cache = cache)
            for (iz, z) in enumerate(zs)
                EE, BB, EB = scattered_response(g, z, a)
                @views A[:, :, 1, iz] .+= w .* EE; @views A[:, :, 2, iz] .+= w .* BB; @views A[:, :, 3, iz] .+= w .* EB
            end
        end
    end
    tot = sum(acc) ./ π
    if isplanar(cav.lattice) && inplane_isotropic(cav)
        for iz in 1:nz, t in 1:3; tot[:, :, t, iz] = azavg(tot[:, :, t, iz]); end
    end
    map(1:nz) do iz
        EE = real(tot[:, :, 1, iz]); BB = real(tot[:, :, 2, iz]); EB = imag(tot[:, :, 3, iz])
        resid = maximum(abs, imag(tot[:, :, 1:2, iz])) / max(maximum(abs, real(tot[:, :, 1:2, iz])), 1e-300)
        StressResult(zs[iz], EE, BB, EB, build_T(EE, BB, EB), HBARC_J_UM4, resid)
    end
end end

# ---------------- TGTG energy, analytic pressure, torque
"E/A = (1/2π) ∫dξ ∫d²k/(2π)² ln det(1 − R1 e^{−κa} R2 e^{−κa})   [um^-3; x HBARC_J_UM4*1e-6 -> J/m²]"
function casimir_energy(cav::Cavity; quad::Quad = Quad(), force_φ = false)
    isinf(cav.a) && error("energy needs a finite gap")
    _tgtg_sum(cav, knodes(cav, cav.a, cav.a, quad; force_φ = force_φ), :energy)
end
"P = −∂(E/A)/∂a by the analytic derivative of the log-det (um^-4; negative = attraction)."
casimir_pressure(cav::Cavity; quad::Quad = Quad()) = _tgtg_sum(cav, knodes(cav, cav.a, cav.a, quad), :pressure)
function _tgtg_sum(cav, nodes, what) blas_serial() do
    a = cav.a; nt = Threads.nthreads(); acc = zeros(nt)
    chunks = collect(Iterators.partition(eachindex(nodes), cld(length(nodes), nt)))
    Threads.@threads for c in eachindex(chunks)
        cache = IdDict(); s = 0.0
        for i in chunks[c]
            ξ, kx, ky, w = nodes[i]
            g = gap_node(cav, ξ, kx, ky; cache = cache)
            E = Diagonal(exp.(-g.κ .* a)); M = g.R1 * E * g.R2 * E
            Id = Matrix{ComplexF64}(I, size(M)...)
            if what === :energy
                s += w * real(logdet(Id - M))
            else
                K = Diagonal(g.κ)
                s += w * real(tr((Id - M) \ (g.R1 * K * E * g.R2 * E + M * K)))
            end
        end
        acc[c] = s
    end
    tot = sum(acc)
    what === :energy ? tot / (2π) : -tot / (2π)
end end
rotate_z(s::Stack, θ) = Stack([Layer(l.medium isa Patterned ? l.medium : rotate_z(l.medium, θ), l.d) for l in s.layers], rotate_z(s.substrate, θ))
"τ/A = −∂(E/A)/∂θ (upper body rotated by θ about ẑ), 4th-order central difference (um^-3 -> x HBARC_J_UM4*1e-6 N m/m²)."
function casimir_torque(cav::Cavity, θ; δ = 1e-2, quad::Quad = Quad())
    Eθ(t) = casimir_energy(Cavity(cav.lower, rotate_z(cav.upper, t), cav.a, cav.lattice); quad = quad, force_φ = true)
    -(-Eθ(θ + 2δ) + 8Eθ(θ + δ) - 8Eθ(θ - δ) + Eθ(θ - 2δ)) / (12δ)
end
casimir_energy_angles(cav::Cavity, θs; quad::Quad = Quad()) =
    [casimir_energy(Cavity(cav.lower, rotate_z(cav.upper, t), cav.a, cav.lattice); quad = quad, force_φ = true) for t in θs]
"Independent isotropic half-space Lifshitz pressure from scalar Fresnel coefficients (um^-4)."
function lifshitz_pressure_fresnel(m1::ScalarModel, m2::ScalarModel, a; h = 0.04, nθ = 64)
    r, wr = log_trapezoid(2e-3 / a, 40.0 / a, h); θ, wθ = gauss_legendre(nθ, 0.0, π / 2)
    s = 0.0
    for i in eachindex(r), j in eachindex(θ)
        κ = r[i]; ξ = κ * cos(θ[j]); k = κ * sin(θ[j])
        e1, e2 = eps_scalar(m1, ξ), eps_scalar(m2, ξ)
        k1, k2 = sqrt(k^2 + e1 * ξ^2), sqrt(k^2 + e2 * ξ^2)
        rTE1, rTE2 = (κ - k1) / (κ + k1), (κ - k2) / (κ + k2)
        rTM1, rTM2 = (e1 * κ - k1) / (e1 * κ + k1), (e2 * κ - k2) / (e2 * κ + k2)
        e = exp(-2κ * a)
        s += wr[i] * wθ[j] * r[i]^2 * sin(θ[j]) * κ * (rTE1 * rTE2 * e / (1 - rTE1 * rTE2 * e) + rTM1 * rTM2 * e / (1 - rTM1 * rTM2 * e))
    end
    -s / (2π^2)
end
brown_maclay(a) = (ρ = -π^2 / (720a^4), P = -π^2 / (240a^4), E = -π^2 / (720a^3), T = (π^2 / (720a^4)) * Diagonal([-1.0, 1, 1, -3]))

# ================================================================ Hadamard parametrix (source: hadamard.jl)
"Hadamard (= Minkowski in a flat vacuum region) parametrix of <E_i E_j> (= <B_i B_j>) at Euclidean split (τ, Δ), um^-4."
function hadamard_parametrix(τ::Real, Δ::AbstractVector)
    σ = τ^2 + sum(abs2, Δ)
    σ > 0 || error("coincident points: the parametrix is singular")
    [(2 * (i == j) * τ^2 + 2Δ[i] * Δ[j] - (i == j) * σ) / (π^2 * σ^3) for i in 1:3, j in 1:3]
end
"""pointsplit_EE(cav, z, τ, Δρ; quad) -> (full, parametrix, renormalised): point-split <E_i(τ, ρ+Δρ, z) E_j(0, ρ, z)>
(planar cavities); renormalised = full − parametrix → the coincidence value as (τ, Δρ) → 0."""
function pointsplit_EE(cav::Cavity, z, τ, Δρ = (0.0, 0.0); quad::Quad = Quad())
    isplanar(cav.lattice) || error("point splitting implemented for planar structures")
    a = cav.a
    nodes = knodes(cav, min(z, a - z), isinf(a) ? z : a, quad; force_φ = any(!iszero, Δρ))
    G = zeros(ComplexF64, 3, 3); cache = IdDict()
    blas_serial() do
        for (ξ, kx, ky, w) in nodes
            g = gap_node(cav, ξ, kx, ky; cache = cache)
            EE, _, _ = scattered_response(g, z, a; Δρ = Δρ)
            G .+= (w * cos(ξ * τ)) .* EE
        end
    end
    (inplane_isotropic(cav) && all(iszero, Δρ)) && (G = azavg(G))
    Gs = real(G) ./ π
    H = hadamard_parametrix(τ, [Δρ[1], Δρ[2], 0.0])
    (full = Gs + H, parametrix = H, renormalised = Gs)
end

# ================================================================ diagnostics (source: diagnostics.jl, extended)
_scalars(m::Isotropic) = ScalarModel[m.m]
_scalars(m::Anisotropic) = collect(m.principal)
_scalars(::Union{PEC,Vacuum}) = ScalarModel[]
_kk_offset(m::DrudeLorentz) = m.εinf
_kk_offset(m::Sellmeier) = m.A
_kk_offset(m::ConstantEps) = m.ε
_kk_offset(m::Pole2Model) = m.εinf
_kk_offset(m::ScalarFunction) = m.f(1e6)
_kk_offset(m::FactorizedTOLO) = 1.0
_lossless(m::DrudeLorentz) = (m.ωp != 0 && m.γp == 0) || any(iszero, m.γ)
_lossless(::Union{Sellmeier,ConstantEps,FactorizedTOLO}) = true
_lossless(m::Pole2Model) = any(p -> p[2] == 0 && p[4] == 0, m.poles)
_lossless(::ScalarFunction) = false
function _poles_ok(m::DrudeLorentz)
    msg = String[]
    m.γp < 0 && push!(msg, "Drude damping γp < 0 (pole in upper half plane: acausal)")
    any(<(0), m.γ) && push!(msg, "Lorentz damping γ < 0 (acausal / gain)")
    any(<(0), m.f) && push!(msg, "negative oscillator strength f < 0 (gain: Im ε < 0 near that pole)")
    any(<=(0), m.ω0) && push!(msg, "non-positive resonance ω0")
    m.εinf < 1 && push!(msg, "ε∞ < 1")
    msg
end
function _poles_ok(m::Sellmeier)
    msg = String[]
    any(<=(0), m.C) && push!(msg, "Sellmeier C ≤ 0: resonance off the real axis (acausal)")
    any(<(0), m.B) && push!(msg, "Sellmeier B < 0: negative oscillator strength (non-passive)")
    m.A < 1 && push!(msg, "Sellmeier A < 1")
    msg
end
_poles_ok(m::ConstantEps) = m.ε >= 1 ? String[] : ["constant ε < 1"]
_poles_ok(::ScalarFunction) = String[]
function _poles_ok(m::Pole2Model)
    msg = String[]
    for (j, (a0, a1, b0, b1)) in enumerate(m.poles)
        b1 < 0 && push!(msg, "pole $j: damping b1 < 0 (acausal / gain)")
        b0 < 0 && push!(msg, "pole $j: b0 < 0 (unstable pole)")
        (b1 == 0 && a1 == 0 && a0 < 0) && push!(msg, "pole $j: lossless with negative strength a0 < 0")
    end
    for (j, (de, τ)) in enumerate(m.debye)
        τ <= 0 && push!(msg, "Debye $j: τ ≤ 0 (acausal)"); de < 0 && push!(msg, "Debye $j: Δε < 0")
    end
    m.εinf < 1 && push!(msg, @sprintf("ε∞ = %.3g < 1 (allowed for fits, but ε(iξ→∞) → ε∞ < 1)", m.εinf))
    msg
end
"""Oscillator strengths Δε_j of a FactorizedTOLO model: partial fractions at each TO (coincident TO = LO pairs cancel).
A lossless model is passive iff all Δε_j ≥ 0."""
function tolo_strengths(m::FactorizedTOLO)
    TO = copy(m.TO); LO = copy(m.LO)
    for t in copy(TO)                       # cancel exact TO = LO coincidences (pole-zero cancellation)
        k = findfirst(==(t), LO)
        k === nothing && continue
        deleteat!(LO, k); deleteat!(TO, findfirst(==(t), TO))
    end
    red = FactorizedTOLO(m.B, m.C, TO, LO)
    map(TO) do t
        w = cm2k(t)
        # Δε = lim (w² − ω²) ε(ω) / w²
        e = 1 + sum((B * (2π)^2 / C / ((2π)^2 / C - w^2) for (B, C) in zip(m.B, m.C)); init = 0.0)
        for (t2, l2) in zip(TO, LO)
            e *= (cm2k(l2)^2 - w^2) / (t2 == t ? 1.0 : (cm2k(t2)^2 - w^2))
        end
        (t, e / w^2)
    end
end
function _poles_ok(m::FactorizedTOLO)
    msg = String[]
    for (t, s) in tolo_strengths(m)
        s < 0 && push!(msg, @sprintf("negative oscillator strength Δε = %.3g at TO = %g cm^-1 (lossless model non-passive: Im ε < 0 at that pole once damped)", s, t))
    end
    any(<(0), m.B) && push!(msg, "UV Sellmeier B < 0")
    msg
end
"KK prediction of ε(iξ) − offset: (2/π) ∫0^∞ ω Im ε(ω)/(ω² + ξ²) dω (ξ, ω in um^-1)."
function kk_imag_axis(m::ScalarModel, ξ; rtol = 1e-9)
    Ω = max(ξ, 0.03)
    brk = Float64[]
    if m isa DrudeLorentz
        append!(brk, m.ω0); m.γp > 0 && push!(brk, m.γp)
        for j in eachindex(m.ω0), s in (-3, -1, 1, 3); push!(brk, max(m.ω0[j] + s * m.γ[j], 0.0)); end
    elseif m isa Pole2Model
        for (a0, a1, b0, b1) in m.poles
            w0 = sqrt(max(b0, 0.0)); push!(brk, w0); b1 > 0 && push!(brk, b1)
            for s in (-3, -1, 1, 3); push!(brk, max(w0 + s * b1 / 2, 0.0)); end
        end
        for (de, τ) in m.debye; push!(brk, 1 / τ); end
    end
    us = sort(unique(vcat(0.0, [b / (Ω + b) for b in brk if b > 0], 1.0 - 1e-12)))
    f(u) = begin
        ω = Ω * u / (1 - u); dω = Ω / (1 - u)^2
        ω == 0 && return 0.0
        ω * imag(eps_scalar_real(m, ω)) / (ω^2 + ξ^2) * dω
    end
    s = 0.0
    for i in 1:length(us)-1; s += adaptive_gk(f, us[i], us[i+1]; rtol = rtol)[1]; end
    2s / π
end
"""
    check_material(mat; ξs, ωs) -> NamedTuple
Flags passivity / causality problems of a dielectric fit (ξ, ω in um^-1):
  passive_real  min over the real-ω grid of the smallest eigenvalue of (ε − ε†)/2i (≥ 0 required);
  imag_axis_ok  ε(iξ) real symmetric, eigenvalues ≥ 1, non-increasing in ξ;
  kk_relerr     |ε(iξ) − offset − KK[Im ε]| / |ε(iξ) − offset| for lossy models (lossless poles: analytic, plus
                a strength check); issues: every violation found; ok = isempty(issues).
"""
function check_material(mat::Material; ξs = exp10.(range(-3, 2.7; length = 23)), ωs = exp10.(range(-3.5, 2.7; length = 2000)))
    issues = String[]
    for m in _scalars(mat); append!(issues, _poles_ok(m)); end
    minim = Inf
    try
        for ω in ωs
            e = epsilon_real(mat, ω)
            all(isfinite, e) || continue
            minim = min(minim, eigmin(Hermitian((e - e') / (2im))))
        end
    catch err
        push!(issues, "ε(ω) cannot be evaluated on the real axis: " * sprint(showerror, err))
        return (passive_real = NaN, imag_axis_ok = false, kk_relerr = NaN, kk_note = "not evaluated", ok = false, issues = issues)
    end
    minim < -1e-12 && push!(issues, @sprintf("Im ε(ω) has a negative eigenvalue (min %.3e): gain / non-passive", minim))
    prev = fill(Inf, 3); okimag = true
    for ξ in ξs
        e = epsilon(mat, ξ)
        norm(e - e') > 1e-12 * norm(e) && (okimag = false; push!(issues, "ε(iξ) not symmetric at ξ=$ξ"))
        λ = eigvals(Symmetric((e + e') / 2))
        any(<(1 - 1e-12), λ) && (okimag = false; push!(issues, @sprintf("ε(iξ) eigenvalue %.4f < 1 at ξ = %.2e um^-1", minimum(λ), ξ)))
        if any(λ .> prev .* (1 + 1e-12)) && okimag
            okimag = false
            push!(issues, @sprintf("ε(iξ) increasing with ξ (first at ξ = %.2e um^-1): violates KK + passivity", ξ))
        end
        prev = λ
    end
    kkerr = 0.0; kknote = "lossy: numerical KK"
    for m in _scalars(mat)
        if _lossless(m)
            kknote = "lossless poles present: KK holds analytically (δ-function absorption); strengths checked"
            continue
        end
        m isa ScalarFunction && m.real === nothing && continue
        for ξ in ξs[1:3:end]
            direct = eps_scalar(m, ξ) - _kk_offset(m)
            kkerr = max(kkerr, abs(kk_imag_axis(m, ξ) - direct) / max(abs(direct), 1e-12))
        end
    end
    kkerr > 1e-5 && push!(issues, @sprintf("Kramers–Kronig mismatch %.2e between Im ε(ω) and ε(iξ)", kkerr))
    (passive_real = minim, imag_axis_ok = okimag, kk_relerr = kkerr, kk_note = kknote, ok = isempty(issues), issues = issues)
end
check_material(m::ScalarModel; kw...) = check_material(Isotropic(m); kw...)

function _fib_sphere(n)
    g = π * (3 - sqrt(5))
    [(y = 1 - 2(i - 0.5) / n; r = sqrt(1 - y^2); [r * cos(g * i), r * sin(g * i), y]) for i in 1:n]
end
"""null_energy_check(r) -> (min, direction, ok): min over ALL null k = (1, n) of T(k,k).  Not an invariant: Brown-Maclay
gives T(k,k) = 4ρ < 0 for n ∥ ẑ.  `tangential_null_check` restricts n to the xy plane (the claim that holds)."""
function null_energy_check(r::StressResult; tol = 1e-10)
    T = r.T; best, bn = Inf, zeros(3)
    for n in _fib_sphere(4000)
        v = T[1, 1] + 2 * dot(T[1, 2:4], n) + dot(n, T[2:4, 2:4] * n)
        v < best && (best = v; bn = n)
    end
    (min = best, direction = bn, ok = best >= -tol * max(abs(T[1, 1]), 1e-300))
end
function tangential_null_check(r::StressResult; tol = 1e-8, nφ = 720)
    T = r.T; best = Inf
    for φ in range(0, 2π, length = nφ + 1)[1:end-1]
        n = [cos(φ), sin(φ), 0.0]
        best = min(best, T[1, 1] + 2 * dot(T[1, 2:4], n) + dot(n, T[2:4, 2:4] * n))
    end
    (min = best, ok = best >= -tol * maximum(abs, T))
end
trace_bound_check(r::StressResult; tol = 1e-8) = (m = 3 * r.T[1, 1] - r.T[4, 4]; (margin = m, ok = m >= -tol * max(abs(r.T[1, 1]), abs(r.T[4, 4]), 1e-300)))

end # module
