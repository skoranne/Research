# HeteroPIC: heterogeneous SiN + thin-film LiNbO3 (TFLN) photonic-integration models for scripts/88_skywater_tfln.jl.
# Add-on (not part of the MetaFD module): `using MetaFD; include("src/hetero_pic.jl"); using .HeteroPIC`.
#
# Contents (lengths in um, λ in um, time convention e^{-iωt}):
#   materials     LN (Zelmon, shared with MetaFD), SiO2 (Malitson 1965), Si3N4 (Luke et al. 2015), Si (Li 1980),
#                 Au (Rakić 1998 LD, from gold.jl), InGaAs absorber; static ε and dn/dT constants (sources inline)
#   slab_neff     analytic 3-layer slab (TE / TM) by bisection; multilayer_neff: complex transfer-matrix root (metal)
#   te_modes      2D semi-vectorial quasi-TE (Ex-major) finite-difference mode solver, shift-invert subspace iteration
#   slab_modes    1D scalar (Ez) modes of a vertical stack on the FDTD grid (side-view transition / edge coupler)
#   electrostatic 2D anisotropic Laplace solve (Dirichlet electrodes, Neumann box), capacitance, quasi-static n_RF
#   eo_overlap    electro-optic overlap Γ; Vπ·L (single arm / push-pull)
#   mzi           2x2-coupler Mach-Zehnder transfer, extinction and crosstalk
#   eo_response   travelling-wave EO response with RF/optical walk-off and electrode loss; f3dB
#   taper_*       side-view SiN -> TFLN dual taper: lateral EIM stack, forward eigenmode-expansion (EME), 2D FDTD driver
#   lz_*          Landau-Zener estimate of the adiabatic transfer from two-mode cross-section data
#   gauss_*       fiber Gaussian mode (Marcuse MFD), propagation and overlap with a waveguide mode
#   shg_*, cmt_*  waveguide χ2 (SHG + cascaded phase) and χ3/TPA/FCA coupled-mode ODEs; plane-wave SVEA CMT that is
#                 compared with the 1D compact-4 χ2/χ3 FDTD (MetaFD.NLMaxwell1D)
module HeteroPIC
using LinearAlgebra, SparseArrays, Printf, Random
using MetaFD
import MetaFD: FDTD2D, step!, add_line_source!, todev
using KernelAbstractions: CPU

include(joinpath(@__DIR__, "gold.jl"))      # rakic_au() (Rakić 1998, as in MEEP)

# n_ln, n_sio2, Rect, C0, EPS0 are NOT exported (SPDC / RCWA export the same names; use HeteroPIC.x or `using .HeteroPIC: x`)
export n_sin, n_si, eps_au, n_ingaas, EPS_STATIC, DNDT, R33, D33, N2,
       slab_neff, multilayer_neff, te_operator, te_modes, paint_eps, paint_tag, interp2, slab_modes, power_fraction,
       aeff_kerr, inv_aovl, electrostatic, capacitance, efield, eo_overlap, vpil_pushpull, mzi, mzi_extinction,
       eo_response, f3db, lateral_index, TaperSpec, taper_stack, taper_eme, taper_fdtd, lz_transfer,
       marcuse_w, gauss_overlap_1d, gauss_field, overlap2d, shg_eta0, cmt_shg, cmt_kerr_tpa, svea_chi2,
       lorentz_fit2, arm_phase_1d, nl1d, QE, HPL

const C0 = 299_792_458.0
const EPS0 = 8.8541878128e-12
const QE = 1.602176634e-19
const HPL = 6.62607015e-34

# ================================================================ materials
"Congruent LN, Zelmon et al. JOSA B 14, 3319 (1997) (the single MetaFD Sellmeier)."
n_ln(λ, ax::Symbol = :e) = MetaFD.sellmeier_LN(λ, ax)
"Fused silica, Malitson JOSA 55, 1205 (1965)."
n_sio2(λ) = sqrt(1 + 0.6961663λ^2 / (λ^2 - 0.0684043^2) + 0.4079426λ^2 / (λ^2 - 0.1162414^2) +
                 0.8974794λ^2 / (λ^2 - 9.896161^2))
"Stoichiometric LPCVD Si3N4, Luke et al. Opt. Lett. 40, 4823 (2015). (SP90 SiN index is not public: assumption.)"
n_sin(λ) = sqrt(1 + 3.0249λ^2 / (λ^2 - 0.1353406^2) + 40314λ^2 / (λ^2 - 1239.842^2))
"Crystalline Si at 293 K, Li, J. Phys. Chem. Ref. Data 9, 561 (1980): n² = ε + A/λ² + B λ1²/(λ² − λ1²)."
n_si(λ) = sqrt(11.6858 + 0.939816 / λ^2 + 0.000993358 / (λ^2 - 1.1071^2))   # Li 1980 fit at 293 K (λ1 = 1.1071 um)
"Au, Rakić et al. Appl. Opt. 37, 5271 (1998) Lorentz-Drude (gold.jl)."
eps_au(λ) = MetaFD.epsilon_lambda(rakic_au(), λ)
"In0.53Ga0.47As near 1550 nm: n ≈ 3.59, α ≈ 6.8e3 /cm (e.g. Humphreys et al. 1985 / Adachi): k = αλ/4π (assumption)."
n_ingaas(λ; α_cm = 6.8e3) = 3.59 + im * α_cm * 1e2 * λ * 1e-6 / (4π)
"Static (RF, clamped) relative permittivities. LN as scripts/82_ln_phonon.jl LN_EPSS (⊥c 44.9, ∥c 26.7)."
const EPS_STATIC = (ln_perp = 44.9, ln_par = 26.7, sio2 = 3.9, si = 11.7, sin = 7.5, air = 1.0)
"""Thermo-optic coefficients dn/dT (1/K) near 1550 nm, 300 K: LN n_e 3.34e-5 (as scripts/82_ln_phonon.jl), SiO2 0.95e-5,
Si3N4 2.45e-5 (Arbabi & Goddard, Opt. Lett. 38, 3878 (2013)), Si 1.86e-4 (Komma et al. APL 101, 041905 (2012))."""
const DNDT = (ln_e = 3.34e-5, sio2 = 0.95e-5, sin = 2.45e-5, si = 1.86e-4)
"LN electro-optic r33 (m/V): 30.9 pm/V (Weis & Gaylord 1985; assumption used throughout)."
const R33 = 30.9e-12
"LN d33 (m/V) at 1550 nm, as scripts/81_ln_design.jl (25.2 pm/V); 19.5 pm/V is the low literature value."
const D33 = 25.2e-12
"""Kerr n2 (m²/W) at 1550 nm: LN 1.8e-19 (MetaFD materials.jl), Si3N4 2.4e-19 (Ikeda et al. Opt. Express 16, 12987 (2008)),
Si 6e-18 (Lin, Painter & Agrawal, Opt. Express 15, 16604 (2007) review range 4-9e-18), SiO2 2.6e-20."""
const N2 = (ln = 1.8e-19, sin = 2.4e-19, si = 6e-18, sio2 = 2.6e-20)

# ================================================================ analytic slabs
"""slab_neff(ncore, nsub, nclad, t, λ; pol = :TE, m = 0): guided-mode effective index of a 3-layer slab (bisection on
κt = mπ + atan(ρs γs/κ) + atan(ρc γc/κ), ρ = 1 (TE) or (ncore/n)² (TM)). Returns NaN below cut-off."""
function slab_neff(ncore, nsub, nclad, t, λ; pol::Symbol = :TE, m::Int = 0)
    k0 = 2π / λ
    nlo = max(nsub, nclad); nhi = ncore
    f(n) = begin
        κ = k0 * sqrt(max(ncore^2 - n^2, 0.0)); γs = k0 * sqrt(max(n^2 - nsub^2, 0.0)); γc = k0 * sqrt(max(n^2 - nclad^2, 0.0))
        ρs = pol === :TE ? 1.0 : (ncore / nsub)^2; ρc = pol === :TE ? 1.0 : (ncore / nclad)^2
        κ * t - m * π - atan(ρs * γs / κ) - atan(ρc * γc / κ)
    end
    a = nlo + 1e-13; b = nhi - 1e-13
    f(a) <= 0 && return NaN
    for _ in 1:200
        c = (a + b) / 2
        f(c) > 0 ? (a = c) : (b = c)
        b - a < 1e-15 && break
    end
    (a + b) / 2
end

"""multilayer_neff(eps, d, λ, nguess; pol): complex guided-mode index of a planar multilayer (layers 1..N bottom to top,
eps[l] complex, d[l] thickness of the inner layers, d[1] and d[N] ignored). Transfer of (U, U'/p) with U = E_y (TE, p = 1)
or H_y (TM, p = ε); root of the outgoing-wave condition by secant iteration from nguess."""
function multilayer_neff(eps::AbstractVector, d::AbstractVector, λ, nguess; pol::Symbol = :TE, tol = 1e-13)
    k0 = 2π / λ
    q(n, e) = (s = k0 * sqrt(complex(n^2 - e)); real(s) < 0 ? -s : s)
    p(e) = pol === :TE ? one(ComplexF64) : complex(e)
    function F(n)
        U = one(ComplexF64); V = q(n, eps[1]) / p(eps[1])
        for l in 2:length(eps)-1
            ql = q(n, eps[l]); pl = p(eps[l]); c = cosh(ql * d[l]); s = sinh(ql * d[l])
            U, V = c * U + pl / ql * s * V, ql / pl * s * U + c * V
        end
        V + q(n, eps[end]) / p(eps[end]) * U          # analytic in n (no normalisation), so the secant converges
    end
    n0 = complex(nguess); n1 = n0 * (1 + 1e-4)
    f0 = F(n0); f1 = F(n1)
    for _ in 1:100
        n2 = n1 - f1 * (n1 - n0) / (f1 - f0)
        n0, f0 = n1, f1; n1 = n2; f1 = F(n1)
        abs(n1 - n0) < tol && break
    end
    n1
end

# ================================================================ geometry
"Axis-aligned rectangle [x1,x2]×[y1,y2] of material `mat` (later rectangles override earlier); `tag` marks electrodes."
struct Rect
    x1::Float64; x2::Float64; y1::Float64; y2::Float64; mat::Symbol; tag::Int
end
Rect(x1, x2, y1, y2, mat::Symbol) = Rect(x1, x2, y1, y2, mat, 0)
inside(r::Rect, x, y) = r.x1 <= x <= r.x2 && r.y1 <= y <= r.y2
function matat(rects, bg, x, y)
    m = bg
    for r in rects
        inside(r, x, y) && (m = r.mat)
    end
    m
end
"""paint_eps(xs, ys, rects, bg, epsof; ss = 4, harmonic = false): cell-averaged ε (ss×ss subsamples) at the nodes
(xs[i], ys[j]) of a uniform grid; epsof(mat::Symbol) gives the permittivity. Arithmetic mean by default (field parallel to
the interfaces); harmonic = true averages 1/ε (field normal to them)."""
function paint_eps(xs, ys, rects, bg::Symbol, epsof; ss::Int = 4, harmonic::Bool = false)
    harmonic && return 1 ./ paint_eps(xs, ys, rects, bg, m -> 1 / epsof(m); ss)
    hx = xs[2] - xs[1]; hy = ys[2] - ys[1]
    T = typeof(complex(epsof(bg)))
    E = zeros(T, length(xs), length(ys))
    off = ((1:ss) .- 0.5) ./ ss .- 0.5
    cache = Dict{Symbol, T}()
    ep(m) = get!(() -> T(epsof(m)), cache, m)
    for j in eachindex(ys), i in eachindex(xs)
        s = zero(T)
        for a in off, b in off
            s += ep(matat(rects, bg, xs[i] + a * hx, ys[j] + b * hy))
        end
        E[i, j] = s / ss^2
    end
    all(iszero ∘ imag, E) ? real.(E) : E
end
"Bilinear interpolation of F (on the uniform grid xs × ys) at (x, y); zero outside."
function interp2(xs, ys, F, x, y)
    hx = xs[2] - xs[1]; hy = ys[2] - ys[1]
    u = (x - xs[1]) / hx + 1; v = (y - ys[1]) / hy + 1
    i = floor(Int, u); j = floor(Int, v)
    (1 <= i < length(xs) && 1 <= j < length(ys)) || return zero(eltype(F))
    a = u - i; b = v - j
    (1 - a) * (1 - b) * F[i, j] + a * (1 - b) * F[i+1, j] + (1 - a) * b * F[i, j+1] + a * b * F[i+1, j+1]
end
"Electrode tag (0 = none) at each node (point sampling)."
function paint_tag(xs, ys, rects)
    T = zeros(Int, length(xs), length(ys))
    for j in eachindex(ys), i in eachindex(xs), r in rects
        r.tag != 0 && inside(r, xs[i], ys[j]) && (T[i, j] = r.tag)
    end
    T
end

# ================================================================ 2D semi-vectorial quasi-TE mode solver
"""te_operator(eps, hx, hy, k0): sparse operator of the Ex-major semi-vectorial wave equation
∂x[(1/ε)∂x(ε Ex)] + ∂y² Ex + k0² ε Ex = β² Ex on a uniform grid (x horizontal = index 1), Dirichlet outside. Face
coefficient of the x term: 1/ε at the face = 2/(ε_i + ε_{i+1}) (εEx = Dx continuous across x-normal interfaces)."""
function te_operator(eps::AbstractMatrix, hx, hy, k0)
    nx, ny = size(eps); T = eltype(eps)
    I = Int[]; J = Int[]; V = T[]
    id(i, j) = i + (j - 1) * nx
    for j in 1:ny, i in 1:nx
        e = eps[i, j]
        ep = i < nx ? eps[i+1, j] : e; em = i > 1 ? eps[i-1, j] : e
        ap = 2 / (e + ep); am = 2 / (e + em)
        push!(I, id(i, j)); push!(J, id(i, j)); push!(V, -e * (ap + am) / hx^2 - 2 / hy^2 + k0^2 * e)
        i < nx && (push!(I, id(i, j)); push!(J, id(i + 1, j)); push!(V, ep * ap / hx^2))
        i > 1 && (push!(I, id(i, j)); push!(J, id(i - 1, j)); push!(V, em * am / hx^2))
        j < ny && (push!(I, id(i, j)); push!(J, id(i, j + 1)); push!(V, T(1 / hy^2)))
        j > 1 && (push!(I, id(i, j)); push!(J, id(i, j - 1)); push!(V, T(1 / hy^2)))
    end
    sparse(I, J, V, nx * ny, nx * ny)
end

"""te_modes(eps, hx, hy, λ; nmodes = 1, nshift = nothing, tol = 1e-12) -> (neff::Vector{ComplexF64}, fields::Vector{Matrix})
Shift-invert subspace iteration on te_operator with σ = (k0 nshift)² (default: the largest Re n of the grid, so the
fundamental comes first). Eigenvalues are ordered by distance to σ. Fields are normalised to max |Ex| = 1 (real-positive
at the maximum)."""
function te_modes(eps::AbstractMatrix, hx, hy, λ; nmodes::Int = 1, nshift = nothing, tol = 1e-12, maxit = 400)
    k0 = 2π / λ
    A = te_operator(eps, hx, hy, k0)
    ns = nshift === nothing ? maximum(real.(sqrt.(complex.(eps)))) : nshift
    σ = (k0 * ns)^2
    F = lu(A - σ * I)
    N = size(A, 1); p = nmodes + 3
    rng = MersenneTwister(7)
    X = randn(rng, ComplexF64, N, p)
    vals = zeros(ComplexF64, p); old = fill(complex(Inf), nmodes)
    for it in 1:maxit
        Y = F \ X
        Q = Matrix(qr(Y).Q)[:, 1:p]
        B = Q' * (A * Q)
        ev = eigen(B)
        perm = sortperm(abs.(ev.values .- σ))
        vals = ev.values[perm]; X = Q * ev.vectors[:, perm]
        maximum(abs.(vals[1:nmodes] .- old) ./ abs.(vals[1:nmodes])) < tol && break
        old = vals[1:nmodes]
    end
    nx, ny = size(eps)
    fields = Matrix{ComplexF64}[]
    for k in 1:nmodes
        E = reshape(X[:, k], nx, ny); m = argmax(abs.(E)); E ./= E[m]
        push!(fields, E)
    end
    sqrt.(vals[1:nmodes]) ./ k0, fields
end

"Fraction of Σ|E|² on the nodes where mask is true."
power_fraction(E, mask) = sum(abs2.(E)[mask]) / sum(abs2, E)
"Kerr effective area (um²) of the material in mask: (Σ|E|² dA)² / Σ_mask |E|⁴ dA."
aeff_kerr(E, mask, hx, hy) = (sum(abs2, E) * hx * hy)^2 / (sum(abs2.(E)[mask] .^ 2) * hx * hy)
"""inv_aovl(E1, E2, mask, hx, hy): SHG overlap 1/A_ovl (1/um²) = |Σ_mask E1² E2*|² dA² / ((Σ|E1|² dA)² Σ|E2|² dA), with the
FF field E1 and SH field E2 on the same grid."""
inv_aovl(E1, E2, mask, hx, hy) = abs2(sum((E1 .^ 2 .* conj.(E2))[mask]) * hx * hy) /
                                  ((sum(abs2, E1) * hx * hy)^2 * sum(abs2, E2) * hx * hy)

# ================================================================ 1D scalar slab modes (side-view FDTD grid)
"""slab_modes(epsv, h, λ; nmodes = 1) -> (neff, Ψ): scalar (Ez) modes of ψ'' + k0² ε ψ = β² ψ (2nd-order FD, Dirichlet),
largest β first, columns normalised to Σ ψ² h = 1 with the largest lobe positive."""
function slab_modes(epsv::AbstractVector{<:Real}, h, λ; nmodes::Int = 1)
    k0 = 2π / λ; n = length(epsv)
    S = SymTridiagonal(-2 / h^2 .+ k0^2 .* epsv, fill(1 / h^2, n - 1))
    ev = eigen(S, n-nmodes+1:n)
    perm = sortperm(ev.values; rev = true)
    β2 = ev.values[perm]; Ψ = ev.vectors[:, perm] ./ sqrt(h)
    for k in 1:nmodes
        Ψ[argmax(abs.(Ψ[:, k])), k] < 0 && (Ψ[:, k] .*= -1)
    end
    sqrt.(complex.(β2)) ./ k0, Ψ
end

# ================================================================ electrostatics
"""electrostatic(epsx, epsy, tag, volts, hx, hy) -> φ: 2D Laplace ∇·(ε∇φ) = 0 with diagonal anisotropic ε (epsx for
x-faces, epsy for y-faces, harmonic face means), nodes with tag[i,j] = t > 0 held at volts[t], zero-flux outer box."""
function electrostatic(epsx::AbstractMatrix, epsy::AbstractMatrix, tag::AbstractMatrix{Int}, volts, hx, hy)
    nx, ny = size(epsx)
    free = tag .== 0
    num = zeros(Int, nx, ny); num[free] = 1:count(free)
    I = Int[]; J = Int[]; V = Float64[]; b = zeros(count(free))
    hm(a, c) = 2a * c / (a + c)
    for j in 1:ny, i in 1:nx
        free[i, j] || continue
        r = num[i, j]; d = 0.0
        for (ii, jj, ex, hh) in ((i + 1, j, true, hx), (i - 1, j, true, hx), (i, j + 1, false, hy), (i, j - 1, false, hy))
            (1 <= ii <= nx && 1 <= jj <= ny) || continue
            e = ex ? epsx : epsy
            w = (free[ii, jj] ? hm(e[i, j], e[ii, jj]) : e[i, j]) / hh^2   # face next to a conductor: the dielectric's ε
            d += w
            if free[ii, jj]
                push!(I, r); push!(J, num[ii, jj]); push!(V, -w)
            else
                b[r] += w * volts[tag[ii, jj]]
            end
        end
        push!(I, r); push!(J, r); push!(V, d)
    end
    x = sparse(I, J, V, length(b), length(b)) \ b
    φ = zeros(nx, ny)
    φ[free] = x
    for j in 1:ny, i in 1:nx
        free[i, j] || (φ[i, j] = volts[tag[i, j]])
    end
    φ
end
"""Capacitance per unit length (F/m) from the field energy, C = 2W/V² (V = applied voltage difference); pass the electrode
`tag` used in electrostatic so the faces next to conductors use the same ε as the solve."""
function capacitance(φ, epsx, epsy, hx, hy, V; tag = nothing)
    nx, ny = size(φ); W = 0.0
    hm(a, c) = 2a * c / (a + c)
    fe(e, i, j, ii, jj) = tag === nothing ? hm(e[i, j], e[ii, jj]) : tag[i, j] != 0 ? e[ii, jj] : tag[ii, jj] != 0 ? e[i, j] :
                                                 hm(e[i, j], e[ii, jj])
    for j in 1:ny, i in 1:nx-1
        W += fe(epsx, i, j, i + 1, j) * (φ[i+1, j] - φ[i, j])^2 * hy / hx
    end
    for j in 1:ny-1, i in 1:nx
        W += fe(epsy, i, j, i, j + 1) * (φ[i, j+1] - φ[i, j])^2 * hx / hy
    end
    W *= EPS0 / 2                                     # J/m (φ in V; hx, hy cancel in the 2D sum)
    2W / V^2
end
"Field (Ex, Ey) in V/um from φ (V) by central differences (one-sided at the box edges)."
function efield(φ, hx, hy)
    nx, ny = size(φ); Ex = zeros(nx, ny); Ey = zeros(nx, ny)
    for j in 1:ny, i in 1:nx
        Ex[i, j] = -(φ[min(i + 1, nx), j] - φ[max(i - 1, 1), j]) / ((min(i + 1, nx) - max(i - 1, 1)) * hx)
        Ey[i, j] = -(φ[i, min(j + 1, ny)] - φ[i, max(j - 1, 1)]) / ((min(j + 1, ny) - max(j - 1, 1)) * hy)
    end
    Ex, Ey
end

# ================================================================ electro-optics
"""eo_overlap(Eopt, Erf_x, lnmask, V, g): Γ = (g/V) Σ_LN Erf_x |Eopt|² / Σ |Eopt|² (Erf in V/um, g in um), the
normalised overlap of the RF field along the c-axis with the optical intensity (Wang et al. 2018 convention)."""
eo_overlap(Eopt, Erf_x, lnmask, V, g) = g / V * sum((Erf_x .* abs2.(Eopt))[lnmask]) / sum(abs2, Eopt)
"""vpil_pushpull(λ, g, Γ; ne, r33 = R33) -> Vπ·L (V·cm) of a push-pull MZI (both arms, opposite fields, gap g each):
Vπ L = λ g / (2 ne³ r33 Γ). Single-arm Vπ L is twice this."""
vpil_pushpull(λ, g, Γ; ne = n_ln(λ, :e), r33 = R33) = λ * 1e-6 * g * 1e-6 / (2 * ne^3 * r33 * Γ) * 100

# ================================================================ MZI
coupler(κ) = [sqrt(1 - κ) im*sqrt(κ); im*sqrt(κ) sqrt(1 - κ)]
"""mzi(κ1, κ2, φ; t2 = 1.0) -> (T_bar, T_cross): input port 1, power couplings κ1, κ2, arm-2 field transmission t2·e^{iφ}
relative to arm 1."""
function mzi(κ1, κ2, φ; t2 = 1.0)
    o = coupler(κ2) * Diagonal([1.0 + 0im, t2 * cis(φ)]) * coupler(κ1) * [1.0 + 0im, 0.0]
    abs2(o[1]), abs2(o[2])
end
"""mzi_extinction(κ1, κ2; t2) -> (ER_bar_dB, ER_cross_dB, worst_crosstalk_dB): max/min of each port over φ, and the
larger of the two leakages (unwanted-port power over total) at the two switch states."""
function mzi_extinction(κ1, κ2; t2 = 1.0, n = 20001)
    φs = range(0, 2π; length = n)
    Tb = [mzi(κ1, κ2, φ; t2)[1] for φ in φs]; Tc = [mzi(κ1, κ2, φ; t2)[2] for φ in φs]
    ib = argmin(Tb); ic = argmin(Tc)
    xt_cross_state = Tb[ib] / (Tb[ib] + Tc[ib]); xt_bar_state = Tc[ic] / (Tb[ic] + Tc[ic])
    10log10(maximum(Tb) / max(minimum(Tb), 1e-300)), 10log10(maximum(Tc) / max(minimum(Tc), 1e-300)),
    10log10(max(xt_cross_state, xt_bar_state, 1e-300))
end

# ================================================================ travelling-wave EO response
"""eo_response(f_GHz, L_cm, Δn; α0 = 0.0) -> |H(f)| of a travelling-wave modulator, |H(0)| = 1:
H = (1 − e^{−αL + iu})/(αL − iu), u = 2π f Δn L / c (walk-off), α = α0 √f_GHz dB/cm (electrode loss, field)."""
function eo_response(f_GHz, L_cm, Δn; α0 = 0.0)
    f_GHz == 0 && return 1.0
    u = 2π * f_GHz * 1e9 * Δn * L_cm * 1e-2 / C0
    a = α0 * sqrt(f_GHz) * L_cm / (20 / log(10))       # dB -> Np (field)
    z = a - im * u
    abs(z) < 1e-12 ? 1.0 : abs((1 - exp(-z)) / z)
end
"3-dB EO bandwidth (GHz): |H|² = 1/2 (EO S21 −3 dB) by bisection."
function f3db(L_cm, Δn; α0 = 0.0, fmax = 1e4)
    g(f) = eo_response(f, L_cm, Δn; α0)^2 - 0.5
    g(fmax) > 0 && return Inf
    a, b = 1e-6, fmax
    for _ in 1:200
        c = (a + b) / 2; g(c) > 0 ? (a = c) : (b = c)
    end
    (a + b) / 2
end

# ================================================================ SiN -> TFLN dual taper (side view, lateral EIM)
"Lateral effective index of a strip of width w (core n, cladding nc): symmetric TM slab (E normal to the side walls)."
lateral_index(n, nc, w, λ) = w <= 0 ? nc : (r = slab_neff(n, nc, nc, w, λ; pol = :TM); isnan(r) ? nc : r)

"""Dual-taper SiN -> TFLN coupler (all um). Vertical stack: SiN [0, t_sin], SiO2 bond gap, LN strip [t_sin+gap, +t_ln],
SiO2 above and below. Along y: input (SiN w_sin0, LN w_ln_tip) for Lin, linear taper of both widths over L (SiN to
w_sin_tip, LN to w_ln), then output Lout with LN at w_ln and no SiN. Lateral offset is handled by lz_transfer only."""
Base.@kwdef struct TaperSpec
    λ::Float64 = 1.55
    t_sin::Float64 = 0.4; gap::Float64 = 0.1; t_ln::Float64 = 0.6
    w_sin0::Float64 = 1.5; w_sin_tip::Float64 = 0.15
    w_ln_tip::Float64 = 0.15; w_ln::Float64 = 1.2
    L::Float64 = 50.0; Lin::Float64 = 4.0; Lout::Float64 = 6.0
    xlo::Float64 = -2.0; xhi::Float64 = 3.2
end
"Widths (SiN, LN) at propagation coordinate y (y = 0 at the start of the taper)."
function taper_widths(s::TaperSpec, y)
    y >= s.L && return (0.0, s.w_ln)
    u = clamp(y / s.L, 0.0, 1.0)
    (s.w_sin0 + (s.w_sin_tip - s.w_sin0) * u, s.w_ln_tip + (s.w_ln - s.w_ln_tip) * u)
end
"""taper_stack(s, xs, y): cell-averaged ε(x) of the side-view stack at y (Ez ∥ layers: arithmetic mean is exact
for the cell-averaged constitutive law)."""
function taper_stack(s::TaperSpec, xs, y)
    ws, wl = taper_widths(s, y)
    ns = n_sio2(s.λ)
    e_sin = lateral_index(n_sin(s.λ), ns, ws, s.λ)^2; e_ln = lateral_index(n_ln(s.λ, :e), ns, wl, s.λ)^2
    layers = ((0.0, s.t_sin, e_sin), (s.t_sin + s.gap, s.t_sin + s.gap + s.t_ln, e_ln))
    h = xs[2] - xs[1]
    map(xs) do x
        a = x - h / 2; b = x + h / 2; e = ns^2 * h
        for (l1, l2, el) in layers
            o = max(0.0, min(b, l2) - max(a, l1)); e += (el - ns^2) * o
        end
        e / h
    end
end

"""taper_eme(s, xs; dy = 0.1, nmodes = 24) -> (η_LN, η_total): forward local-mode expansion (eigenmode stepping without
reflections). Launches the fundamental mode of the input stack, steps b ← O(y→y+dy)·diag(e^{iβ dy})·b with the overlap
matrix O of the local mode sets (Σψψ h, unitary up to truncation), and returns the power in the fundamental output mode
and in all retained modes."""
function taper_eme(s::TaperSpec, xs; dy = 0.1, nmodes::Int = 24, y0 = -1.0, y1 = nothing)
    h = xs[2] - xs[1]; k0 = 2π / s.λ
    y1 === nothing && (y1 = s.L + s.Lout)
    ys = collect(y0:dy:y1)
    n0, Ψ0 = slab_modes(taper_stack(s, xs, ys[1]), h, s.λ; nmodes)
    b = zeros(ComplexF64, nmodes); b[1] = 1
    Ψold = Ψ0; nold = n0
    for k in 2:length(ys)
        nn, Ψ = slab_modes(taper_stack(s, xs, (ys[k-1] + ys[k]) / 2), h, s.λ; nmodes)
        for m in 1:nmodes                                   # sign continuity (no meaning for the result, cleaner phases)
            sum(Ψ[:, m] .* Ψold[:, m]) < 0 && (Ψ[:, m] .*= -1)
        end
        O = (Ψ' * Ψold) .* h
        b = O * (cis.(k0 .* real.(nold) .* dy) .* b)
        Ψold = Ψ; nold = nn
    end
    abs2(b[1]), sum(abs2, b)
end

"""taper_fdtd(s, h; scheme = :compact4, ref = false, npml = 20, nper = 12, ramp = 15, ng = 2.2, threads via CPU())
2D TM_z FDTD (Ez = on-chip TE) of the side-view dual taper on the MetaFD.FDTD2D solver (rows i = vertical x, columns
j = propagation y). A soft CW line source with the input-mode profile sits 1.5 um into the input section; the steady-state
DFT over the last `nper` periods at the output row (Lout − 2 um past the SiN tip end) is projected on the local modes.
ref = true replaces the structure with the y-invariant input section and projects on the input mode (normalisation).
Returns the modal power β|a|² (arbitrary units) of the fundamental output mode."""
function taper_fdtd(s::TaperSpec, h; scheme::Symbol = :compact4, ref::Bool = false, npml::Int = 20, nper::Int = 12,
                    ramp::Float64 = 15.0, ng::Float64 = 2.3, ystop = nothing)
    xs = collect(range(s.xlo, s.xhi; step = h)); nx = length(xs)
    ylo = -s.Lin; yhi = s.L + s.Lout
    ny = round(Int, (yhi - ylo) / h) + 1
    yc = [ylo + (j - 1) * h for j in 1:ny]
    eps = zeros(nx + 2npml, ny + 2npml, 1)
    pad(v) = vcat(fill(v[1], npml), v, fill(v[end], npml))
    cols = [pad(taper_stack(s, xs, ref ? -1.0 : y)) for y in yc]
    for j in 1:ny + 2npml
        eps[:, j, 1] = cols[clamp(j - npml, 1, ny)]
    end
    st = FDTD2D(CPU(), Float64, eps, h; scheme, periodic_x = false, npml_x = npml, npml_y = npml)
    xall = vcat([s.xlo - (npml - k + 1) * h for k in 1:npml], xs, [s.xhi + k * h for k in 1:npml])
    _, Ψin = slab_modes(eps[:, npml + 1, 1], h, s.λ; nmodes = 1)
    jsrc = npml + 1 + round(Int, 1.5 / h)
    yo = ystop === nothing ? s.L + s.Lout - 2.0 : ystop
    jout = npml + 1 + round(Int, (yo - ylo) / h)
    nout, Ψout = slab_modes(eps[:, jout, 1], h, s.λ; nmodes = 1)
    prof = Ψin[:, 1]
    f = 1 / s.λ; ω = 2π * f
    T_end = ramp * 2 + (yhi - ylo) * ng + nper / f
    nsteps = ceil(Int, T_end / st.dt); nwin = ceil(Int, nper / f / st.dt)
    acc = zeros(ComplexF64, size(eps, 1))
    for n in 1:nsteps
        t = st.t
        env = 0.5 * (1 + tanh((t - ramp) / (ramp / 4)))
        add_line_source!(st, prof, jsrc, env * sin(ω * t))
        step!(st)
        if n > nsteps - nwin
            acc .+= view(st.Ez, :, jout, 1) .* cis(ω * st.t) .* st.dt
        end
    end
    a = sum(acc .* Ψout[:, 1]) * h
    real(nout[1]) * abs2(a)
end

"""lz_transfer(κ, dδdz, ...) Landau-Zener adiabatic transfer: η = 1 − exp(−2π κ² / |dδ/dz|) for the two-level
crossing H = [δ/2 κ; κ −δ/2] swept at rate dδ/dz (κ in 1/um = half the minimum supermode splitting Δβ_min/2)."""
lz_transfer(κ, dδdz) = 1 - exp(-2π * κ^2 / abs(dδdz))

# ================================================================ fiber modes and overlaps
"""marcuse_w(λ; a = 4.1, NA = 0.12) -> mode-field radius w (um) of a step-index fiber, Marcuse (1977):
w/a = 0.65 + 1.619/V^1.5 + 2.879/V^6, V = 2π a NA / λ. Defaults: SMF-28-like 8.2 um core with the index-step NA 0.12
(Δ ≈ 0.34 %), which reproduces the datasheet MFD 9.2 / 10.4 um at 1310 / 1550 nm (the datasheet's 0.14 is a far-field NA)."""
marcuse_w(λ; a = 4.1, NA = 0.12) = (V = 2π * a * NA / λ; a * (0.65 + 1.619 / V^1.5 + 2.879 / V^6))
"""gauss_field(x, y, w0, z, λ, n): scalar Gaussian beam (waist w0 at z = 0) at distance z in a medium of index n,
centred at (0, 0) (complex, curvature and Gouy phase included)."""
function gauss_field(x, y, w0, z, λ, n)
    zR = π * w0^2 * n / λ; q = z - im * zR
    k = 2π * n / λ
    (-im * zR / q) * exp(im * k * (x^2 + y^2) / (2q))
end
"Normalised 2D overlap |∫∫ A B*|² / (∫∫|A|² ∫∫|B|²) of two fields on the same grid."
overlap2d(A, B) = abs2(sum(A .* conj.(B))) / (sum(abs2, A) * sum(abs2, B))
"Analytic power overlap per transverse axis of two Gaussian waists w1, w2 (same plane) offset by d: (2w1w2/(w1²+w2²)) e^{−2d²/(w1²+w2²)}."
gauss_overlap_1d(w1, w2, d = 0.0) = 2w1 * w2 / (w1^2 + w2^2) * exp(-2d^2 / (w1^2 + w2^2))

# ================================================================ nonlinear waveguide models
"""shg_eta0(λf, n1, n2, inv_a; d = D33) -> normalised SHG efficiency η0 (1/(W m²)):
η0 = 8π² d² /(ε0 c n1² n2 λf²) · (1/A_ovl), P2 = η0 P1² L² sinc²(ΔkL/2) (undepleted, perfect overlap model)."""
shg_eta0(λf, n1, n2, inv_a; d = D33) = 8π^2 * d^2 / (EPS0 * C0 * n1^2 * n2 * (λf * 1e-6)^2) * inv_a * 1e12

"""cmt_shg(P1, η0, Δk, L; nz) -> (z, A1, A2): power-normalised waveguide SHG coupled modes (|A|² in W, z in m)
dA2/dz = i√η0 A1² e^{iΔk z},  dA1/dz = i√η0 A2 A1* e^{−iΔk z},  Δk = 2β1 − β2 (1/m). RK4 on nz steps.
Conserves |A1|² + |A2|² (Manley-Rowe). For |Δk|L ≫ 1 the FF picks up the cascaded phase φ ≈ η0 P1 L / Δk."""
function cmt_shg(P1, η0, Δk, L; nz::Int = 20000)
    κ = sqrt(η0); h = L / nz
    rhs(z, a) = (im * κ * a[2] * conj(a[1]) * cis(-Δk * z), im * κ * a[1]^2 * cis(Δk * z))
    a = (complex(sqrt(P1)), 0.0im); zs = range(0, L; length = nz + 1)
    A1 = zeros(ComplexF64, nz + 1); A2 = similar(A1); A1[1] = a[1]; A2[1] = a[2]
    for k in 1:nz
        z = zs[k]
        k1 = rhs(z, a); k2 = rhs(z + h / 2, a .+ h / 2 .* k1); k3 = rhs(z + h / 2, a .+ h / 2 .* k2); k4 = rhs(z + h, a .+ h .* k3)
        a = a .+ h / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
        A1[k+1] = a[1]; A2[k+1] = a[2]
    end
    collect(zs), A1, A2
end

"""cmt_kerr_tpa(P0, L; γ, βtpa, aeff, α = 0, σfca = 1.45e-21, τ = 1e-9, λ = 1.55, nz) -> (P_out, φ_NL)
CW power and nonlinear phase through a waveguide of length L (m): dP/dz = −αP − (βtpa/aeff) P² − σ N P,
dφ/dz = γ P (+ FCD neglected), N = βtpa τ P²/(2 hν aeff²) (steady-state TPA carriers). Units SI (aeff m², βtpa m/W)."""
function cmt_kerr_tpa(P0, L; γ, βtpa = 0.0, aeff = 1e-12, α = 0.0, σfca = 1.45e-21, τ = 1e-9, λ = 1.55, nz::Int = 20000)
    hν = HPL * C0 / (λ * 1e-6); h = L / nz
    dP(P) = -α * P - βtpa / aeff * P^2 - σfca * (βtpa * τ * P^2 / (2hν * aeff^2)) * P
    P = P0; φ = 0.0
    for _ in 1:nz
        k1 = dP(P); k2 = dP(P + h / 2 * k1); k3 = dP(P + h / 2 * k2); k4 = dP(P + h * k3)
        Pn = P + h / 6 * (k1 + 2k2 + 2k3 + k4)
        φ += γ * h * (P + Pn) / 2                     # trapezoid (error O(h²), h = L/nz)
        P = Pn
    end
    P, φ
end

"""svea_chi2(A1, ω, n1, n2, n0, χ2, χ3, L; nz) -> (z, a1, a2): plane-wave SVEA coupled modes of the normalised FDTD model
(c = ε0 = 1, D = εE + χ2 E² + χ3 E³, E = Re[a1 e^{i(k1z−ωt)} + a2 e^{i(k2z−2ωt)}]):
  da2/dz = i ω/n2 · (χ2/2) a1² e^{iΔkz} + i(3ω/(4n2))χ3(2|a1|² + |a2|²)a2
  da1/dz = i ω/(2n1) · [χ2 a2 a1* e^{−iΔkz} + 2χ2 E_dc a1 + (3/4)χ3(|a1|² + 2|a2|²)a1],
E_dc = −dc·χ2(|a1|² + |a2|²)/(2 n0²) the rectified static field, n0² the static ε. In a 1D CW steady state a static
transverse E cannot be non-uniform (∂z E = −∂t H = 0, E → 0 in the PML), so E_dc = 0 (dc = 0, default) and the rectified
polarisation is carried by D_dc = χ2⟨E²⟩; dc = 1 is the opposite (D_dc = 0, clamped) limit. Δk = 2k1 − k2. RK4.
nonsvea = true adds the SH generated by the backward-going half of the 1D Green's function, which co-propagates with the
driven wave: a2_loc = −(2ω)²(χ2/2)a1² e^{iΔkz} / (2k2(2k1 + k2)). It raises the cascaded phase by 2k2/(2k1 + k2) − 1 ≈ 4 %
for the TFLN-like model (SVEA alone keeps only the forward half); a2 returned includes it."""
function svea_chi2(A1, ω, n1, n2, n0, χ2, χ3, L; nz::Int = 20000, dc::Real = 0.0, nonsvea::Bool = true)
    Δk = 2ω * n1 - 2ω * n2; h = L / nz
    kSH = 2ω * n2; Kd = 2ω * n1                      # (names distinct from the RK4 stages k1..k4 below)
    loc(z, a) = nonsvea ? -(2ω)^2 * (χ2 / 2) * a[1]^2 * cis(Δk * z) / (2kSH * (Kd + kSH)) : 0.0im
    function rhs(z, a)
        Edc = -dc * χ2 * (abs2(a[1]) + abs2(a[2])) / (2n0^2)
        sh = a[2] + loc(z, a)
        (im * ω / (2n1) * (χ2 * sh * conj(a[1]) * cis(-Δk * z) + 2χ2 * Edc * a[1] + 0.75χ3 * (abs2(a[1]) + 2abs2(a[2])) * a[1]),
         im * ω / n2 * (χ2 / 2 * a[1]^2 * cis(Δk * z)) + im * 3ω / (4n2) * χ3 * (2abs2(a[1]) + abs2(a[2])) * a[2])
    end
    a = (complex(A1), 0.0im); zs = range(0, L; length = nz + 1)
    a1 = zeros(ComplexF64, nz + 1); a2 = similar(a1); a1[1] = a[1]
    for k in 1:nz
        z = zs[k]
        k1 = rhs(z, a); k2 = rhs(z + h / 2, a .+ h / 2 .* k1); k3 = rhs(z + h / 2, a .+ h / 2 .* k2); k4 = rhs(z + h, a .+ h .* k3)
        a = a .+ h / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
        a1[k+1] = a[1]; a2[k+1] = a[2] + loc(zs[k+1], a)
    end
    collect(zs), a1, a2
end

"""lorentz_fit2(n1, λ1, n2, λ2; λ0 = 0.25) -> (eps_inf, Δε, ω0): one-pole Lorentz ε(ω) = eps_inf + Δε ω0²/(ω0² − ω²)
(normalised ω = 2π/λ) through (λ1, n1²) and (λ2, n2²) with the pole fixed at λ0 (an effective-waveguide 1D medium).
Waveguide dispersion is strong, so the pole sits close (0.45 um, still above 3ω for λ1 = 1.55); eps_inf must stay ≥ 1
(a negative eps_inf makes the constitutive law non-monotone and the FDTD unstable)."""
function lorentz_fit2(n1, λ1, n2, λ2; λ0 = 0.45)
    ω0 = 2π / λ0; g(λ) = ω0^2 / (ω0^2 - (2π / λ)^2)
    Δε = (n2^2 - n1^2) / (g(λ2) - g(λ1)); einf = n1^2 - Δε * g(λ1)
    einf >= 1 || error("lorentz_fit2: eps_inf = $(einf) < 1; move the pole λ0 closer")
    einf, Δε, ω0
end
# ================================================================ 1D time-domain drivers (MetaFD.NLMaxwell1D, compact-4 or Yee)
"""arm_phase_1d(n, L; scheme = :compact4, ppw = 15, λ = 1.55, nbg = 1.9) -> complex CW amplitude 2 um behind an arm of
index n and length L (um) embedded in a background nbg (h = λ/(nbg ppw), so keep n ≲ nbg), and the discrete arm length
L_h = (number of arm nodes)·h. The Pockels phase angle(a(n + Δn)/a(n)) is to be compared with 2π Δn L_h / λ."""
function arm_phase_1d(n, L; scheme::Symbol = :compact4, ppw = 15, λ = 1.55, nbg = 2.0)
    h = λ / nbg / ppw                # same grid for every n: the phase DIFFERENCE then cancels the background dispersion error
    npml = 40; z1 = 4.0; Ltot = z1 + L + 4.0
    N = round(Int, Ltot / h) + 2npml; zs = [(i - 1 - npml) * h for i in 1:N]
    mats = [Material(name = "bg", eps_inf = nbg^2), Material(name = "arm", eps_inf = n^2)]
    mat = [z1 <= z <= z1 + L ? 2 : 1 for z in zs]
    st = NLMaxwell1D(N, h, mats, mat; scheme, npml)
    isrc = argmin(abs.(zs .- 1.0)); ipr = argmin(abs.(zs .- (z1 + L + 2.0)))
    ω = 2π / λ; ramp = 15.0; nper = 10
    T = 2ramp + Ltot * max(n, nbg) * 1.5 + nper * λ; nst = ceil(Int, T / st.dt); nw = ceil(Int, nper * λ / st.dt)
    a = 0.0im
    for k in 1:nst
        t = st.t; env = 0.5 * (1 + tanh((t - ramp) / (ramp / 4)))
        MetaFD.step!(st; src = (isrc, env * sin(ω * t) / h))
        kk = k - (nst - nw)                                     # Hann window: suppresses the e^{+iωt} image leaking into the
        kk > 0 && (a += sin(π * kk / nw)^2 * st.E[ipr] * cis(ω * st.t))   # DFT of a non-integer number of periods
    end
    a, count(==(2), mat) * h          # amplitude and the discrete arm length (nodes × h; the interfaces sit at half nodes)
end

"""nl1d(; scheme, χ2, χ3, n1, n2, λ = 1.55, Lnl = 60, ppw = 24, A = 1, kerr, settle = 150, nprobe = 31)
1D χ2/χ3 FDTD (MetaFD.NLMaxwell1D) of an effective-waveguide medium: one Lorentz pole through (λ, n1) and (λ/2, n2)
(lorentz_fit2), linear everywhere, nonlinear on [0, Lnl]; CW at λ with |a1| ≈ A. Returns probe positions dz (um from the
start of the nonlinear region), complex FF / SH amplitudes a1, a2 (E = Re[a e^{−iωt}]), the static index n0, Newton failures.
`settle` adds time after the transit so that the rectified (DC) transient leaves the probes (see svea_chi2, dc)."""
function nl1d(; scheme::Symbol = :compact4, χ2 = 0.05, χ3 = 0.0, n1, n2, λ = 1.55, Lnl = 60.0, ppw = 24, A = 1.0,
              kerr::Symbol = :pointwise, settle = 150.0, nprobe::Int = 31)
    einf, Δε, ω0 = lorentz_fit2(n1, λ, n2, λ / 2); ω = 2π / λ
    h = λ / 2 / n2 / ppw; npml = 60; z0src = 6.0; znl = 10.0; Ltot = znl + Lnl + 6.0
    N = round(Int, Ltot / h) + 2npml; zs = [(i - 1 - npml) * h for i in 1:N]
    ml = Material(name = "lin", eps_inf = einf, poles = [lorentz(Δε, ω0)])
    mn = Material(name = "nl", eps_inf = einf, poles = [lorentz(Δε, ω0)], chi2 = χ2, chi3 = χ3)
    st = NLMaxwell1D(N, h, [ml, mn], [znl <= z <= znl + Lnl ? 2 : 1 for z in zs]; scheme, npml, kerr)
    isrc = argmin(abs.(zs .- z0src)); dz = range(0, Lnl; length = nprobe); pr = [argmin(abs.(zs .- (znl + d))) for d in dz]
    ramp = 20.0; nper = 10; T = 2ramp + Ltot * 2.4 + nper * λ + settle
    nst = ceil(Int, T / st.dt); nw = ceil(Int, nper * λ / st.dt)
    a1 = zeros(ComplexF64, nprobe); a2 = similar(a1)
    for k in 1:nst
        t = st.t; env = 0.5 * (1 + tanh((t - ramp) / (ramp / 4)))
        MetaFD.step!(st; src = (isrc, 2n1 * A * env * sin(ω * t) / h))
        if k > nst - nw
            for (p, i) in enumerate(pr); a1[p] += st.E[i] * cis(ω * st.t); a2[p] += st.E[i] * cis(2ω * st.t); end
        end
    end
    (dz = collect(dz), a1 = a1 .* (2 / nw), a2 = a2 .* (2 / nw), n0 = sqrt(einf + Δε), fails = st.newton_fail)
end
end # module
