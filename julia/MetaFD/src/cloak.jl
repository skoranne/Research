# Cloak: exact multilayer Mie theory for scattering-cancellation and mantle cloaks (add-on file, not part of MetaFD).
#
#   include("src/cloak.jl"); using .Cloak
#
# Self-contained (LinearAlgebra only, no SpecialFunctions) so that the studio server (gui project) can load it; the core
# tests (test/t_cloak.jl) check every special function against SpecialFunctions.jl.
#
# Units and conventions: lengths in µm, k0 = 2π/λ, c = ε0 = μ0 = 1, impedances normalised by η0 = 376.73 Ω,
# time dependence e^{-iωt} (Im ε > 0 = loss). Engineering surface impedances (e^{+jωt}) Z = R + jX are converted with
# Z(e^{-iωt}) = R − iX, so X > 0 is inductive and X < 0 capacitive in both pages and papers.
#
# Cylinder (infinite, axis z, normal incidence along +x):
#   TM ("E ∥ axis", Ez):  ψ = Ez,  boundary terms ψ and (1/μ)∂rψ  (H_φ = i/(k0 μ) ∂r Ez)
#   TE ("H ∥ axis", Hz):  ψ = Hz,  boundary terms ψ and (1/ε)∂rψ  (E_φ = −i/(k0 ε) ∂r Hz)
#   outside: ψ = Σ_n i^n [J_n(k r) + c_n H¹_n(k r)] e^{inφ},  c_{−n} = c_n,  k = k0 √ε_b
#   σ_sca = (4/k) Σ_n |c_n|²,  σ_ext = −(4/k) Re Σ_n c_n  (optical theorem),  σ_abs = σ_ext − σ_sca   [µm per unit length]
#   bistatic width σ(φ) = (4/k) |Σ_n c_n e^{inφ}|²;  Σ_n runs over −N..N, i.e. c_0 + 2 Σ_{n≥1}.
#   Surface impedance sheet at an interface (mantle cloak, Alù 2009): admittance Y_s = 1/Z_s (normalised), J_s = Y_s E_t:
#     TM: ψ_out = ψ_in,  i/k0 [(1/μ_o)∂ψ_out − (1/μ_i)∂ψ_in] = Y_s ψ           (J_z = ΔH_φ)
#     TE: (1/ε_o)∂ψ_out = (1/ε_i)∂ψ_in,  ψ_out − ψ_in = Y_s (i/k0)(1/ε_o)∂ψ_out  (J_φ = −ΔH_z)
# Sphere (Bohren & Huffman ch. 4/8, Riccati functions ψ_n = z j_n, ξ_n = z h¹_n): outside u = ψ_n(kr) − a_n ξ_n(kr) for the
#   electric (TM) and − b_n ξ_n for the magnetic (TE) multipoles; electric: u and u'/ε continuous, magnetic: u and u'/μ.
#   σ_sca = 2π/k² Σ (2n+1)(|a_n|²+|b_n|²),  σ_ext = 2π/k² Σ (2n+1) Re(a_n+b_n)   [µm²]
module Cloak

using LinearAlgebra

export besselj_seq, bessely_seq, hankel1_seq, sph_jy_seq, sph_h1_seq,
       CylLayer, cyl_coeffs, cyl_cross, cyl_farfield, cyl_field, cyl_flux_check,
       sph_coeffs, sph_cross, nmax_wiscombe,
       qs_cyl_shell_gamma, qs_cyl_shell_eps, qs_sph_shell_gamma, qs_sph_resonance_gamma, qs_mantle_X,
       qs_cyl_c, material_eps, rakic_eps, drude_eps, ETA0, TO_reduced, to_cyl_coeffs

const ETA0 = 376.730313668

# ===================================================================== Bessel functions of integer order, complex argument
"""
    besselj_seq(nmax, z) -> J[1:nmax+1] = J_0..J_nmax (z complex)

Miller backward recurrence normalised by e^{∓iz} = J_0 + 2 Σ_k (∓i)^k J_k (the sign chosen so that |e^{∓iz}| ≥ 1, i.e.
no cancellation for Im z ≠ 0). Accurate to a few ulp × |z| for |z| ≲ 100.
"""
function besselj_seq(nmax::Integer, z::Number)
    z = ComplexF64(z)
    J = zeros(ComplexF64, nmax + 1)
    if z == 0
        J[1] = 1; return J
    end
    az = abs(z)
    M = max(nmax, ceil(Int, az)) + 20 + ceil(Int, sqrt(40 * max(nmax, az) + 1))
    M += isodd(M)
    s = imag(z) >= 0 ? -im : im                 # e^{−iz} = J0 + 2Σ(−i)^k J_k if Im z ≥ 0, else e^{+iz} with +i
    jp1 = 0.0im; jk = 1e-300 + 0.0im
    nrm = 0.0im
    big = 1e250
    for k in M:-1:1
        k <= nmax && (J[k+1] = jk)                # jk = unnormalised J_k
        nrm += 2 * s^k * jk
        jm1 = (2k / z) * jk - jp1
        jp1 = jk; jk = jm1
        if abs(jk) > big
            jk /= big; jp1 /= big; nrm /= big; J ./= big
        end
    end
    J[1] = jk
    nrm += jk
    f = (s == -im ? exp(-im * z) : exp(im * z)) / nrm
    J .*= f
    J
end

const EULER_GAMMA = 0.57721566490153286061

"""
    bessely_seq(nmax, z, J) -> Y[1:nmax+1]

Y_0 and Y_1 from Neumann's series over the J_k of `besselj_seq` (which must hold orders ≥ the series length; use
`hankel1_seq`), then upward recurrence (stable for Y). z ≠ 0, principal branch of log.
"""
function bessely_seq(nmax::Integer, z::Number)
    z = ComplexF64(z)
    az = abs(z)
    K = max(nmax + 1, ceil(Int, az) + 30 + ceil(Int, sqrt(40az + 1)))
    Jl = besselj_seq(2K + 2, z)
    L = log(z / 2) + EULER_GAMMA
    s0 = 0.0im; s1 = 0.0im
    for k in 1:K
        sg = isodd(k) ? -1 : 1
        s0 += sg * Jl[2k+1] / k
        s1 += sg * (Jl[2k] - Jl[2k+2]) / k
    end
    Y = zeros(ComplexF64, nmax + 1)
    Y[1] = (2 / π) * (L * Jl[1] - 2s0)
    nmax >= 1 || return Y
    Y[2] = (2 / π) * (L * Jl[2] - Jl[1] / z + s1)
    for n in 1:nmax-1
        Y[n+2] = (2n / z) * Y[n+1] - Y[n]
    end
    Y
end

"""
    hankel1_seq(nmax, z) -> H¹_0..H¹_nmax

For Im z > 1 (inside lossy / plasmonic layers, where H¹ is exponentially smaller than J and Y and J + iY cancels
catastrophically) H¹_0, H¹_1 come from the integral H¹_ν(z) = (2/(iπ)) e^{−iνπ/2} ∫_0^∞ e^{iz cosh t} cosh(νt) dt
(trapezoid rule, spectrally accurate for this even analytic integrand) and the stable upward recurrence; otherwise J + iY.
"""
function hankel1_seq(nmax::Integer, z::Number)
    z = ComplexF64(z)
    if imag(z) > 1
        T = acosh(50 / imag(z) + 1)
        h = min(0.01, 0.25 / (abs(z) * sinh(T) + 1))
        m = ceil(Int, T / h); h = T / m
        s0 = 0.5 * exp(im * z); s1 = s0
        for k in 1:m
            t = k * h; e = exp(im * z * cosh(t))
            s0 += e; s1 += e * cosh(t)
        end
        H = zeros(ComplexF64, nmax + 1)
        H[1] = 2 / (im * π) * s0 * h
        nmax >= 1 && (H[2] = 2 / (im * π) * (-im) * s1 * h)
        for n in 1:nmax-1
            H[n+2] = (2n / z) * H[n+1] - H[n]
        end
        return H
    end
    besselj_seq(nmax, z) .+ im .* bessely_seq(nmax, z)
end

"Spherical Hankel h¹_0..h¹_nmax from the closed forms of h¹_0, h¹_1 and upward recurrence (stable)."
function sph_h1_seq(nmax::Integer, z::Number)
    z = ComplexF64(z)
    h = zeros(ComplexF64, nmax + 1)
    e = exp(im * z)
    h[1] = -im * e / z
    nmax >= 1 && (h[2] = -e / z * (1 + im / z))
    for n in 1:nmax-1
        h[n+2] = ((2n + 1) / z) * h[n+1] - h[n]
    end
    h
end

"i^n for any integer n (exact)."
ipow(n::Integer) = (1.0 + 0im, 0.0 + 1im, -1.0 + 0im, 0.0 - 1im)[mod(n, 4)+1]

"Derivative of a cylinder function sequence F (F[n+1] = F_n): F'_n = (F_{n−1} − F_{n+1})/2, F_{−1} = −F_1. Needs length nmax+2."
dseq(F, n) = n == 0 ? -F[2] : (F[n] - F[n+2]) / 2

"""
    sph_jy_seq(nmax, z) -> (j, y) spherical Bessel j_0..j_nmax (Miller, normalised by j_0 or j_1) and y_0..y_nmax (upward).
"""
function sph_jy_seq(nmax::Integer, z::Number)
    z = ComplexF64(z)
    j = zeros(ComplexF64, nmax + 1); y = zeros(ComplexF64, nmax + 1)
    az = abs(z)
    M = max(nmax, ceil(Int, az)) + 20 + ceil(Int, sqrt(40 * max(nmax, az) + 1))
    jp1 = 0.0im; jk = 1e-300 + 0.0im
    big = 1e250
    for k in M:-1:1
        k <= nmax && (j[k+1] = jk)
        jm1 = ((2k + 1) / z) * jk - jp1
        jp1 = jk; jk = jm1
        if abs(jk) > big
            jk /= big; jp1 /= big
            j ./= big
        end
    end
    j[1] = jk
    # true j0, j1
    sz, cz = sin(z), cos(z)
    j0 = az < 1e-3 ? 1 - z^2 / 6 + z^4 / 120 : sz / z
    j1 = az < 0.5 ? z / 3 - z^3 / 30 + z^5 / 840 - z^7 / 45360 : (sz / z - cz) / z
    # after the loop jk = j_0 and jp1 = j_1 (unnormalised)
    f = abs(j0) >= abs(j1) ? j0 / jk : j1 / jp1
    j .*= f
    y[1] = -cz / z
    nmax >= 1 && (y[2] = -cz / z^2 - sz / z)
    for n in 1:nmax-1
        y[n+2] = ((2n + 1) / z) * y[n+1] - y[n]
    end
    j, y
end

"Wiscombe's series length for size parameter x (outermost radius)."
nmax_wiscombe(x) = ceil(Int, abs(x) + 4 * abs(x)^(1 / 3) + 2) + 2

# ===================================================================== materials
"Rakic et al., Appl. Opt. 37, 5271 (1998) Lorentz–Drude parameters (eV): ωp, [(f, ω, Γ)] (first = Drude), ε∞ = 1."
const RAKIC = Dict(
    "Au" => (9.03, [(0.760, 0.0, 0.053), (0.024, 0.415, 0.241), (0.010, 0.830, 0.345), (0.071, 2.969, 0.870),
                    (0.601, 4.304, 2.494), (4.384, 13.32, 2.214)]),
    "Ag" => (9.01, [(0.845, 0.0, 0.048), (0.065, 0.816, 3.886), (0.124, 4.481, 0.452), (0.011, 8.185, 0.065),
                    (0.840, 9.083, 0.916), (5.646, 20.29, 2.419)]))
const HC_EVUM = 1.23984193

"Rakic LD permittivity of `name` (\"Au\" or \"Ag\") at λ (µm), e^{-iωt}."
function rakic_eps(name::AbstractString, λ::Real)
    ωp, osc = RAKIC[name]
    E = HC_EVUM / λ
    ε = 1.0 + 0im
    for (k, (f, w, g)) in enumerate(osc)
        ε += k == 1 ? -f * ωp^2 / (E^2 + im * g * E) : f * ωp^2 / (w^2 - E^2 - im * g * E)
    end
    ε
end
"Drude ε(λ) = ε∞ − ωp²/(ω² + iγω), ωp and γ in eV."
drude_eps(λ, εinf, ωp, γ) = (E = HC_EVUM / λ; εinf - ωp^2 / (E^2 + im * γ * E))

"""
Material spec -> ε(λ). Accepts a number (constant ε), \"Au\"/\"Ag\" (Rakic LD), \"pec\" (returns `:pec`),
or a Dict with \"eps\" (re, im) / \"drude\" => (εinf, ωp_eV, γ_eV).
"""
function material_eps(m, λ)
    m isa Number && return ComplexF64(m)
    if m isa AbstractString
        s = lowercase(m)
        s == "pec" && return :pec
        s in ("au", "gold") && return rakic_eps("Au", λ)
        s in ("ag", "silver") && return rakic_eps("Ag", λ)
        s in ("air", "vacuum") && return 1.0 + 0im
        v = tryparse(Float64, s); v === nothing || return ComplexF64(v)
        error("unknown material $(m)")
    end
    if m isa AbstractDict
        haskey(m, "drude") && (d = m["drude"]; return drude_eps(λ, Float64(d[1]), Float64(d[2]), Float64(d[3])))
        if haskey(m, "eps")
            e = m["eps"]
            return e isa AbstractVector ? complex(Float64(e[1]), Float64(get(e, 2, 0.0))) : ComplexF64(e)
        end
        haskey(m, "re") && return complex(Float64(m["re"]), Float64(get(m, "im", 0.0)))
    end
    error("unknown material $(m)")
end

# ===================================================================== multilayer cylinder
"""
One cylinder layer: outer radius `r` (µm), permittivity `eps` (Complex or :pec for a PEC core), permeability `mu`,
and an optional surface admittance `Ys` (normalised to 1/η0; 0 = none) of a sheet ON its outer surface.
"""
struct CylLayer
    r::Float64
    eps::Union{ComplexF64,Symbol}
    mu::ComplexF64
    Ys::ComplexF64
end
CylLayer(r, eps; mu = 1.0, Ys = 0.0) = CylLayer(Float64(r), eps isa Symbol ? eps : ComplexF64(eps), ComplexF64(mu), ComplexF64(Ys))

"""
    cyl_coeffs(k0, layers, pol; eps_b = 1, nmax = nothing) -> c[1:N+1] (c_0..c_N)

Exact scattering coefficients of a multilayer circular cylinder (core = layers[1], may be PEC) for TM (Ez) or TE (Hz).
"""
function cyl_coeffs(k0::Real, layers::Vector{CylLayer}, pol::Symbol; eps_b::Real = 1.0, nmax = nothing)
    pol in (:TM, :TE) || error("pol must be :TM or :TE")
    L = length(layers)
    R = layers[end].r
    kb = k0 * sqrt(eps_b)
    N = nmax === nothing ? nmax_wiscombe(kb * R) : nmax
    pec = layers[1].eps === :pec
    # per-layer wavenumbers and "boundary weights" w = 1/μ (TM) or 1/ε (TE)
    kl = ComplexF64[]; wl = ComplexF64[]
    for (l, ly) in enumerate(layers)
        if ly.eps === :pec
            l == 1 || error("only the core may be PEC")
            push!(kl, 0); push!(wl, 0)
        else
            k = k0 * sqrt(ly.eps * ly.mu); imag(k) < 0 && (k = -k)
            push!(kl, k); push!(wl, pol === :TM ? 1 / ly.mu : 1 / ly.eps)
        end
    end
    wb = pol === :TM ? 1.0 : 1 / eps_b
    # Bessel tables: inner layer l at radii r_{l-1}, r_l
    tabJ = Dict{Tuple{Int,Int},Vector{ComplexF64}}(); tabY = Dict{Tuple{Int,Int},Vector{ComplexF64}}()
    for l in 1:L
        layers[l].eps === :pec && continue
        for (side, rr) in ((0, l == 1 ? 0.0 : layers[l-1].r), (1, layers[l].r))
            (l == 1 && side == 0) && continue
            z = kl[l] * rr
            tabJ[(l, side)] = besselj_seq(N + 1, z)
            (l > 1 || pec) && (tabY[(l, side)] = hankel1_seq(N + 1, z))
        end
    end
    JB = besselj_seq(N + 1, kb * R); YB = hankel1_seq(N + 1, kb * R); HB = YB
    c = zeros(ComplexF64, N + 1)
    # unknown layout: layer 1 (dielectric core): A1; layers l ≥ 2 (or l = 1... PEC core has none): A_l, B_l; outside: c
    first_l = pec ? 2 : 1
    nunk = (pec ? 0 : 1) + 2 * (L - 1) + 1
    for n in 0:N
        M = zeros(ComplexF64, nunk, nunk); rhs = zeros(ComplexF64, nunk)
        col(l, which) = l == 1 ? 1 : (pec ? 0 : 1) + 2(l - 2) + which      # which = 1 (J) or 2 (Y)
        cc = nunk
        # scale factors for the basis: J_l normalised at r_l, Y_l at r_{l-1}; outside H at R
        sJ(l) = (v = tabJ[(l, 1)][n+1]; v == 0 ? 1.0 + 0im : v)
        sY(l) = (v = tabY[(l, 0)][n+1]; v == 0 ? 1.0 + 0im : v)
        sH = HB[n+1]
        row = 0
        if pec
            # PEC core boundary at r_1 with the field of layer 2 (or outside if L == 1)
            row += 1
            if L == 1
                if pol === :TM
                    # J_n + c H_n = 0
                    M[row, cc] = HB[n+1] / sH; rhs[row] = -JB[n+1]
                else
                    M[row, cc] = dseq(HB, n) / sH; rhs[row] = -dseq(JB, n)
                end
            else
                Jt = tabJ[(2, 0)]; Yt = tabY[(2, 0)]
                if pol === :TM
                    M[row, col(2, 1)] = Jt[n+1] / sJ(2); M[row, col(2, 2)] = Yt[n+1] / sY(2)
                else
                    M[row, col(2, 1)] = dseq(Jt, n) / sJ(2); M[row, col(2, 2)] = dseq(Yt, n) / sY(2)
                end
            end
        end
        for l in first_l:L
            # interface at r_l between layer l (inside) and layer l+1 or the outside
            Ys = layers[l].Ys
            # inside values (ψ, ∂ψ/∂r) as linear forms
            vin = zeros(ComplexF64, nunk); din = zeros(ComplexF64, nunk)
            Jt = tabJ[(l, 1)]
            vin[col(l, 1)] += Jt[n+1] / sJ(l); din[col(l, 1)] += kl[l] * dseq(Jt, n) / sJ(l)
            if l > 1
                Yt = tabY[(l, 1)]
                vin[col(l, 2)] += Yt[n+1] / sY(l); din[col(l, 2)] += kl[l] * dseq(Yt, n) / sY(l)
            end
            vout = zeros(ComplexF64, nunk); dout = zeros(ComplexF64, nunk); v0 = 0.0im; d0 = 0.0im
            if l < L
                Jo = tabJ[(l + 1, 0)]; Yo = tabY[(l + 1, 0)]
                vout[col(l + 1, 1)] += Jo[n+1] / sJ(l + 1); dout[col(l + 1, 1)] += kl[l+1] * dseq(Jo, n) / sJ(l + 1)
                vout[col(l + 1, 2)] += Yo[n+1] / sY(l + 1); dout[col(l + 1, 2)] += kl[l+1] * dseq(Yo, n) / sY(l + 1)
                wo = wl[l+1]
            else
                vout[cc] += HB[n+1] / sH; dout[cc] += kb * dseq(HB, n) / sH
                v0 = JB[n+1]; d0 = kb * dseq(JB, n)
                wo = wb
            end
            wi = wl[l]
            if pol === :TM
                # ψ_out − ψ_in = 0;   i/k0 (wo ∂ψ_out − wi ∂ψ_in) − Ys ψ_out = 0
                row += 1; M[row, :] .= vout .- vin; rhs[row] = -v0
                row += 1; M[row, :] .= (im / k0) .* (wo .* dout .- wi .* din) .- Ys .* vout
                rhs[row] = -((im / k0) * wo * d0 - Ys * v0)
            else
                # wo ∂ψ_out − wi ∂ψ_in = 0;   ψ_out − ψ_in − Ys (i/k0) wo ∂ψ_out = 0
                row += 1; M[row, :] .= wo .* dout .- wi .* din; rhs[row] = -wo * d0
                row += 1; M[row, :] .= vout .- vin .- Ys * (im / k0) * wo .* dout
                rhs[row] = -(v0 - Ys * (im / k0) * wo * d0)
            end
        end
        row == nunk || error("internal: $(row) equations for $(nunk) unknowns")
        x = M \ rhs
        c[n+1] = x[cc] / sH
    end
    c
end

"(σ_sca, σ_ext, σ_abs) in µm per unit length from c_0..c_N, k = k0 √ε_b."
function cyl_cross(c::AbstractVector, k::Real)
    ss = abs2(c[1]) + 2 * sum(abs2, @view c[2:end]; init = 0.0)
    se = real(c[1]) + 2 * sum(real, @view c[2:end]; init = 0.0)
    (sca = 4 / k * ss, ext = -4 / k * se, abs = 4 / k * (-se - ss))
end
"Per-order scattering width contributions (µm): order 0 then the ±n pair."
cyl_order_sca(c, k) = [4 / k * (n == 0 ? 1 : 2) * abs2(c[n+1]) for n in 0:length(c)-1]

"Bistatic scattering width σ(φ) = (4/k)|Σ_n c_n e^{inφ}|² (µm); φ = 0 forward."
cyl_farfield(c, k, φs) = [4 / k * abs2(c[1] + 2 * sum(c[n+1] * cos(n * φ) for n in 1:length(c)-1; init = 0.0im)) for φ in φs]

"""
    cyl_field(k0, layers, pol, c_or_nothing, xs, ys; eps_b = 1, scattered = false) -> (ψ, Ex, Ey) matrices (length(xs) × length(ys))

Field series on a grid: ψ = Ez (TM) or Hz (TE), and the in-plane E (TE; for TM Ex = Ey = 0). Interior fields are found
from the same linear system (re-solved per order here). Unit incident amplitude (E for TM, H for TE).
"""
function cyl_field(k0::Real, layers::Vector{CylLayer}, pol::Symbol, xs, ys; eps_b::Real = 1.0, scattered::Bool = false,
                   nmax = nothing)
    L = length(layers); R = layers[end].r
    kb = k0 * sqrt(eps_b)
    # enough orders for the object AND for the incident plane wave at the farthest grid point
    rmax = maximum(hypot(x, y) for x in xs, y in ys)
    N = nmax === nothing ? max(nmax_wiscombe(kb * R), nmax_wiscombe(kb * rmax)) : nmax
    coef = cyl_all_coeffs(k0, layers, pol; eps_b = eps_b, N = N)     # per layer (A_n, B_n), outside c_n
    nx, ny = length(xs), length(ys)
    ψ = zeros(ComplexF64, nx, ny); Er = zeros(ComplexF64, nx, ny); Eφ = zeros(ComplexF64, nx, ny)
    Ex = zeros(ComplexF64, nx, ny); Ey = zeros(ComplexF64, nx, ny)
    for j in 1:ny, i in 1:nx
        x = xs[i]; y = ys[j]; r = hypot(x, y); φ = atan(y, x)
        l = findfirst(ly -> r <= ly.r, layers)
        if l === nothing
            z = kb * r; Jt = besselj_seq(N + 1, z); Yt = hankel1_seq(N + 1, z); Ht = Yt
            a = scattered ? zeros(ComplexF64, N + 1) : ones(ComplexF64, N + 1); b = coef.c
            F1, F2, kk, epsl = Jt, Ht, kb, eps_b + 0im
            lp = false
        else
            ly = layers[l]
            if ly.eps === :pec
                continue
            end
            kk = k0 * sqrt(ly.eps * ly.mu); imag(kk) < 0 && (kk = -kk)
            z = kk * r
            F1 = besselj_seq(N + 1, z); F2 = r > 0 ? hankel1_seq(N + 1, z) : zeros(ComplexF64, N + 2)
            a = coef.A[l]; b = coef.B[l]; epsl = ly.eps          # interior: always the total field
        end
        s = 0.0im; dr = 0.0im; dφ = 0.0im
        for n in -N:N
            m = abs(n)
            f = a[m+1] * F1[m+1] + b[m+1] * F2[m+1]
            fd = kk * (a[m+1] * dseq(F1, m) + b[m+1] * dseq(F2, m))
            sgn = n < 0 && isodd(m) ? -1 : 1           # J_{−m} = (−1)^m J_m, same for Y and H
            e = ipow(n) * cis(n * φ) * sgn
            s += e * f; dr += e * fd; dφ += im * n * e * f
        end
        ψ[i, j] = s
        if pol === :TE
            # E_r = (i/(k0 ε r)) ∂φ Hz,  E_φ = −(i/(k0 ε)) ∂r Hz
            er = r > 0 ? im / (k0 * epsl * r) * dφ : 0.0im
            eφ = -im / (k0 * epsl) * dr
            Ex[i, j] = er * cos(φ) - eφ * sin(φ); Ey[i, j] = er * sin(φ) + eφ * cos(φ)
        end
    end
    ψ, Ex, Ey
end

"All expansion coefficients: A[l], B[l] (vectors over n = 0..N) inside, c outside (same system as cyl_coeffs)."
function cyl_all_coeffs(k0, layers, pol; eps_b = 1.0, N)
    L = length(layers)
    c = cyl_coeffs(k0, layers, pol; eps_b = eps_b, nmax = N)
    # Recover the interior coefficients by marching inward from the outside field with the interface conditions
    # (2×2 solves per interface), which is exact and independent of the scaled global system.
    kb = k0 * sqrt(eps_b)
    A = [zeros(ComplexF64, N + 1) for _ in 1:L]; B = [zeros(ComplexF64, N + 1) for _ in 1:L]
    wb = pol === :TM ? 1.0 + 0im : 1 / (eps_b + 0im)
    for n in 0:N
        # outside (ψ, w∂ψ) at R
        R = layers[L].r
        JB = besselj_seq(n + 1, kb * R); YB = hankel1_seq(n + 1, kb * R); HB = YB
        ψo = JB[n+1] + c[n+1] * HB[n+1]
        do_ = kb * (dseq(JB, n) + c[n+1] * dseq(HB, n))
        wo = wb
        for l in L:-1:1
            ly = layers[l]
            ly.eps === :pec && break
            r = ly.r; Ys = ly.Ys
            k = k0 * sqrt(ly.eps * ly.mu); imag(k) < 0 && (k = -k)
            wi = pol === :TM ? 1 / ly.mu : 1 / ly.eps
            # inside values from the jump conditions
            if pol === :TM
                ψi = ψo
                di = (wo * do_ - Ys * ψo / (im / k0)) / wi
            else
                di = wo * do_ / wi
                ψi = ψo - Ys * (im / k0) * wo * do_
            end
            Jt = besselj_seq(n + 1, k * r)
            if l == 1
                A[l][n+1] = ψi / Jt[n+1]
                B[l][n+1] = 0
            else
                Yt = hankel1_seq(n + 1, k * r)
                Mx = [Jt[n+1] Yt[n+1]; k*dseq(Jt, n) k*dseq(Yt, n)]
                ab = Mx \ [ψi, di]
                A[l][n+1] = ab[1]; B[l][n+1] = ab[2]
            end
            l == 1 && break
            # values at the inner radius of layer l -> become the "outside" of layer l−1
            rin = layers[l-1].r
            Ji = besselj_seq(n + 1, k * rin); Yi = hankel1_seq(n + 1, k * rin)
            ψo = A[l][n+1] * Ji[n+1] + B[l][n+1] * Yi[n+1]
            do_ = k * (A[l][n+1] * dseq(Ji, n) + B[l][n+1] * dseq(Yi, n))
            wo = wi
        end
    end
    (A = A, B = B, c = c)
end

"""
    cyl_flux_check(k0, layers, pol, c; eps_b, Rm, nφ) -> (sca, ext, abs)

Independent cross sections from the Poynting flux of the series fields through a circle of radius Rm outside the cylinder
(trapezoid rule in φ, spectrally accurate): σ_sca = ∮ S_s·r̂ / I0, σ_abs = −∮ S_tot·r̂ / I0. Used to verify the optical
theorem σ_ext = −(4/k)Re Σ c_n.
"""
function cyl_flux_check(k0, layers, pol, c; eps_b = 1.0, Rm = nothing, nφ = 256)
    kb = k0 * sqrt(eps_b)
    Rm = Rm === nothing ? 1.5 * layers[end].r : Rm
    N = max(length(c) - 1, nmax_wiscombe(kb * Rm))          # the incident wave at Rm needs its own orders
    c = vcat(c, zeros(ComplexF64, N + 1 - length(c)))
    J = besselj_seq(N + 1, kb * Rm); Y = hankel1_seq(N + 1, kb * Rm); H = Y
    sca = 0.0; abs_ = 0.0
    nb = sqrt(eps_b)
    for q in 0:nφ-1
        φ = 2π * q / nφ
        ψi = 0.0im; ψs = 0.0im; di = 0.0im; ds = 0.0im
        for n in -N:N
            m = abs(n); sg = n < 0 && isodd(m) ? -1 : 1
            e = ipow(n) * cis(n * φ) * sg
            ψi += e * J[m+1]; di += e * kb * dseq(J, m)
            ψs += e * c[m+1] * H[m+1]; ds += e * kb * c[m+1] * dseq(H, m)
        end
        # radial Poynting S_r = ½ Re(E × H*)·r̂.  TM: E = Ez, H_φ = i/k0 ∂r Ez -> S_r = −½ Re(Ez H_φ*)
        # TE: H = Hz, E_φ = −i/(k0 ε_b) ∂r Hz -> S_r = ½ Re(E_φ Hz*)
        if pol === :TM
            Hφs = im / k0 * ds; Hφt = im / k0 * (di + ds)
            sca += -0.5 * real(ψs * conj(Hφs)); abs_ += 0.5 * real((ψi + ψs) * conj(Hφt))
        else
            Eφs = -im / (k0 * eps_b) * ds; Eφt = -im / (k0 * eps_b) * (di + ds)
            sca += 0.5 * real(Eφs * conj(ψs)); abs_ += -0.5 * real(Eφt * conj(ψi + ψs))
        end
    end
    dl = 2π * Rm / nφ
    I0 = pol === :TM ? 0.5 * nb : 0.5 / nb        # |E|=1 (TM) or |H|=1 (TE) plane wave intensity in ε_b
    s = sca * dl / I0; a = abs_ * dl / I0
    (sca = s, ext = s + a, abs = a)
end

# ===================================================================== multilayer sphere
"""
    sph_coeffs(k0, radii, eps, mu; eps_b = 1, nmax) -> (a, b) for n = 1..N

Electric (a_n, TM) and magnetic (b_n, TE) Mie coefficients of a multilayer sphere (layer 1 = core), BH convention.
"""
function sph_coeffs(k0::Real, radii::AbstractVector, eps::AbstractVector, mu::AbstractVector = ones(length(radii));
                    eps_b::Real = 1.0, nmax = nothing)
    L = length(radii)
    kb = k0 * sqrt(eps_b)
    N = nmax === nothing ? nmax_wiscombe(kb * radii[end]) : nmax
    ks = [(k = k0 * sqrt(ComplexF64(eps[l]) * mu[l]); imag(k) < 0 ? -k : k) for l in 1:L]
    a = zeros(ComplexF64, N); b = zeros(ComplexF64, N)
    for (mode, out) in ((:E, a), (:M, b))
        w = mode === :E ? [1 / ComplexF64(eps[l]) for l in 1:L] : [1 / ComplexF64(mu[l]) for l in 1:L]
        wb = mode === :E ? 1 / eps_b : 1.0
        # Riccati functions and derivatives: ψ = z j, χ = z y; ψ' = j + z j' with j'_n = j_{n−1} − (n+1)/z j_n
        ric(z, nn) = begin
            j, _ = sph_jy_seq(nn + 1, z); hh = sph_h1_seq(nn + 1, z)
            P = [z * j[n+1] for n in 0:nn]; X = [z * hh[n+1] for n in 0:nn]      # ψ_n and ξ_n
            dP = [n == 0 ? cos(z) : z * j[n] - n * j[n+1] for n in 0:nn]
            dX = [n == 0 ? exp(im * z) : z * hh[n] - n * hh[n+1] for n in 0:nn]
            P, X, dP, dX
        end
        tabs = Dict{Tuple{Int,Int},Any}()
        for l in 1:L, side in (0, 1)
            (l == 1 && side == 0) && continue
            rr = side == 1 ? radii[l] : radii[l-1]
            tabs[(l, side)] = ric(ks[l] * rr, N)
        end
        PB, XB, dPB, dXB = ric(kb * radii[end] + 0im, N)
        nunk = 1 + 2(L - 1) + 1
        for n in 1:N
            M = zeros(ComplexF64, nunk, nunk); rhs = zeros(ComplexF64, nunk)
            col(l, which) = l == 1 ? 1 : 1 + 2(l - 2) + which
            sP(l) = tabs[(l, 1)][1][n+1]; sX(l) = tabs[(l, 0)][2][n+1]
            ξB = XB[n+1]; dξB = dXB[n+1]
            row = 0
            for l in 1:L
                vin = zeros(ComplexF64, nunk); din = zeros(ComplexF64, nunk)
                P, X, dP, dX = tabs[(l, 1)]
                vin[col(l, 1)] = P[n+1] / sP(l); din[col(l, 1)] = ks[l] * dP[n+1] / sP(l)
                if l > 1
                    vin[col(l, 2)] = X[n+1] / sX(l); din[col(l, 2)] = ks[l] * dX[n+1] / sX(l)
                end
                vout = zeros(ComplexF64, nunk); dout = zeros(ComplexF64, nunk); v0 = 0.0im; d0 = 0.0im
                if l < L
                    P2, X2, dP2, dX2 = tabs[(l + 1, 0)]
                    vout[col(l + 1, 1)] = P2[n+1] / sP(l + 1); dout[col(l + 1, 1)] = ks[l+1] * dP2[n+1] / sP(l + 1)
                    vout[col(l + 1, 2)] = X2[n+1] / sX(l + 1); dout[col(l + 1, 2)] = ks[l+1] * dX2[n+1] / sX(l + 1)
                    wo = w[l+1]
                else
                    # outside u = ψ − coef ξ  (unknown = −coef·ξB scaled)
                    vout[nunk] = -1.0; dout[nunk] = -kb * dξB / ξB
                    v0 = PB[n+1]; d0 = kb * dPB[n+1]; wo = wb
                end
                row += 1; M[row, :] .= vout .- vin; rhs[row] = -v0
                row += 1; M[row, :] .= wo .* dout .- w[l] .* din; rhs[row] = -wo * d0
            end
            x = M \ rhs
            out[n] = x[nunk] / ξB
        end
    end
    a, b
end

"(sca, ext, abs) in µm² for a sphere, k = k0 √ε_b."
function sph_cross(a, b, k)
    ns = 1:length(a)
    ss = sum((2n + 1) * (abs2(a[n]) + abs2(b[n])) for n in ns)
    se = sum((2n + 1) * real(a[n] + b[n]) for n in ns)
    (sca = 2π / k^2 * ss, ext = 2π / k^2 * se, abs = 2π / k^2 * (se - ss))
end

# ===================================================================== quasi-static design formulas
"""
Cylinder, quasi-static ratio γ = a/b (core/shell radii) that cancels order n for core ε_c and shell ε_s in a host ε_b = 1:
  TE (n ≥ 1, H ∥ axis): γ² = (ε_s − 1)(ε_s + ε_c) / ((ε_s − ε_c)(ε_s + 1))    (Alù & Engheta 2005, eq. 10)
  TM (n = 0, E ∥ axis): γ² = (ε_s − 1)/(ε_s − ε_c)                              (by duality from eq. 10, n = 0)
Returns NaN if no physical γ ∈ (0, 1) exists. Host ε_b scales as ε → ε/ε_b.
"""
function qs_cyl_shell_gamma(εc, εs, pol::Symbol; eps_b = 1.0)
    εc = real(εc) / eps_b; εs = real(εs) / eps_b
    g2 = pol === :TE ? (εs - 1) * (εs + εc) / ((εs - εc) * (εs + 1)) : (εs - 1) / (εs - εc)
    (isfinite(g2) && 0 < g2 < 1) ? sqrt(g2) : NaN
end
"Shell ε_s that cancels the leading order for a given γ = a/b (cylinder; TE: the root of a quadratic with γ² ∈ (0,1))."
function qs_cyl_shell_eps(εc, γ, pol::Symbol; eps_b = 1.0)
    εc = real(εc) / eps_b; g = γ^2
    if pol === :TM
        # (εs − 1) = g (εs − εc) -> εs (1 − g) = 1 − g εc
        return eps_b * (1 - g * εc) / (1 - g)
    end
    # (εs − 1)(εs + εc) − g (εs − εc)(εs + 1) = 0 -> (1−g) εs² + (εc − 1 − g + g εc) εs + (−εc + g εc) = 0
    A = 1 - g; B = εc - 1 - g + g * εc; C = -εc * (1 - g)
    D = B^2 - 4A * C
    r = ((-B - sqrt(complex(D))) / (2A), (-B + sqrt(complex(D))) / (2A))
    # prefer the negative (plasmonic) root, else the 0 < ε < 1 (ENZ-like) root
    neg = [real(x) for x in r if abs(imag(x)) < 1e-12 && real(x) < 0]
    isempty(neg) || return eps_b * minimum(neg)
    pos = [real(x) for x in r if abs(imag(x)) < 1e-12 && 0 < real(x) < 1]
    isempty(pos) ? NaN : eps_b * pos[1]
end

"""
Sphere: γ = a/a_c with γ^{2n+1} = (ε_s − 1)(n ε_c + (n+1) ε_s) / ((ε_s − ε_c)(n + (n+1) ε_s))  (Alù & Engheta 2005 eq. 8;
n = 1 is their eq. 9). NaN if no γ ∈ (0,1).
"""
function qs_sph_shell_gamma(εc, εs; n = 1)
    εc = real(εc); εs = real(εs)
    g = (εs - 1) * (n * εc + (n + 1) * εs) / ((εs - εc) * (n + (n + 1) * εs))
    (isfinite(g) && 0 < g < 1) ? g^(1 / (2n + 1)) : NaN
end
"Sphere: quasi-static resonance (V_n = 0, anomalous scattering) γ^{2n+1} = −(nε_s+n+1)(nε_c+(n+1)ε_s)/(n(n+1)(ε_c−ε_s)(ε_s−1))."
function qs_sph_resonance_gamma(εc, εs; n = 1)
    εc = real(εc); εs = real(εs)
    g = -(n * εs + n + 1) * (n * εc + (n + 1) * εs) / (n * (n + 1) * (εc - εs) * (εs - 1))
    (isfinite(g) && 0 < g < 1) ? g^(1 / (2n + 1)) : NaN
end

"""
Quasi-static mantle-cloak reactance X_s (Ω, engineering e^{+jωt}: Z_s = jX_s) of a sheet at radius a_c around a dielectric
cylinder (ε, radius a) in vacuum at free-space wavenumber k0 (1/µm, so a, a_c in µm):
  TM (n = 0):  X_s = 2 η0 a_c / (k0 a² (ε − 1))                        (polarisation current = sheet current)
  TE (n = 1):  X_s = η0 (1 − γ² q) / (2 k0 a_c γ² q),  q = (ε−1)/(ε+1), γ = a/a_c   (2D dipole cancellation)
Derived in the studio guide chapter (quasi-static, conformal sheet); X_s > 0 (inductive) for ε > 1.
"""
function qs_mantle_X(ε, a, ac, k0, pol::Symbol)
    ε = real(ε)
    if pol === :TM
        return 2 * ETA0 * ac / (k0 * a^2 * (ε - 1))
    end
    q = (ε - 1) / (ε + 1); g = (a / ac)^2
    ETA0 * (1 - g * q) / (2 * k0 * ac * g * q)
end

"""
Quasi-static leading coefficient of a layered cylinder (small k r): TM c_0 ≈ +i(π/4) k² Σ_l (ε_l − 1)(r_l² − r_{l−1}²);
TE c_1 ≈ −i(π/4) (k a_out)² α̃ with α̃ the normalised 2D dipole polarisability (single core: (ε−1)/(ε+1)).
Used by the tests to check the small-radius limit of the exact series.
"""
function qs_cyl_c(k, layers::Vector{CylLayer}, pol::Symbol)
    if pol === :TM
        s = 0.0im; rp = 0.0
        for ly in layers
            s += (ly.eps - 1) * (ly.r^2 - rp^2); rp = ly.r
        end
        return im * π / 4 * k^2 * s
    end
    # 2D quasi-static dipole of concentric layers (transfer of (A, B) for φ = (A r + B/r) cos θ)
    ly1 = layers[1]
    # ratio β = B/A in the current layer (core: B = 0)
    β = 0.0im; εi = ly1.eps
    for l in 1:length(layers)
        r = layers[l].r; εo = l < length(layers) ? layers[l+1].eps : 1.0 + 0im
        # continuity of φ and ε ∂rφ at r: inner (A, B=βA), outer (A', B')
        # A' r + B'/r = A(r + β/r);  εo (A' − B'/r²) = εi A (1 − β/r²)
        u = r + β / r; v = εi * (1 - β / r^2) / εo
        Ap = (u / r + v) / 2; Bp = (u / r - v) * r^2 / 2        # per unit A
        β = Bp / Ap; εi = εo
    end
    # outside φ = A(r + β/r)cosθ with A = −E0 ⇒ dipole term; c_1 = −i (π/4) k² β  (see tests)
    -im * π / 4 * k^2 * β
end

# ===================================================================== reduced-parameter TO cloak (radial ODE, exact)
"""
Reduced cylindrical cloak parameters of Schurig et al. (2006) / Cummer et al. (2006), Ez polarisation:
μ_r = ((r − R1)/r)², μ_φ = 1, ε_z = (R2/(R2 − R1))². Returns closures.
"""
TO_reduced(R1, R2) = (mur = r -> ((r - R1) / r)^2, muφ = r -> 1.0, epsz = r -> (R2 / (R2 - R1))^2)

"""
    to_cyl_coeffs(k0, R1, R2; nmax, pec_core = true, nsteps = 4000, loss = 0, ideal = false) -> c_0..c_N (Ez polarisation)

Exact frequency-domain solution of the radially graded anisotropic shell R1 < r < R2 around a PEC core, by integrating the
separable radial ODE  (1/r) d/dr( r/μ_φ dψ/dr ) − n²/(μ_r r²) ψ + k0² ε_z ψ = 0  (ψ = Ez e^{inφ}) with RK4 in the
variables (ψ, r ψ'/μ_φ), started on the Frobenius solution ψ ∝ (r − R1)^s that is regular at the PEC (s from the
indicial equation), then matched to J_n + c_n H_n at R2. `loss` adds a loss tangent to ε_z and μ (ε(1 + i loss)).
`ideal = true` uses the full Pendry parameters ε_z = μ_z, μ_r = (r−R1)/r, μ_φ = r/(r−R1) (ε_z = (R2/(R2−R1))² (r−R1)/r).
"""
function to_cyl_coeffs(k0, R1, R2; nmax = nothing, nsteps = 4000, loss = 0.0, ideal = false)
    N = nmax === nothing ? nmax_wiscombe(k0 * R2) : nmax
    S = (R2 / (R2 - R1))^2
    lf = 1 + im * loss
    mur(r) = (ideal ? (r - R1) / r : ((r - R1) / r)^2) * lf
    muφ(r) = (ideal ? r / (r - R1) : 1.0) * lf
    epz(r) = (ideal ? S * (r - R1) / r : S) * lf
    c = zeros(ComplexF64, N + 1)
    JB = besselj_seq(N + 1, k0 * R2); YB = hankel1_seq(N + 1, k0 * R2); HB = YB
    for n in 0:N
        # y = (ψ, p) with p = r ψ'/μ_φ:  ψ' = μ_φ p / r,  p' = (n²/(μ_r r) − k0² ε_z r) ψ
        f(r, y) = (muφ(r) * y[2] / r, (n^2 / (mur(r) * r) - k0^2 * epz(r) * r) * y[1])
        # Frobenius start near R1: μ_r ≈ (δ/R1)^q, μ_φ ≈ 1 (reduced, q = 2) or (R1/δ) (ideal, q = 1)
        δ0 = (R2 - R1) * 1e-4
        if ideal
            # ψ'' ... leading: (d/dδ)(δ ψ') ≈ (n² /(R1)²) ... regular solution ψ ∝ δ^0 + ...; use ψ ≈ 1 (n=0) or small power
            s = 0.0
        else
            # ψ'' + ψ'/r ≈ n² R1²/(δ² R1²) ψ  ⇒ s(s−1) = n² ⇒ s = (1 + √(1+4n²))/2
            s = (1 + sqrt(1 + 4n^2)) / 2
        end
        r = R1 + δ0
        ψ0 = δ0^s + 0im
        dψ0 = s == 0 ? 0.0im : s * δ0^(s - 1) + 0im
        if ideal
            # ideal cloak, n ≥ 0: regular solution near R1 is ψ ≈ J_n(k0 R2 (r−R1)/(R2−R1)) (the mapped free-space field)
            u = k0 * R2 * δ0 / (R2 - R1)
            Jt = besselj_seq(n + 1, u)
            ψ0 = Jt[n+1]; dψ0 = dseq(Jt, n) * k0 * R2 / (R2 - R1)
            abs(ψ0) == 0 && (ψ0 = 1e-300)
        end
        y = (ψ0, r * dψ0 / muφ(r))
        # geometric step refinement near the singular end: map r = R1 + (R2−R1) t^3
        T = nsteps
        tprev = (δ0 / (R2 - R1))^(1 / 3)
        for k in 1:T
            t1 = tprev + (1 - tprev) * k / T; t0 = tprev + (1 - tprev) * (k - 1) / T
            ra = R1 + (R2 - R1) * t0^3; rb = R1 + (R2 - R1) * t1^3
            hstep = rb - ra
            k1 = f(ra, y)
            k2 = f(ra + hstep / 2, (y[1] + hstep / 2 * k1[1], y[2] + hstep / 2 * k1[2]))
            k3 = f(ra + hstep / 2, (y[1] + hstep / 2 * k2[1], y[2] + hstep / 2 * k2[2]))
            k4 = f(rb, (y[1] + hstep * k3[1], y[2] + hstep * k3[2]))
            y = (y[1] + hstep / 6 * (k1[1] + 2k2[1] + 2k3[1] + k4[1]), y[2] + hstep / 6 * (k1[2] + 2k2[2] + 2k3[2] + k4[2]))
            m = max(abs(y[1]), abs(y[2]))
            m > 1e200 && (y = (y[1] / m, y[2] / m))
        end
        # at R2: ψ continuous, (1/μ_φ) ∂r ψ continuous with vacuum (μ = 1): ∂rψ_out = p/R2
        ψ2 = y[1]; d2 = y[2] / R2
        # J + c H = α ψ2 ;  k(J' + c H') = α d2  ⇒ c = −(k J' ψ2 − J d2)/(k H' ψ2 − H d2)
        k = k0
        c[n+1] = -(k * dseq(JB, n) * ψ2 - JB[n+1] * d2) / (k * dseq(HB, n) * ψ2 - HB[n+1] * d2)
    end
    c
end

end # module
