# CVQPU: designer for a continuous-variable (squeezed-light) processor on a projective plane.
# Add-on file (not part of the MetaFD module). Include first: vacuumqed.jl, spdc.jl, pgocs.jl, ocs_cad.jl; then `using .CVQPU`.
#
# Chain: pump -> poled LiNbO3 waveguide in a Fabry-Perot cavity (degenerate OPO below threshold) -> pairs of squeezed modes on a
# 50:50 cell -> n two-mode-squeezed pairs (A_i, B_i) -> an orthogonal interferometer M on the B half -> homodyne detection.
# n = q^2+q+1; mode A_i is point i, mode B_k is line k of PG(2,q).
#
# CONVENTION: quadratures ordered (x_1..x_m, p_1..p_m), [x, p] = 2i, so the vacuum covariance matrix is the identity.
# Squeezing in dB is -10 log10(variance / vacuum variance), positive when below the vacuum.
#
# Cluster state. With exact correlations x_A = x_B', p_A = -p_B', rotating B' by 90 degrees (x, p) -> (-p, x) and applying O = M^T gives
#     p_A = M x_B,    p_B = M^T x_A,    M = (N - c J)/sqrt(q),   N N^T = q I + J,   c^2 n - 2(q+1) c + 1 = 0,
# the bipartite graph state with weights M. M is not sparse: a point also couples to the lines that miss it, with weight -c/sqrt(q)
# against (1-c)/sqrt(q) on its own lines.
#
# Everything here is Gaussian (squeezers, linear optics, homodyne): classically simulable. No non-Gaussian resource is designed.
module CVQPU
using LinearAlgebra, Printf, Random
using ..VacuumQED, ..PGOCS
using ..SPDC: film_te_fields, film_gamma_te
import ..OCSCAD
import ..OCSCAD: obj, json_parse, json_string

export bm_image, hl_coefficients, hl_closed, vacuum_kerr_shift, OPO, opo_quadratures, opo_gain, opo_threshold, opo_finesse, opo_escape, opo_linewidth, opo_segment,
       single_pass, cavity_pairs_opo, cavity_pairs_green, shg_drive, vacuum_state, squeezed_state, passive, phase_noise, homodyne,
       symplectic_eigenvalues, log_negativity, plane_unitary, Mesh, mesh_decompose, mesh_transfer, mesh_depth, cluster_state, nullifiers,
       vlf_margin, pair_negativity, pair_program, optimise_program, shg_film_ratio, pair_variance, optimise_source, cv_example_spec, cv_design, dB, undB

const HBARC = VacuumQED.HBARC_J_UM4        # J/m^3 per um^-4
const EPS0 = 8.8541878128e-12
const C0 = 299_792_458.0
undB(x) = 10.0^(-x / 10)                    # loss in dB -> transmission
dB(v) = -10log10(v)                         # variance -> squeezing in dB (or transmission -> loss)

# ================================================================== 1. vacuum in a cavity and near a dielectric
"""bm_image(a, z; N) -> (rho, E2, B2) in um^-4 (hbar = c = 1) between perfect plates at 0 and a, as an image sum of N terms a side (Brown &
Maclay 1969). Images displaced by 2na give the uniform part rho = -(1/(8 pi^2 a^4)) sum 1/n^4 -> -pi^2/(720 a^4); the reflected ones, at
2(z + na), give +-(3/(16 pi^2)) sum 1/(z + na)^4 in <E^2> and <B^2>, which cancels in rho."""
function bm_image(a, z; N::Int = 2000)
    rho = -sum(1 / n^4 for n in N:-1:1) / (8π^2 * a^4)
    s = 3 / (16π^2) * sum(1 / (z + n * a)^4 for n in sort(-N:N; by = abs, rev = true))
    (rho = rho, E2 = rho + s, B2 = rho - s)
end

"""hl_coefficients(chi; n) -> (Ez, ET, Bz, BT, rho): vacuum-subtracted <E_z^2>, <E_x^2 + E_y^2>, the same for B, and the energy density outside a
non-dispersive dielectric half-space eps = 1 + chi, times z^4/(hbar c). One finite integral over u = xi/kappa on the imaginary-frequency
axis (Wick-rotated Green's function; integral over kappa done in closed form), problem of Helfer & Lang, J. Phys. A 32, 1937 (1999)."""
function hl_coefficients(chi; n::Int = 80)
    C = 3 / (32π^2); us, ws = VacuumQED.gauss(n, 0.0, 1.0); Ez = ET = Bz = BT = 0.0
    for (t, w) in zip(us, ws)
        u = t^3; w *= 3t^2 * C                                       # resolves the layer u ~ 1/sqrt(chi)
        s = sqrt(1 + chi * u^2); rs = -chi * u^2 / (1 + s)^2; rp = (1 + chi - s) / (1 + chi + s)
        Ez += w * (1 - u^2) * rp; ET += w * (rp - u^2 * rs); Bz += w * (1 - u^2) * rs; BT += w * (rs - u^2 * rp)
    end
    (Ez = Ez, ET = ET, Bz = Bz, BT = BT, rho = (Ez + ET + Bz + BT) / 2)
end

"""hl_closed(chi) -> the same five numbers from closed forms of the paper (eqs. 28-48), evaluated in BigFloat because they cancel strongly at
small chi. The scanned text has the last term of B_T multiplied by sqrt(eps^2-1); see the test for which reading agrees with the integral."""
function hl_closed(chi; bt_divide::Bool = false)
    x = big(float(chi)); e = 1 + x; r = sqrt(e); D = sqrt(e^2 - 1); L = log(r + sqrt(x)); q = sqrt(e + 1)
    M = log((q - 1) / (q + 1) * (q + r)^2); f = 1 / (16 * x^(big(3) / 2)) / (2 * big(π))^2
    Ez = f * (2sqrt(x) * (6e^2 - 3e * r - 2x) + 6e * (1 - 2e^2 + 2x) * L + 6e^2 * (e^2 - x - 1) / D * M)
    ET = f * (2sqrt(x) * (6 - 3r - 2x) - 6 * (1 - 2e * x) * L - 6e^2 * x / D * M)
    Bz = f * (2sqrt(x) * (12 - 9r - 2x) - 6 * (1 - 2x) * L)
    BT = f * (2sqrt(x) * (6 + 6e^2 - 2x - 3 * (e + 2) * r) + 6 * (e - 2e^3 + 2x) * L + 6e^2 * (bt_divide ? 1 / D : D) * M)
    rho = f * (2sqrt(x) * (6e^2 + 12 - 4x - 3 * (e + 3) * r) + 6 * (e - 1 - 2e^3 + 2 * (e + 1) * x) * L + 6e^2 * (e^2 - x - 1) / D * M)
    map(Float64, (Ez = Ez, ET = ET, Bz = Bz, BT = BT, rho = rho))
end

"""vacuum_kerr_shift(E2; n, n2) -> index change 3 chi3 <E^2>/(2n) of a Kerr medium in a mean-square field E2 (um^-4, hbar = c = 1). Order of
magnitude only: it puts the field of the vacuum gap into the crystal, unscreened."""
function vacuum_kerr_shift(E2; n = 2.14, n2 = 1.8e-19)
    chi3 = 4n^2 * EPS0 * C0 * n2 / 3
    3chi3 * (E2 * HBARC / EPS0) / (2n)
end

# ================================================================== 2. squeezed-light source
"""
    OPO(; eta, L, R1, R2, a1, a2, P, ng, lam)

Degenerate parametric oscillator below threshold: poled guide of length L (cm) between power reflectivities R1 (back) and R2 (output) at the
signal; the pump P (W, in the guide) passes once, forward, so only the forward pass has gain. eta: normalised efficiency 1/(W cm^2) of the same
guide as a frequency doubler (`shga_eta`); a1, a2: power loss 1/cm at signal and pump; ng: group index; lam: signal wavelength in um. Phase matched, on resonance.
"""
Base.@kwdef struct OPO
    eta::Float64; L::Float64; R1::Float64 = 1.0; R2::Float64 = 0.0; a1::Float64 = 0.0; a2::Float64 = 0.0; P::Float64
    ng::Float64 = 2.25; lam::Float64 = 1.311
end
"Field gain exponent of one forward pass, r = sqrt(eta P) L_eff; L_eff = 2(1 - exp(-a2 L/2))/a2 follows the decay of the pump."
opo_gain(o::OPO) = sqrt(o.eta * o.P) * leff(o)
leff(o::OPO) = o.a2 * o.L < 1e-9 ? o.L : -2expm1(-o.a2 * o.L / 2) / o.a2
"Variance after a guide with power-loss exponent l and field-gain exponent g (g < 0 squeezes): distributed loss, uniform gain."
function opo_segment(V, l, g)
    x = l - 2g
    V * exp(-x) + l * (abs(x) < 1e-9 ? 1 - x / 2 : -expm1(-x) / x)
end
"""opo_quadratures(o; f) -> (squeezed, antisqueezed) variance behind the output mirror at sideband frequency f (Hz), any finesse. Per quadrature, with
round-trip amplitude m and added noise Nv: V = (|m e^{ip} - r2|^2 + (1 - R2) Nv)/|1 - r2 m e^{ip}|^2. Antisqueezed = Inf at or above threshold."""
function opo_quadratures(o::OPO; f = 0.0)
    l = o.a1 * o.L; g = opo_gain(o); r2 = sqrt(o.R2); e = cis(2π * f * 2o.L * 1e-2 * o.ng / C0)
    back = 1 - o.R1 * exp(-l)                                       # noise after the backward pass and the back mirror
    function V(s)
        m = sqrt(o.R1) * exp(-l + s * g)
        s > 0 && r2 * m >= 1 && return Inf
        (abs2(m * e - r2) + (1 - o.R2) * opo_segment(back, l, s * g)) / abs2(1 - r2 * m * e)
    end
    V(-1), V(+1)
end
"Threshold pump power (W); Inf without an output mirror."
opo_threshold(o::OPO) = o.R1 * o.R2 == 0 ? Inf : ((o.a1 * o.L - log(o.R1 * o.R2) / 2) / leff(o))^2 / o.eta
opo_rt(o::OPO) = sqrt(o.R1 * o.R2) * exp(-o.a1 * o.L)                # cold round-trip amplitude
opo_finesse(o::OPO) = (x = opo_rt(o); π * sqrt(x) / (1 - x))
"Cold linewidth (Hz, FWHM of the Airy peak; meaningful for finesse above about 2)."
opo_linewidth(o::OPO) = C0 / (2o.L * 1e-2 * o.ng) / opo_finesse(o)
"Escape efficiency: share of the cold round-trip power loss that leaves through the output mirror."
opo_escape(o::OPO) = (1 - o.R2) / (1 - opo_rt(o)^2)
"Single pass of length L without mirrors: V = (1 - a/(a+2g)) exp(-(a+2g)L) + a/(a+2g) and its antisqueezed partner."
single_pass(eta, P, L; a = 0.0) = (r = sqrt(eta * P) * L; (opo_segment(1.0, a * L, -r), opo_segment(1.0, a * L, r)))

"Photons per second and hertz leaving the output mirror, (V+ + V- - 2)/4, for a loss-free film with Fresnel mirrors: the cavity model."
function cavity_pairs_opo(L_um, n2, n1, n3, r, f)
    R(m) = ((n2 - m) / (n2 + m))^2
    v = opo_quadratures(OPO(eta = 1.0, L = L_um * 1e-4, R1 = R(n1), R2 = R(n3), P = (r / (L_um * 1e-4))^2, ng = n2); f)
    (v[1] + v[2] - 2) / 4
end
"""The same number from the cavity Green's function, first order in the pump (src/spdc.jl): pair amplitude (w/2c) Int chi E_p F_s F_i dz / sqrt(n_s n_i), F the
reverse fields of the film (index n2, thickness L_um) between media n1 and n3. Signal at c/lam + f leaves into n3, its partner at c/lam - f into n3 or n1. The pump
sees no mirrors; its strength is set by the single-pass gain r."""
function cavity_pairs_green(L_um, n2, n1, n3, r, f; lam = 1.311)
    nu = C0 / (lam * 1e-6); ls = C0 / (nu + f) * 1e6; li = C0 / (nu - f) * 1e6; w(l) = 2π / l
    chiE = 2n2 * r / (w(lam) * L_um)
    p = film_te_fields(lam / 2, 0.0, n2, n2, n2, L_um, :top); s = film_te_fields(ls, 0.0, n1, n2, n3, L_um, :bottom)
    sum(((:bottom, n3), (:top, n1))) do (side, ni)
        i = film_te_fields(li, 0.0, n1, n2, n3, L_um, side)
        w(ls) * w(li) / 4 * abs2(film_gamma_te(p, s, i, L_um, chiE)) / (n3 * ni)
    end
end

"Power at w (W) that a doubler (eta 1/(W cm^2), length L cm, no loss) needs for P2 watts at 2w: P2 = P1 tanh^2(sqrt(eta P1) L)."
function shg_drive(P2, eta, L)
    lo, hi = P2, P2 + 1.0
    f(P) = P * tanh(sqrt(eta * P) * L)^2
    while f(hi) < P2; hi *= 2; end
    for _ in 1:100; m = (lo + hi) / 2; f(m) < P2 ? (lo = m) : (hi = m); end
    hi
end

"""shg_film_ratio(E1, m1, m2, t, lam, x0, x1, per; xs, d33) -> P(2w)/P(w) at x1 in a poled film of thickness t (um), all from the normalised efficiency of `shga_eta` with the area
replaced by the width-free overlap of the slab modes m1, m2 (neff, profile). E1: peak pump field (V/m) at the film centre; domains of period `per` start at xs and
their Fourier integral replaces the 2/pi of an ideal poling. This is the coupling the OPO uses, in a geometry that a 3D FDTD run has solved."""
function shg_film_ratio(E1, m1, m2, t, lam, x0, x1, per; xs = x0, d33 = 25.2)
    h = 1e-3; us = -3.0+h/2:h:3.0; p1 = m1.profile.(us); p2 = m2.profile.(us)
    w = sum(abs2, p1)^2 * sum(abs2, p2) * h / sum(p1[i]^2 * p2[i] for i in eachindex(us) if abs(us[i]) < t / 2)^2    # effective width, um
    eta = 8π^2 * (d33 * 1e-12)^2 / (EPS0 * C0 * m1.neff^2 * m2.neff * (lam * 1e-6)^2 * w * 1e-6)                    # m/W per metre of width ... times m^-2 of length
    P1 = m1.neff * EPS0 * C0 * E1^2 / 2 * sum(abs2, p1) * h * 1e-6                                                   # W per metre of width
    n = 40_000; dx = (x1 - x0) / n; F = 0.0im
    for i in 1:n; x = x0 + (i - 0.5) * dx; F += (x > xs && isodd(floor(Int, (x - xs) / (per / 2))) ? -1 : 1) * cis(-2π / per * (x - x0)) * dx * 1e-6; end
    eta * P1 * abs2(F)
end

# ================================================================== 3. Gaussian states (vacuum = identity, order x..., p...)
vacuum_state(m::Integer) = Matrix{Float64}(I, 2m, 2m)
squeezed_state(vx::AbstractVector, vp::AbstractVector) = Matrix(Diagonal(vcat(float.(vx), float.(vp))))
"Passive network with complex amplitude transfer T (T T^H <= 1), a -> T a + vacuum: V' = S V S^T + I - S S^T."
function passive(V::AbstractMatrix, T::AbstractMatrix)
    opnorm(T) <= 1 + 1e-9 || throw(ArgumentError("passive: the network has gain"))
    m = size(T, 1); S = zeros(2m, 2m); X = 1:m; Pq = m+1:2m
    S[X, X] = S[Pq, Pq] = real.(T); S[Pq, X] = imag.(T); S[X, Pq] = -S[Pq, X]
    W = S * V * S'; W -= S * S'
    for i in 1:2m; W[i, i] += 1; end
    (W + W') / 2
end
"Covariance after independent Gaussian phase noise of rms sigma[i] rad on each mode (the averaged state is not Gaussian; its covariance is this)."
function phase_noise(V::AbstractMatrix, sigma::AbstractVector)
    m = length(sigma); W = copy(float.(V)); X = 1:m; Pq = m+1:2m
    d = exp.(-sigma .^ 2 ./ 2)
    for i in 1:m, j in 1:m
        ii = (i, m + i); jj = (j, m + j); b = V[[ii...], [jj...]]
        if i != j
            b = b .* (d[i] * d[j])
        else
            k = exp(-2sigma[i]^2); t = (b[1, 1] + b[2, 2]) / 2; u = (b[1, 1] - b[2, 2]) / 2 * k; v = b[1, 2] * k
            b = [t+u v; v t-u]
        end
        W[[ii...], [jj...]] = b
    end
    W
end
"Covariance of the modes `keep` after ideal homodyne detection of x cos(th) + p sin(th) on the modes `meas` (independent of the outcomes)."
function homodyne(V::AbstractMatrix, keep::AbstractVector{<:Integer}, meas::AbstractVector{<:Integer}, th::AbstractVector)
    m = size(V, 1) ÷ 2; K = vcat(keep, keep .+ m); Q = zeros(2m, length(meas))
    for (c, (j, t)) in enumerate(zip(meas, th)); Q[j, c] = cos(t); Q[j+m, c] = sin(t); end
    VQ = V * Q; W = V[K, K] - VQ[K, :] * (Symmetric(Q' * VQ) \ VQ[K, :]')
    (W + W') / 2
end
"Symplectic eigenvalues, ascending; all >= 1 for a physical state. V = L L^T gives them as the (doubled) singular values of the antisymmetric L^T J L."
function symplectic_eigenvalues(V::AbstractMatrix)
    m = size(V, 1) ÷ 2; L = Matrix(cholesky(Symmetric(Matrix{Float64}(V))).L)
    A = L[1:m, :]' * L[m+1:2m, :]
    svdvals!(A - A')[2m:-2:1]
end
"Logarithmic negativity (log2, ebits) between the modes in `A` and the rest: partial transposition flips the sign of their p."
function log_negativity(V::AbstractMatrix, A)
    m = size(V, 1) ÷ 2; f = ones(2m); f[collect(A).+m] .= -1
    sum(max(0.0, -log2(v)) for v in symplectic_eigenvalues(f .* V .* f'))
end

# ================================================================== 4. the plane as an interferometer
"Orthogonal matrix M = (N - c J)/sqrt(q) of the plane: rows points, columns lines; the smaller root c keeps the weight on the incident lines."
function plane_unitary(P::Plane)
    N = zeros(P.n, P.n)
    for k in 0:P.n-1, i in points_on_line(P, k); N[i+1, k+1] = 1; end
    c = (P.q + 1 - sqrt(P.q)) / P.n
    (N .- c) ./ sqrt(P.q)
end

"Rectangular mesh of 2 x 2 cells: cell (layer, m, theta) rotates modes (m, m+1), [cos -sin; sin cos], cross power sin^2; `signs` (0 or pi phases) follow at the output."
struct Mesh
    n::Int
    cells::Vector{Tuple{Int,Int,Float64}}
    signs::Vector{Float64}
end
mesh_depth(m::Mesh) = maximum(first, m.cells)
"Decompose a real orthogonal matrix into nearest-neighbour rotations in the rectangular arrangement (Clements et al., Optica 3, 1460 (2016))."
function mesh_decompose(O::AbstractMatrix)
    n = size(O, 1); O' * O ≈ I || throw(ArgumentError("mesh_decompose needs an orthogonal matrix")); U = Matrix{Float64}(O)
    right = Tuple{Int,Float64}[]; left = Tuple{Int,Float64}[]
    G(t) = [cos(t) -sin(t); sin(t) cos(t)]
    for i in 0:n-2, j in 0:i
        if iseven(i)
            r, c = n - j, i - j + 1; t = atan(U[r, c], U[r, c+1])                    # U <- U G(t)^T with U[r, c] = 0
            U[:, c:c+1] = U[:, c:c+1] * G(t)'; push!(right, (c, t))
        else
            r, c = n + j - i, j + 1; t = -atan(U[r, c], U[r-1, c])                   # U <- G(t) U with U[r, c] = 0
            U[r-1:r, :] = G(t) * U[r-1:r, :]; push!(left, (r - 1, t))
        end
    end
    d = sign.(diag(U)); seq = copy(right)                                             # O = (prod G_l^T) D (prod G_r); D is moved to the output
    for (m, t) in reverse(left); push!(seq, (m, -t * d[m] * d[m+1])); end
    busy = zeros(Int, n); cells = Tuple{Int,Int,Float64}[]
    for (m, t) in seq
        l = max(busy[m], busy[m+1]) + 1; busy[m] = busy[m+1] = l; push!(cells, (l, m, t))
    end
    Mesh(n, cells, d)
end
"""mesh_transfer(mesh; eta, balanced, err) -> n x n amplitude transfer with power transmission `eta` per cell. balanced: a mode that skips a layer goes through a dummy
cell, so all modes lose the same; err: errors (rad) added to the cell angles."""
function mesh_transfer(m::Mesh; eta = 1.0, balanced::Bool = true, err = nothing)
    T = Matrix{Float64}(I, m.n, m.n); a = sqrt(eta)
    for (k, (_, j, t)) in enumerate(m.cells)
        t += err === nothing ? 0.0 : err[k]; g = [cos(t) -sin(t); sin(t) cos(t)]
        T[j:j+1, :] = (balanced ? 1.0 : a) .* (g * T[j:j+1, :])
    end
    m.signs .* T .* (balanced ? a^mesh_depth(m) : 1.0)
end

"""cluster_state(Vm, Vp, M; etaA, etaB, T, sigma) -> covariance of modes (A_1..A_n, B_1..B_n): n pairs from 2n squeezed modes with variances (Vm, Vp), loss etaA on the
point half and etaB on the line half besides the transfer T (default: ideal M^T) of the interferometer, phase noise sigma (rad rms) at every detector."""
function cluster_state(Vm, Vp, M; etaA = 1.0, etaB = 1.0, T = M', sigma = 0.0)
    n = size(M, 1); S = zeros(ComplexF64, 2n, 2n); h = 1 / sqrt(2)
    V = squeezed_state([i <= n ? Vp : Vm for i in 1:2n], [i <= n ? Vm : Vp for i in 1:2n])      # first member squeezed in p, second in x
    for i in 1:n; S[i, i] = S[i, n+i] = S[n+i, i] = h; S[n+i, n+i] = -h; end
    V = passive(V, S); fill!(S, 0)                                                              # x_A - x_B and p_A + p_B squeezed
    for i in 1:n; S[i, i] = sqrt(etaA); end
    for j in 1:n, i in 1:n; S[n+i, n+j] = im * sqrt(etaB) * T[i, j]; end                        # i: (x, p) -> (-p, x)
    V = passive(V, S)
    sigma == 0 ? V : phase_noise(V, fill(float(sigma), 2n))
end
"Variances of the 2n nullifiers p_A - M x_B and p_B - M^T x_A over their vacuum value 2."
function nullifiers(V, M)
    n = size(M, 1); H = zeros(2n, 4n)
    for i in 1:n; H[i, 2n+i] = H[n+i, 3n+i] = 1; end
    for k in 1:n, i in 1:n; H[i, n+k] = H[n+k, i] = -M[i, k]; end
    diag(H * V * H') ./ 2
end
"""vlf_margin(s, M, P) -> dB by which the weakest incident pair beats the van Loock-Furusawa bound Var(d_i) + Var(d_k) >= 4 |M_ik|, valid for every state separable
between point i and line k. The incidence graph is connected, so every cut of the 2n modes separates an incident pair: a positive margin on all of them
proves full inseparability. (The bound is sufficient, not necessary.)"""
vlf_margin(s, M, P::Plane) = minimum(10log10(2abs(M[i+1, k+1]) / (s[i+1] + s[P.n+k+1])) for k in 0:P.n-1 for i in points_on_line(P, k))
"""pair_program(P, i, j, th) -> homodyne angles of the 2n modes (points, then lines; NaN for i and j) that entangle points i and j. The pair sorts the modes into five classes, all
members of a class alike under the symmetries of the plane: th = (line through both, lines through one of them, other lines, other points on the common line, other points)."""
function pair_program(P::Plane, i::Integer, j::Integer, th)
    k = line_through(P, i, j); on = Set(points_on_line(P, k)); a = zeros(2P.n)
    for m in 0:P.n-1
        a[m+1] = m in (i, j) ? NaN : m in on ? th[4] : th[5]
        L = points_on_line(P, m); a[P.n+m+1] = m == k ? th[1] : (i in L || j in L) ? th[2] : th[3]
    end
    a
end
"The plain program: the common line in p, everything else in x (which removes a mode from the graph)."
const PLAIN = (π / 2, 0.0, 0.0, 0.0, 0.0)
"Entanglement (ebits) left between points i and j (0-based) after homodyne detection of all other modes at the angles of `pair_program`."
function pair_negativity(V, P::Plane, i, j, th = PLAIN)
    a = pair_program(P, i, j, th); meas = setdiff(1:2P.n, (i + 1, j + 1))
    log_negativity(homodyne(V, [i + 1, j + 1], meas, a[meas]), [1])
end
"Five angles of largest `pair_negativity` of points 0 and 1: grid over the three line classes, then coordinate search over all five. Returns (angles, ebits)."
function optimise_program(V, P::Plane)
    f(t) = pair_negativity(V, P, 0, 1, t); g = range(-π / 2, π / 2; length = 13)[2:end]
    best = PLAIN; fb = f(best)
    for a in g, b in g, c in g; v = f((a, b, c, 0.0, 0.0)); v > fb && ((fb, best) = (v, (a, b, c, 0.0, 0.0))); end
    h = π / 24
    while h > 1e-4
        moved = false
        for d in 1:5, s in (-h, h); t = ntuple(q -> best[q] + (q == d) * s, 5); v = f(t); v > fb + 1e-12 && ((fb, best) = (v, t); moved = true); end
        moved || (h /= 2)
    end
    map(t -> mod(t + π / 2, π) - π / 2, best), fb
end

# ================================================================== 5. optimiser
"Nullifier variance over vacuum of one pair, equal for all nullifiers if the mesh is balanced and exact: (vA + vB)/2 - c."
function pair_variance(Vm, Vp, etaA, etaB, sigma)
    v = (Vm + Vp) / 2 - 1; c = (Vp - Vm) / 2
    1 + (etaA + etaB) / 2 * v - sqrt(etaA * etaB) * c * exp(-sigma^2)
end
"Attenuation of the A half (transmission <= 1) that balances the two halves best."
function best_pad(Vm, Vp, etaA, etaB, sigma)
    v = (Vm + Vp) / 2 - 1; c = (Vp - Vm) / 2; v <= 0 && return 1.0
    clamp(etaB * (c * exp(-sigma^2) / v)^2 / etaA, 0.0, 1.0)            # d/d(etaA) of pair_variance = 0
end
"""optimise_source(; eta, a1, a2, R1, ng, lam, Lmax, Lmin, Pmax, R2max, xmax, etaA, etaB, sigma, f) -> (opo, pad, s): length, output mirror and pump of least pair variance at sideband
f, with the round-trip gain of the antisqueezed quadrature kept below xmax (threshold = 1). Nested grid in (L, R2, sqrt(P))."""
function optimise_source(; eta, a1, a2, R1, ng, lam, Lmax, Lmin = 0.05, Pmax, R2max = 0.98, xmax = 0.8, etaA, etaB, sigma, f, n::Int = 13, rounds::Int = 9)
    mk(L, R2, sp) = OPO(; eta, L, R1, R2, a1, a2, P = sp^2, ng, lam)
    function cost(o)
        opo_rt(o) * exp(opo_gain(o)) <= xmax || return Inf, 1.0
        Vm, Vp = opo_quadratures(o; f); t = best_pad(Vm, Vp, etaA, etaB, sigma)
        pair_variance(Vm, Vp, etaA * t, etaB, sigma), t
    end
    lo = [Lmin, 0.0, 0.0]; hi = [Lmax, R2max, sqrt(Pmax)]; a, b = copy(lo), copy(hi); best = (Inf, 1.0, lo)
    for _ in 1:rounds
        for L in range(a[1], b[1]; length = n), R2 in range(a[2], b[2]; length = n), sp in range(a[3], b[3]; length = n)
            s, t = cost(mk(L, R2, sp)); s < best[1] - 1e-13 && (best = (s, t, [L, R2, sp]))
        end
        w = (b .- a) .* 0.25; a = max.(lo, best[3] .- w); b = min.(hi, best[3] .+ w)
    end
    (opo = mk(best[3]...), pad = best[2], s = best[1])
end

# ================================================================== 6. the tool: specification -> design
const CV_SPEC_FORMAT = "cv-qpu-spec/1"
const CV_DESIGN_FORMAT = "cv-qpu-design/1"
num(v, src) = obj("value" => v, "source" => src)
"Example specification. Every number carries its source; those that start with ASSUMED have no measurement or simulation behind them here."
cv_example_spec(; eta = 122.5483, cell_dB = 0.05522238, cell_worst_dB = 0.2047504, crossing_dB = 0.0116, path_dB = (3.0, 4.6)) = obj(
    "format" => CV_SPEC_FORMAT, "name" => "pg-cv-qpu", "q" => [2, 3, 4],
    "targets" => obj("nullifier_dB" => 10.0, "entanglement_margin_dB" => 0.0),
    "source" => obj(
        "wavelength_um" => num(1.311, "as the switch"),
        "eta_per_W_cm2" => num(eta, "computed: shga_guide(0.8, 0.6), results/shg_act/keys_guide.toml"),
        "group_index" => num(2.25, "ASSUMED; sets the bandwidth only"),
        "loss_signal_dB_cm" => num(0.1, "ASSUMED (0.2 reported in arXiv:2508.08599)"),
        "loss_pump_dB_cm" => num(0.3, "ASSUMED"),
        "back_mirror" => num(0.995, "ASSUMED"),
        "max_length_cm" => num(0.5, "ASSUMED limit of film thickness and poling uniformity: 0.1 nm of thickness over it is 0.9 rad"),
        "max_total_pump_W" => num(0.1, "ASSUMED limit at 655 nm for the whole chip"),
        "max_threshold_fraction" => num(0.8, "design rule: round-trip gain of the antisqueezed quadrature"),
        "sideband_Hz" => num(1e8, "chosen: highest measurement frequency")),
    "optics" => obj(
        "chip_coupling_dB" => num(0.5, "ASSUMED: source chip to interferometer chip"),
        "cell_dB" => num(cell_dB, "simulated: epic_ocs/out/fdtd/optics.json"),
        "cell_worst_dB" => num(cell_worst_dB, "simulated: epic_ocs/out/fdtd/optics.json"),
        "crossing_dB" => num(crossing_dB, "2D FDTD: epic_ocs/out/fdtd/optics.json"),
        "angle_error_rad" => num(0.01, "ASSUMED rms error of a cell angle"),
        "switch_path_dB" => obj("value" => collect(path_dB), "source" => "computed: epic_ocs/out/light_checks.txt (best, worst path)")),
    "detection" => obj(
        "responsivity_A_W" => num(0.9, "photodiode model of the chip at 1.31 um"),
        "electronic_noise" => num(0.01, "ASSUMED: dark noise over shot noise, counted as loss"),
        "phase_noise_rad" => num(0.02, "ASSUMED rms, each homodyne detector"),
        "local_oscillator_W" => num(1e-3, "ASSUMED per detector")))

val(s, a, b) = (haskey(s, a) && haskey(s[a], b) && haskey(s[a][b], "value")) ? s[a][b]["value"] : throw(ArgumentError("specification: $a.$b.value is missing"))
"Quantum efficiency of a photodiode from its responsivity (A/W) at lam (um)."
quantum_efficiency(R, lam) = R * 1.239841984 / lam

"Transmissions of the two halves for order n: coupling, 50:50 cell, n-1 crossings (separating the halves), n mesh cells (B only), detector."
function budget(spec, n)
    o(k) = Float64(val(spec, "optics", k)); lam = val(spec, "source", "wavelength_um")
    qe = quantum_efficiency(val(spec, "detection", "responsivity_A_W"), lam); qe <= 1 || throw(ArgumentError("responsivity gives a quantum efficiency above 1"))
    cp, cell, cr = undB(o("chip_coupling_dB")), undB(o("cell_dB")), undB(o("crossing_dB"))
    det = qe / (1 + val(spec, "detection", "electronic_noise")); common = cp * cell * cr^(n - 1) * det
    (coupling = cp, splitter = cell, crossings = cr^(n - 1), mesh = cell^n, detector = det, A = common, B = common * cell^n)
end
const DBCM = log(10) / 10                                        # dB/cm -> 1/cm
function source_problem(spec, n, etaA, etaB; Ptot = val(spec, "source", "max_total_pump_W"), R2max = 0.98)
    s(k) = Float64(val(spec, "source", k))
    optimise_source(; eta = s("eta_per_W_cm2"), a1 = DBCM * s("loss_signal_dB_cm"), a2 = DBCM * s("loss_pump_dB_cm"), R1 = s("back_mirror"), ng = s("group_index"), lam = s("wavelength_um"),
        Lmax = s("max_length_cm"), Pmax = Ptot / 2n, R2max, xmax = s("max_threshold_fraction"), etaA, etaB, sigma = Float64(val(spec, "detection", "phase_noise_rad")), f = s("sideband_Hz"))
end
"Smallest total pump (W) that comes within `tol` dB of variance s0. NaN if out of reach."
function cheapest_pump(spec, n, b, s0; tol = 0.1)
    ok(P) = dB(source_problem(spec, n, b.A, b.B; Ptot = P).s) >= dB(s0) - tol
    hi = Float64(val(spec, "source", "max_total_pump_W")); ok(hi) || return NaN; lo = 0.0
    for _ in 1:14; m = (lo + hi) / 2; ok(m) ? (hi = m) : (lo = m); end
    hi
end

"""design_one(spec, q) -> NamedTuple with everything computed for one plane."""
function design_one(spec, q::Int; draws::Int = 8)
    P = Plane(q); n = P.n; M = plane_unitary(P); mesh = mesh_decompose(M'); b = budget(spec, n); sg = Float64(val(spec, "detection", "phase_noise_rad"))
    src = source_problem(spec, n, b.A, b.B); o = src.opo; Vm, Vp = opo_quadratures(o; f = Float64(val(spec, "source", "sideband_Hz")))
    cell = undB(val(spec, "optics", "cell_dB")); eA = b.A * src.pad; eB = b.B / b.mesh
    state(; extra = 1.0, kw...) = cluster_state(Vm, Vp, M; etaA = eA, etaB = eB * extra, T = mesh_transfer(mesh; eta = cell, kw...), sigma = sg)
    V = state(); s = nullifiers(V, M)
    rng = Xoshiro(1); e = Float64(val(spec, "optics", "angle_error_rad")); worst = 0.0; margin = Inf; Vw = V
    pairs = [(i, j) for i in 0:n-1 for j in i+1:n-1]
    for _ in 1:draws
        W = state(err = e .* randn(rng, length(mesh.cells))); sw = nullifiers(W, M)
        margin = min(margin, vlf_margin(sw, M, P)); maximum(sw) > worst && (worst = maximum(sw); Vw = W)
    end
    prog, en0 = optimise_program(V, P); k = line_through(P, 0, 1)
    en = minimum(pair_negativity(Vw, P, i, j, prog) for (i, j) in pairs)
    s1 = source_problem(spec, n, b.A, b.B; R2max = 0.0).s
    # (a) the squeezed B half crosses the switch: optimised again for that loss
    through = map(val(spec, "optics", "switch_path_dB")) do L
        t = undB(L); r = source_problem(spec, n, b.A, b.B * t); va = opo_quadratures(r.opo; f = Float64(val(spec, "source", "sideband_Hz")))
        W = cluster_state(va..., M; etaA = b.A * r.pad, etaB = eB * t, T = mesh_transfer(mesh; eta = cell), sigma = sg)
        (loss = Float64(L), cap = dB(1 - t), dB = dB(maximum(nullifiers(W, M))), margin = vlf_margin(nullifiers(W, M), M, P), en = optimise_program(W, P)[2])
    end
    (P = P, M = M, mesh = mesh, b = b, src = src, Vm = Vm, Vp = Vp, V = V, dB = dB(maximum(s)), dB_err = dB(worst), margin = margin, en = en, en_ideal = en0, en_plain = pair_negativity(V, P, 0, 1),
     program = prog, dB_no_mirror = dB(s1), en_direct = direct_pair(Vm, Vp, b, sg), dB_unbalanced = dB(maximum(nullifiers(state(balanced = false), M))),
     bipartite = log_negativity(V, 1:n), through = through, example = (0, 1, k))
end
"Entanglement of one two-mode-squeezed pair with the losses of the A half on both arms: what the same source gives without plane or mesh."
direct_pair(Vm, Vp, b, sg) = log_negativity(cluster_state(Vm, Vp, ones(1, 1); etaA = b.A, etaB = b.A, sigma = sg), [1])

"Nullifier squeezing (dB) for order n when single items of the loss budget are made ideal, and when all of `improved` are applied: what limits the design."
function limits(spec, n)
    base = budget(spec, n); f(s2) = (b = budget(s2, n); dB(source_problem(s2, n, b.A, b.B).s))
    with(chg...) = (s2 = deepcopy(spec); for (a, k, v) in chg; s2[a][k]["value"] = v; end; s2)
    lam = val(spec, "source", "wavelength_um"); ideal = lam / 1.239841984
    Any["as specified" => f(spec), "detector ideal" => f(with(("detection", "responsivity_A_W", ideal * (1 - 1e-12)), ("detection", "electronic_noise", 0.0))),
        "chip coupling lossless" => f(with(("optics", "chip_coupling_dB", 0.0))), "mesh cells lossless" => f(with(("optics", "cell_dB", 0.0))),
        "guides lossless" => f(with(("source", "loss_signal_dB_cm", 0.0), ("source", "loss_pump_dB_cm", 0.0), ("source", "back_mirror", 1.0))), "no phase noise" => f(with(("detection", "phase_noise_rad", 0.0))),
        "cells at their worst wavelength" => f(with(("optics", "cell_dB", val(spec, "optics", "cell_worst_dB")))),
        "detector 99 %, coupling 0.05 dB, cell 0.01 dB, 5 mrad" => f(with(("detection", "responsivity_A_W", 0.99ideal), ("detection", "electronic_noise", 0.001), ("optics", "chip_coupling_dB", 0.05), ("optics", "cell_dB", 0.01), ("optics", "crossing_dB", 0.002), ("detection", "phase_noise_rad", 0.005)))]
end

"""cv_design(spec) -> (design, runs): design is the JSON object, runs the NamedTuple of each plane order. `spec` is a Dict (parsed JSON) of format $(CV_SPEC_FORMAT)."""
function cv_design(spec::AbstractDict)
    get(spec, "format", nothing) == CV_SPEC_FORMAT || throw(ArgumentError("specification: format must be \"$(CV_SPEC_FORMAT)\""))
    qs = get(spec, "q", nothing); qs isa AbstractVector && !isempty(qs) && all(q -> q in (2, 3, 4), qs) || throw(ArgumentError("specification: q must list some of 2, 3, 4"))
    runs = [design_one(spec, Int(q)) for q in qs]; T = spec["targets"]
    best = argmax(r -> r.dB_err, runs); o = best.src.opo; n = best.P.n; b = best.b
    a1max = DBCM * val(spec, "source", "loss_signal_dB_cm")
    drive = shg_drive(o.P, o.eta, val(spec, "source", "max_length_cm")); sw = undB(maximum(val(spec, "optics", "switch_path_dB"))); lo = Float64(val(spec, "detection", "local_oscillator_W"))
    laser = 2n * (drive + lo) / sw
    lim = limits(spec, n); pmin = cheapest_pump(spec, n, b, best.src.s)
    i, j, k = best.example; ang = pair_program(best.P, i, j, best.program)
    meets_dB = best.dB_err >= T["nullifier_dB"]; meets_m = best.margin >= T["entanglement_margin_dB"]
    row(r) = obj("q" => r.P.q, "modes" => 2r.P.n, "sources" => 2r.P.n, "mesh_cells" => length(r.mesh.cells), "nullifier_dB" => r.dB, "nullifier_dB_angle_errors" => r.dB_err,
        "entanglement_margin_dB" => r.margin, "pair_ebits_worst" => r.en, "squeezed_light_through_switch" => [obj("switch_dB" => t.loss, "nullifier_dB" => t.dB, "entanglement_margin_dB" => t.margin) for t in r.through])
    d = obj("format" => CV_DESIGN_FORMAT, "name" => get(spec, "name", ""), "conventions" => "quadratures (x, p), vacuum variance 1; points and lines 0-based; angles in rad",
        "plane" => obj("q" => best.P.q, "points" => n, "difference_set" => best.P.D, "weight_incident" => best.M[best.P.D[1]+1, 1], "weight_other" => minimum(best.M)),
        "source" => obj("count" => 2n, "guide_um" => [0.8, 0.6], "length_cm" => o.L, "back_mirror" => o.R1, "output_mirror" => o.R2, "pump_W" => o.P, "total_pump_W" => 2n * o.P,
            "threshold_W" => opo_threshold(o), "single_pass_gain_r" => opo_gain(o), "finesse" => opo_finesse(o), "linewidth_Hz" => opo_linewidth(o), "escape_efficiency" => opo_escape(o),
            "squeezing_dB" => dB(best.Vm), "antisqueezing_dB" => -dB(best.Vp), "nullifier_dB_best" => best.dB, "nullifier_dB_best_no_output_mirror" => best.dB_no_mirror,
            "total_pump_W_within_0.1_dB" => pmin),
        "mesh" => obj("modes" => n, "depth" => mesh_depth(best.mesh), "cells" => [obj("layer" => l, "mode" => m, "theta" => t, "cross_power" => sin(t)^2) for (l, m, t) in best.mesh.cells],
            "output_phase" => [s < 0 ? π : 0.0 for s in best.mesh.signs], "balanced_by_dummy_cells" => true),
        "homodyne_program" => obj("rule" => "to entangle points i and j read every other mode at the angle of its class (quadrature x cos + p sin); feed the outcomes forward as displacements",
            "class_angles" => obj("line_through_both" => best.program[1], "lines_through_one" => best.program[2], "other_lines" => best.program[3], "other_points_on_common_line" => best.program[4], "other_points" => best.program[5]),
            "example" => obj("points" => [i, j], "line" => k, "angle_points" => [isnan(t) ? nothing : t for t in ang[1:n]], "angle_lines" => ang[n+1:2n], "ebits" => best.en_ideal, "ebits_common_line_in_p_rest_in_x" => best.en_plain,
                "ebits_direct_pair_same_source" => best.en_direct),
            "line_of_pair" => [[a == c ? -1 : line_through(best.P, a, c) for c in 0:n-1] for a in 0:n-1]),
        "loss_budget_dB" => obj("chip_coupling" => dB(b.coupling), "splitter" => dB(b.splitter), "crossings" => dB(b.crossings), "mesh" => dB(b.mesh), "detector" => dB(b.detector),
            "padding_point_half" => dB(best.src.pad), "point_half" => dB(b.A * best.src.pad), "line_half" => dB(b.B)),
        "classical_light" => obj("doubler_input_W_per_source" => drive, "local_oscillator_W_per_detector" => lo, "switch_dB" => dB(sw), "laser_W_1311nm" => laser),
        "limits_nullifier_dB" => [obj("change" => c, "nullifier_dB" => v) for (c, v) in lim],
        "candidates" => row.(runs),
        "verdict" => obj("nullifier_dB" => best.dB_err, "target_nullifier_dB" => T["nullifier_dB"], "meets_nullifier" => meets_dB, "entanglement_margin_dB" => best.margin, "fully_inseparable" => best.margin > 0,
            "meets_entanglement" => meets_m, "meets_all" => meets_dB && meets_m, "fault_tolerant" => false, "classically_simulable" => true,
            "note" => "Gaussian states with homodyne detection only: classically simulable, no non-Gaussian resource is designed. The 10 dB reference is the relaxed GKP threshold of arXiv:1712.00294; arXiv:2101.03014 needs 12.7 dB."))
    (design = d, runs = runs, best = best, limits = lim, pmin = pmin, laser = laser, drive = drive)
end
end # module
