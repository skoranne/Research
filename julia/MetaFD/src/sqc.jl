# Superconducting-qubit design physics (add-on file, not part of the MetaFD module; include it, then `using .SQC` or
# refer to SQC.f). Used by the studio page gui/server/sqc_api.jl and tested by test/t_sqc.jl (core) and
# gui/test/t_sqc.jl (studio).
#
#   Josephson junction   Ambegaokar–Baratoff Ic·Rn = (πΔ/2e) tanh(Δ/2kT) [AB 1963], BCS Δ0 = 1.764 kB Tc, EJ = ħIc/2e,
#                        LJ = ħ/(2e Ic), area = Ic / Jc; symmetric / asymmetric dc-SQUID EJ(Φ) (Koch et al. 2007 eq. 2.18).
#   Transmon / CPB       H = 4EC (n̂ − ng)² − EJ cos φ̂ in the charge basis |n|, |n| ≤ N (exact up to truncation; the
#                        spectrum converges super-exponentially in N). Mathieu link: E = EC·a with q = −EJ/(2EC) and
#                        Floquet exponent ν = −2ng (Koch eq. 2.8–2.10); `mathieu_polish` solves the untruncated
#                        three-term continued fraction for the characteristic value independently of the matrix.
#                        Koch asymptotics (eq. 2.11, 2.16) for EJ/EC ≫ 1. EC = e²/(2CΣ).
#   Readout / coupling   g from β = Cg/CΣ: ħg_ij = 2βe V⁰rms ⟨i|n̂|j⟩, V⁰rms = √(ħωr/2Cr) (Koch eq. 3.2–3.3); dispersive
#                        shift χ = χ01 − χ12/2, χij = g_ij²/(ωij − ωr) (Koch eq. 3.8) and an exact (RWA, multilevel)
#                        diagonalisation for comparison; Purcell T1 = (Δ/g)²/κ (Houck et al. 2008); CPW ε_eff and Z0
#                        by conformal mapping (Simons 2001, ch. 2: zero-thickness conductors, infinite ground, substrate
#                        of thickness h); λ/4 resonator f = c/(4ℓ√ε_eff), lumped Cr = C'ℓ/2, Lr = 8L'ℓ/π² (Göppl et al.
#                        2008). Two qubits: direct capacitive J, resonator-bus J (Majer et al. 2007), static ZZ for
#                        exchange-coupled transmons, with an exact two-transmon diagonalisation to check it.
#   Gates / fidelity     CZ through |11⟩–|02⟩ (t = π/(√2 J)), iSWAP (t = π/(2J)), cross resonance; coherence-limited
#                        average gate infidelity 1 − F = d/(d+1) · Σ_q (t/2)(1/T1 + 1/Tφ) (Abad et al. 2022), 1/Tφ = 1/T2 − 1/(2T1).
#
# Units: SI for circuit quantities (A, Ω, V, F, H, J); Hamiltonian energies E/h in GHz unless a name says otherwise.
# Not modelled: kinetic inductance, TLS / dielectric loss, quasiparticles, radiation, flux / charge noise spectra beyond
# the simple sensitivity estimates, higher resonator modes, junction non-sinusoidal current-phase relation.
module SQC

using LinearAlgebra

# CODATA 2018 (exact SI defining constants, ε0 and μ0 measured)
const qe = 1.602176634e-19
const hP = 6.62607015e-34
const ħ = hP / 2π
const kB = 1.380649e-23
const Φ0 = hP / (2qe)
const c0 = 299_792_458.0
const ε0 = 8.8541878128e-12
const μ0 = 1.25663706212e-6
const η0 = μ0 * c0

J_to_GHz(E) = E / hP / 1e9
GHz_to_J(f) = f * 1e9 * hP

pos(x, name) = (x isa Real && isfinite(x) && x > 0) || throw(ArgumentError("$(name) must be a positive finite number, got $(x)"))
nonneg(x, name) = (x isa Real && isfinite(x) && x >= 0) || throw(ArgumentError("$(name) must be ≥ 0, got $(x)"))

# ================================================================== Josephson junction
"BCS zero-temperature gap Δ0 = 1.764 kB Tc (J)."
bcs_gap(Tc) = (pos(Tc, "Tc"); 1.764 * kB * Tc)

"""Gap at temperature T: Δ(T) = Δ0 tanh(1.74 √(Tc/T − 1)) (standard interpolation of the BCS gap equation, within ~2 %
of the exact BCS curve); 0 at T ≥ Tc."""
function gap_T(Δ0, Tc, T)
    nonneg(T, "T"); pos(Δ0, "Δ0"); pos(Tc, "Tc")
    T == 0 && return Δ0
    T >= Tc && return 0.0
    Δ0 * tanh(1.74 * sqrt(Tc / T - 1))
end

"Ambegaokar–Baratoff product Ic·Rn = (πΔ/2e) tanh(Δ/2kT) (V); T = 0 gives πΔ/2e."
function ab_icrn(Δ; T = 0.0)
    pos(Δ, "Δ"); nonneg(T, "T")
    th = T == 0 ? 1.0 : tanh(Δ / (2kB * T))
    π * Δ / (2qe) * th
end
ic_from_rn(Rn; Δ, T = 0.0) = (pos(Rn, "Rn"); ab_icrn(Δ; T) / Rn)
rn_from_ic(Ic; Δ, T = 0.0) = (pos(Ic, "Ic"); ab_icrn(Δ; T) / Ic)
"Josephson energy EJ = ħIc/(2e) = Φ0 Ic/2π (J)."
ej_from_ic(Ic) = (pos(Ic, "Ic"); ħ * Ic / (2qe))
ic_from_ej(EJ) = (pos(EJ, "EJ"); 2qe * EJ / ħ)
"Josephson inductance LJ = Φ0/(2π Ic) (H)."
lj_from_ic(Ic) = (pos(Ic, "Ic"); ħ / (2qe * Ic))

"""Junction summary from one of Ic (A), Rn (Ω) or EJ (GHz), with critical-current density Jc (A/m²) for the area and the
specific capacitance cs (F/m²) for C_J. Tc in K, T in K (AB with Δ(T))."""
function junction(; Tc = 1.2, T = 0.0, Ic = nothing, Rn = nothing, EJ_GHz = nothing, Jc = 2.0e5, cs = 0.05)
    Δ0 = bcs_gap(Tc); Δ = gap_T(Δ0, Tc, T)
    Δ > 0 || throw(ArgumentError("T = $(T) K ≥ Tc = $(Tc) K: no superconducting gap"))
    n = count(!isnothing, (Ic, Rn, EJ_GHz))
    n == 1 || throw(ArgumentError("give exactly one of Ic, Rn, EJ_GHz"))
    pos(Jc, "Jc"); nonneg(cs, "cs")
    ic = Ic !== nothing ? (pos(Ic, "Ic"); Float64(Ic)) : Rn !== nothing ? ic_from_rn(Rn; Δ, T) : ic_from_ej(GHz_to_J(EJ_GHz))
    rn = rn_from_ic(ic; Δ, T)
    area = ic / Jc
    (Tc = Tc, T = T, Δ0_ueV = Δ0 / qe * 1e6, Δ_ueV = Δ / qe * 1e6, IcRn_uV = ab_icrn(Δ; T) * 1e6, Ic = ic, Rn = rn,
     EJ_GHz = J_to_GHz(ej_from_ic(ic)), LJ = lj_from_ic(ic), area_um2 = area * 1e12, Jc = Jc, CJ = cs * area)
end

"""dc-SQUID Josephson energy EJ(Φ) = EJΣ |cos(πΦ/Φ0)| √(1 + d² tan²(πΦ/Φ0)), d = (EJ2 − EJ1)/(EJ1 + EJ2) (Koch eq. 2.18;
loop inductance neglected). `phi` in units of Φ0."""
function squid_ej(EJsum, d, phi)
    nonneg(EJsum, "EJΣ"); (-1 <= d <= 1) || throw(ArgumentError("asymmetry d must be in [-1, 1], got $(d)"))
    x = π * phi
    # √(cos² + d² sin²) form: equal to |cos|√(1 + d² tan²) and finite at Φ = Φ0/2
    EJsum * sqrt(cos(x)^2 + d^2 * sin(x)^2)
end
squid_asym(EJ1, EJ2) = (EJ2 - EJ1) / (EJ1 + EJ2)

# ================================================================== transmon / Cooper-pair box
"Charging energy EC = e²/(2CΣ), returned as E/h in GHz."
ec_from_c(CΣ) = (pos(CΣ, "CΣ"); J_to_GHz(qe^2 / (2CΣ)))
"CΣ (F) from EC (GHz)."
c_from_ec(EC) = (pos(EC, "EC"); qe^2 / (2GHz_to_J(EC)))

"Charge-basis Hamiltonian H = 4EC(n − ng)² − (EJ/2)(|n⟩⟨n+1| + h.c.), n = −N..N (SymTridiagonal)."
function charge_hamiltonian(EJ, EC, ng, N::Integer)
    nonneg(EJ, "EJ"); pos(EC, "EC"); isfinite(ng) || throw(ArgumentError("ng must be finite"))
    N >= 1 || throw(ArgumentError("N must be ≥ 1"))
    ns = -N:N
    SymTridiagonal([4EC * (n - ng)^2 for n in ns], fill(-EJ / 2, 2N))
end

"Default charge cutoff: wide enough that the levels used here are converged to machine precision (checked in the tests)."
default_N(EJ, EC) = max(20, ceil(Int, 4 * (max(EJ, 0) / EC)^0.25 + 12))

"Lowest `nlev` eigenvalues (GHz) of the charge-basis Hamiltonian."
function levels(EJ, EC; ng = 0.0, N = default_N(EJ, EC), nlev = 6)
    H = charge_hamiltonian(EJ, EC, ng, N)
    nlev = min(nlev, 2N + 1)
    eigvals(H, 1:nlev)
end

"Eigenvalues and eigenvectors (columns, charge basis n = −N..N)."
function eigsys(EJ, EC; ng = 0.0, N = default_N(EJ, EC), nlev = 6)
    H = charge_hamiltonian(EJ, EC, ng, N)
    nlev = min(nlev, 2N + 1)
    F = eigen(H, 1:nlev)
    F.values, F.vectors
end

"Charge matrix elements ⟨i|n̂|j⟩ (i, j = 0..nlev−1), real gauge."
function n_matrix(EJ, EC; ng = 0.0, N = default_N(EJ, EC), nlev = 6)
    _, V = eigsys(EJ, EC; ng, N, nlev)
    nop = Diagonal(collect(Float64, -N:N))
    V' * nop * V
end

"f01, f12, α = f12 − f01 (GHz) at offset charge ng."
function spectrum(EJ, EC; ng = 0.0, N = default_N(EJ, EC))
    E = levels(EJ, EC; ng, N, nlev = 3)
    f01 = E[2] - E[1]; f12 = E[3] - E[2]
    (f01 = f01, f12 = f12, alpha = f12 - f01, E = E)
end

"Charge dispersion ε_m = E_m(ng = 1/2) − E_m(ng = 0) (GHz), m = 0, 1, ... (Koch eq. 2.12)."
function charge_dispersion(EJ, EC, m::Integer; N = default_N(EJ, EC))
    a = levels(EJ, EC; ng = 0.5, N, nlev = m + 1)[m+1]
    b = levels(EJ, EC; ng = 0.0, N, nlev = m + 1)[m+1]
    a - b
end

"Koch asymptotic charge dispersion ε_m ≈ (−1)^m EC 2^(4m+5)/m! √(2/π) (EJ/2EC)^(m/2+3/4) e^(−√(8EJ/EC)) (eq. 2.16)."
koch_dispersion(EJ, EC, m::Integer) =
    (-1)^m * EC * 2.0^(4m + 5) / factorial(m) * sqrt(2 / π) * (EJ / (2EC))^(m / 2 + 3 / 4) * exp(-sqrt(8EJ / EC))

"Koch asymptotic level E_m ≈ −EJ + √(8EJEC)(m + 1/2) − (EC/12)(6m² + 6m + 3) (eq. 2.11)."
koch_level(EJ, EC, m) = -EJ + sqrt(8EJ * EC) * (m + 0.5) - EC / 12 * (6m^2 + 6m + 3)

"""Solve the transmon for (EJ, EC) given f01 (GHz) and the ratio r = EJ/EC, using the exact (charge-basis) spectrum at
ng = 0. Returns (EJ, EC)."""
function design_from_f01(f01, r; N = nothing)
    pos(f01, "f01"); pos(r, "EJ/EC")
    g(EC) = (EJ = r * EC; NN = N === nothing ? default_N(EJ, EC) : N; spectrum(EJ, EC; N = NN).f01 - f01)
    lo = 1e-6 * f01; hi = 10 * f01               # f01 is increasing in EC at fixed ratio
    g(lo) < 0 < g(hi) || throw(ArgumentError("no EC solves f01 = $(f01) GHz at EJ/EC = $(r)"))
    for _ in 1:200
        mid = (lo + hi) / 2
        g(mid) < 0 ? (lo = mid) : (hi = mid)
        hi - lo < 1e-15 * hi && break
    end
    EC = (lo + hi) / 2
    (EJ = r * EC, EC = EC)
end

"EJ (GHz) giving the exact f01 (GHz) at a fixed EC (bisection; f01 grows monotonically with EJ)."
function ej_for_f01(f01, EC)
    pos(f01, "f01"); pos(EC, "EC")
    lo = 0.0; hi = max(1.0, (f01 + EC)^2 / (8EC)) * 4
    spectrum(hi, EC).f01 > f01 || throw(ArgumentError("f01 = $(f01) GHz not reachable at EC = $(EC) GHz"))
    for _ in 1:200
        m = (lo + hi) / 2
        spectrum(m, EC).f01 < f01 ? (lo = m) : (hi = m)
        hi - lo < 1e-14 * hi && break
    end
    (lo + hi) / 2
end

# ---------------------------------------------------------------- Mathieu characteristic values (independent of the matrix)
"""Characteristic function of the Mathieu–Floquet recurrence (a − (ν+2n)²) c_n = q (c_{n+1} + c_{n−1}), centred on index
n0 and evaluated as two continued fractions to `depth` terms on each side: f(a) = a − (ν+2n0)² − q (R₊ + R₋). A root of f is
a characteristic value a_ν(q) of y'' + (a − 2q cos 2x) y = 0 with Floquet solution e^{iνx} × π-periodic."""
function mathieu_cf(a, ν, q, n0::Integer; depth = 200)
    d(n) = (ν + 2n)^2
    R = 0.0
    for n in n0+depth:-1:n0+1
        R = q / (a - d(n) - q * R)
    end
    L = 0.0
    for n in n0-depth:n0-1
        L = q / (a - d(n) - q * L)
    end
    a - d(n0) - q * (R + L)
end

"""Polish a characteristic value of the Mathieu–Floquet problem from a starting guess a0 by secant iteration on the
continued fraction (no matrix truncation). Returns (a, residual, iterations)."""
function mathieu_polish(a0, ν, q, n0::Integer; depth = 200, tol = 1e-14)
    f(a) = mathieu_cf(a, ν, q, n0; depth)
    x0 = a0; x1 = a0 + 1e-7 * max(1.0, abs(a0))
    f0 = f(x0); f1 = f(x1)
    it = 0
    for k in 1:100
        it = k
        f1 == f0 && break
        x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
        x0, f0 = x1, f1
        x1 = x2; f1 = f(x1)
        abs(x1 - x0) <= tol * max(1.0, abs(x1)) && break
    end
    (a = x1, residual = f1, iterations = it)
end

"""Transmon level E_m(ng) (GHz) from the Mathieu characteristic value: E = EC · a_ν(q), q = −EJ/(2EC), ν = −2ng, centred on
the dominant charge state of the matrix eigenvector, polished on the untruncated continued fraction."""
function mathieu_level(EJ, EC, ng, m; N = default_N(EJ, EC))
    vals, V = eigsys(EJ, EC; ng, N, nlev = m + 1)
    n0 = (-N:N)[argmax(abs.(V[:, m+1]))]
    r = mathieu_polish(vals[m+1] / EC, -2ng, -EJ / (2EC), n0)
    EC * r.a
end

# ---------------------------------------------------------------- phase-basis solver (independent cross-check)
"""Phase-grid solver of the same Hamiltonian: ψ on φ_j = −π + 2πj/M with the twisted boundary condition
ψ(φ + 2π) = e^{2πi ng} ψ(φ) (offset charge as a gauge twist), −4EC d²/dφ² by the fourth-order five-point stencil and
the potential −EJ cos φ_j. Independent of the charge basis (different basis and discretisation; error O((2π/M)⁴)).
Returns (E (GHz, lowest nlev), φ grid, ψ (columns, Σ|ψ|² = 1), V(φ) (GHz))."""
function phase_solve(EJ, EC, ng; M::Integer = 128, nlev = 4)
    nonneg(EJ, "EJ"); pos(EC, "EC"); M >= 16 || throw(ArgumentError("M must be ≥ 16"))
    hφ = 2π / M
    φ = [-π + hφ * j for j in 0:M-1]
    V = -EJ .* cos.(φ)
    t = 4EC / (12hφ^2)
    tw = cis(2π * ng)                              # ψ_{j+M} = e^{2πi ng} ψ_j
    H = zeros(ComplexF64, M, M)
    for j in 1:M
        H[j, j] = 30t + V[j]
        for (o, c) in ((1, -16t), (2, t))           # couplings to j ± o
            k = j + o
            ph = k > M ? tw : one(tw); k = k > M ? k - M : k
            H[j, k] += c * ph; H[k, j] += c * conj(ph)
        end
    end
    nlev = min(nlev, M)
    F = eigen(Hermitian(H), 1:nlev)
    (E = F.values, φ = φ, ψ = F.vectors, V = V)
end

"⟨cos φ⟩ of level m from the phase-grid eigenvector (for the ground state of a transmon ≈ 1 − √(2EC/EJ)/2)."
phase_cos_expect(r, m) = real(sum(abs2.(r.ψ[:, m+1]) .* cos.(r.φ)))

# ---------------------------------------------------------------- flux-tunable transmon
"f01(Φ) of a SQUID transmon (GHz): EJ(Φ) from `squid_ej`, exact charge-basis spectrum at ng."
function tunable_f01(EJsum, d, EC, phis; ng = 0.0)
    [let EJ = squid_ej(EJsum, d, φ)
         EJ <= 0 ? NaN : spectrum(EJ, EC; ng).f01
     end for φ in phis]
end

"""Flux sensitivity |∂f01/∂Φ| (GHz/Φ0, central difference) and a 1/f flux-noise dephasing estimate
Tφ ≈ 1 / (2π |∂f01/∂Φ| A_Φ √(2|ln(2π f_ir t)|)), A_Φ in Φ0 (Ithier et al. 2005; Koch eq. 2.21 form)."""
function flux_dephasing(EJsum, d, EC, phi; AΦ = 2e-6, f_ir = 1.0, t = 10e-6, ng = 0.0)
    δ = 1e-5
    s = abs(tunable_f01(EJsum, d, EC, [phi + δ]; ng)[1] - tunable_f01(EJsum, d, EC, [phi - δ]; ng)[1]) / (2δ)
    Γ = 2π * s * 1e9 * AΦ * sqrt(2abs(log(2π * f_ir * t)))
    (dfdphi_GHz = s, Tphi = Γ > 0 ? 1 / Γ : Inf)
end

# ================================================================== CPW and resonator
"Complete elliptic integral of the first kind K(k) (modulus k) by the arithmetic–geometric mean."
function ellipk(k)
    (0 <= k < 1) || throw(ArgumentError("ellipk: modulus must be in [0, 1), got $(k)"))
    a = 1.0; b = sqrt((1 - k) * (1 + k))
    for _ in 1:60
        abs(a - b) <= 4eps(a) && break
        a, b = (a + b) / 2, sqrt(a * b)
    end
    π / (2a)
end
"K(k')/K(k) with k' = √(1 − k²)."
kratio(k) = ellipk(sqrt((1 - k) * (1 + k))) / ellipk(k)

"""CPW (centre width w, gaps s, zero-thickness metal, infinitely wide grounds) on a substrate εr of thickness h (Inf =
semi-infinite), air above (Simons 2001, eq. 2.29–2.33). Returns (eeff, Z0 (Ω), C′ (F/m), L′ (H/m), vph (m/s))."""
function cpw(w, s, εr; h = Inf)
    pos(w, "w"); pos(s, "s"); pos(εr, "εr"); (h isa Real && h > 0) || throw(ArgumentError("h must be > 0 (Inf = semi-infinite), got $(h)"))
    εr >= 1 || throw(ArgumentError("εr must be ≥ 1"))
    k0 = w / (w + 2s)
    q = if isinf(h)
        0.5
    else
        k1 = sinh(π * w / (4h)) / sinh(π * (w + 2s) / (4h))
        0.5 * kratio(k0) / kratio(k1)                       # K(k1)/K(k1') · K(k0')/K(k0) / 2
    end
    eeff = 1 + (εr - 1) * q
    Z0 = η0 / (4sqrt(eeff)) * kratio(k0)
    vph = c0 / sqrt(eeff)
    (eeff = eeff, Z0 = Z0, Cl = 1 / (vph * Z0), Ll = Z0 / vph, vph = vph, k0 = k0)
end

"""Coplanar strips (two strips of width w, gap s, zero thickness) on a substrate εr (semi-infinite): capacitance per
length C′ = ε0 εeff K(k′)/K(k), k = s/(s + 2w), εeff = (εr + 1)/2 (Gupta et al. 1996, CPS)."""
cps_cl(w, s, εr) = (pos(w, "w"); pos(s, "s"); ε0 * (εr + 1) / 2 * kratio(s / (s + 2w)))

"""One edge of a coplanar strip of width w facing a ground plane across a gap s (half of a CPW): capacitance per length
C′ = 2 ε0 εeff K(k)/K(k′), k = w/(w + 2s), εeff = (εr + 1)/2."""
edge_cl(w, s, εr) = (pos(w, "w"); pos(s, "s"); 2ε0 * (εr + 1) / 2 / kratio(w / (w + 2s)))

"""λ/4 CPW resonator of length ℓ (m): f0 = vph/(4ℓ), lumped equivalent near f0: Cr = C′ℓ/2, Lr = 8L′ℓ/π² (Göppl 2008)."""
function quarter_wave(ℓ, w, s, εr; h = Inf)
    pos(ℓ, "length")
    c = cpw(w, s, εr; h)
    f0 = c.vph / (4 * ℓ)
    Cr = c.Cl * ℓ / 2; Lr = 8c.Ll * ℓ / π^2
    (f0 = f0, Cr = Cr, Lr = Lr, Z0 = c.Z0, eeff = c.eeff, length = ℓ, Zr = sqrt(Lr / Cr))
end
"Length of the λ/4 resonator for f0 (Hz)."
quarter_wave_length(fres, w, s, εr; h = Inf) = (pos(fres, "f0"); cpw(w, s, εr; h).vph / (4 * fres))

"Zero-point rms voltage of a resonator mode V⁰rms = √(ħωr/(2Cr)) (V)."
vrms0(fr, Cr) = (pos(fr, "fr"); pos(Cr, "Cr"); sqrt(ħ * 2π * fr / (2Cr)))

"Coupling g_ij/2π (Hz) = 2β e V⁰rms |⟨i|n|j⟩| / h (Koch eq. 3.3)."
coupling_g(β, fr, Cr, nij) = 2β * qe * vrms0(fr, Cr) * abs(nij) / hP

"""Dispersive shift of a transmon (levels E (GHz), charge matrix n) coupled to a resonator fr (GHz) with g01 (GHz):
g_{j,j+1} = g01 n_{j,j+1}/n_{01}, χij = g_ij²/(ω_ij − ωr), χ = χ01 − χ12/2 (Koch eq. 3.8), shifted resonator
ωr' = ωr − χ12/2. All GHz. 2χ = f_r(|1⟩) − f_r(|0⟩)."""
function koch_chi(E, n, fr, g01)
    g12 = g01 * abs(n[2, 3]) / abs(n[1, 2])
    χ01 = g01^2 / ((E[2] - E[1]) - fr)
    χ12 = g12^2 / ((E[3] - E[2]) - fr)
    (chi = χ01 - χ12 / 2, chi01 = χ01, chi12 = χ12, fr_shifted = fr - χ12 / 2, g12 = g12)
end
"Two-level-like approximation χ ≈ −(g²/Δ) EC/(Δ − EC) with Δ = f01 − fr (Koch eq. 3.12)."
chi_approx(g, Δ, EC) = -g^2 / Δ * EC / (Δ - EC)

"""Exact dispersive shift in the generalised Jaynes–Cummings model (RWA, nearest-level couplings g_{j,j+1}, `nlev`
transmon levels, up to `nph` photons): 2χ = [E(1,1) − E(1,0)] − [E(0,1) − E(0,0)], dressed states identified by maximal
overlap. GHz."""
function jc_chi_exact(E, n, fr, g01; nlev = min(length(E), 6), nph = 6)
    dim = nlev * (nph + 1)
    idx(j, k) = j * (nph + 1) + k + 1
    H = zeros(dim, dim)
    for j in 0:nlev-1, k in 0:nph
        H[idx(j, k), idx(j, k)] = (E[j+1] - E[1]) + fr * k
    end
    for j in 0:nlev-2, k in 1:nph
        gj = g01 * abs(n[j+1, j+2]) / abs(n[1, 2])
        H[idx(j + 1, k - 1), idx(j, k)] = gj * sqrt(k)
        H[idx(j, k), idx(j + 1, k - 1)] = gj * sqrt(k)
    end
    F = eigen(Symmetric(H))
    dressed(j, k) = F.values[argmax(abs.(F.vectors[idx(j, k), :]))]
    twoχ = (dressed(1, 1) - dressed(1, 0)) - (dressed(0, 1) - dressed(0, 0))
    (chi = twoχ / 2, fr0 = dressed(0, 1) - dressed(0, 0), fr1 = dressed(1, 1) - dressed(1, 0))
end

"Purcell-limited T1 (s) = (Δ/g)²/κ with g, Δ, κ in Hz (Houck et al. 2008, single mode, no filter)."
purcell_t1(g, Δ, κ) = (pos(abs(g), "g"); pos(κ, "κ"); (Δ / g)^2 / (2π * κ))

# ================================================================== pad geometry -> capacitances
"""Coplanar estimate of the Maxwell capacitance matrix (F) of a floating double-pad transmon with a coupler bar, all
zero-thickness metal on a semi-infinite substrate εr, inside a rectangular pocket of a ground plane. Lengths in m.

    pads: Lp (x, away from the junction gap) × Wp (y), facing each other across the gap s (x);
    pocket: gap gp between the pads' other edges and the ground plane;
    coupler: bar wc (x) × lc (y), centred on y = 0, a distance sc beyond pad 2's outer edge, gap gp to the ground beyond it.

Edges are treated independently as 2D coplanar lines (no corner or end fringing, no shielding of one edge by another):
pad–pad by coplanar strips (strip width Lp, gap s), pad–coupler likewise (strip width min(Lp, wc)), pad / coupler–ground
by one side of a CPW (`edge_cl`). Expect ~10–30 % error; the Palace electrostatic job gives the reference matrix.
Returns (Cm (3×3 Maxwell matrix over pad1, pad2, coupler; ground = reference), parts)."""
function pad_capacitance(; Lp, Wp, s, gp, wc = 0.0, lc = 0.0, sc = 0.0, εr = 11.45)
    pos(Lp, "Lp"); pos(Wp, "Wp"); pos(s, "s"); pos(gp, "gp"); pos(εr, "εr")
    hascpl = wc > 0 && lc > 0
    hascpl && pos(sc, "sc")
    C12 = cps_cl(Lp, s, εr) * Wp
    side = 2edge_cl(Wp, gp, εr) * Lp                  # the two y-edges of a pad (length Lp each) to ground
    C1g = edge_cl(Lp, gp, εr) * Wp + side             # pad 1: outer x-edge + two sides
    lcov = hascpl ? min(lc, Wp) : 0.0
    C2g = edge_cl(Lp, gp, εr) * (Wp - lcov) + side
    C23 = hascpl ? cps_cl(min(Lp, wc), sc, εr) * lcov : 0.0
    C13 = 0.0                                         # pad 1 is shielded from the coupler by pad 2 (neglected)
    C3g = hascpl ? edge_cl(wc, gp, εr) * lc + 2edge_cl(lc, gp, εr) * wc : 0.0
    Cm = [C1g+C12+C13 -C12 -C13; -C12 C2g+C12+C23 -C23; -C13 -C23 C3g+C13+C23]
    (Cm = Cm, parts = (C12 = C12, C1g = C1g, C2g = C2g, C13 = C13, C23 = C23, C3g = C3g))
end

"""Floating transmon (pads 1, 2 joined by a junction of capacitance CJ) from a Maxwell matrix over (pad1, pad2[, coupler])
with ground the reference. The coupler (if present) is AC-grounded for the qubit mode (it belongs to a resonator of much
larger capacitance). CΣ = CJ + C12 + CaCb/(Ca + Cb), Ca = C1g + C13, Cb = C2g + C23; β = (V1 − V2)/Vc with both pads
floating (zero charge) and the coupler at Vc (Koch's β = Cg/CΣ for a grounded transmon)."""
function floating_transmon(Cm::AbstractMatrix; CJ = 0.0)
    n = size(Cm, 1)
    (n in (2, 3) && size(Cm, 2) == n) || throw(ArgumentError("Maxwell matrix must be 2×2 or 3×3"))
    all(isfinite, Cm) || throw(ArgumentError("Maxwell matrix has non-finite entries"))
    nonneg(CJ, "CJ")
    issymmetric(round.(Cm ./ maximum(abs, Cm); digits = 6)) || throw(ArgumentError("Maxwell matrix is not symmetric"))
    M = Matrix{Float64}(Cm)
    M[1, 1] += CJ; M[2, 2] += CJ; M[1, 2] -= CJ; M[2, 1] -= CJ
    isposdef(Symmetric(M)) || throw(ArgumentError("Maxwell matrix is not positive definite"))
    C12 = -M[1, 2]
    Ca = M[1, 1] + M[1, 2]; Cb = M[2, 2] + M[2, 1]          # each pad to everything except the other pad
    CΣ = C12 + Ca * Cb / (Ca + Cb)
    β = 0.0
    if n == 3
        V = M[1:2, 1:2] \ (-M[1:2, 3])
        β = V[1] - V[2]
    end
    (CΣ = CΣ, beta = β, C12 = C12, Ca = Ca, Cb = Cb)
end

# ================================================================== two qubits
"Direct capacitive exchange J (Hz-like units of f) = Cc/(2√(C1C2)) √(f1 f2) (Krantz et al. 2019, weak coupling)."
cap_J(Cc, C1, C2, f1, f2) = Cc / (2sqrt(C1 * C2)) * sqrt(f1 * f2)
"Capacitive exchange from charge matrix elements: J = 4e² Cc/(h C1 C2) n01⁽¹⁾ n01⁽²⁾ (Hz), valid for Cc ≪ C1, C2."
cap_J_n(Cc, C1, C2, n1, n2) = 4qe^2 * Cc / (hP * C1 * C2) * abs(n1) * abs(n2)
"Resonator-bus exchange J = (g1 g2/2)(1/Δ1 + 1/Δ2), Δi = fi − fr (Majer et al. 2007)."
bus_J(g1, g2, Δ1, Δ2) = g1 * g2 / 2 * (1 / Δ1 + 1 / Δ2)
"""Static ZZ of two exchange-coupled transmons (second order): ζ = 2J²(α1 + α2)/((Δ + α1)(Δ − α2)), Δ = f1 − f2
(second-order perturbation theory in J); ζ = E11 − E10 − E01 + E00."""
zz_static(J, Δ, α1, α2) = 2J^2 * (α1 + α2) / ((Δ + α1) * (Δ - α2))

"""Exact ZZ of two Duffing transmons (levels E_k = k f + k(k−1)α/2, `nlev` each) with RWA exchange J(b1†b2 + h.c.):
ζ = E11 − E10 − E01 + E00, states identified by overlap."""
function zz_exact(f1, α1, f2, α2, J; nlev = 5)
    E(k, f, α) = k * f + k * (k - 1) * α / 2
    dim = nlev^2; idx(a, b) = a * nlev + b + 1
    H = zeros(dim, dim)
    for a in 0:nlev-1, b in 0:nlev-1
        H[idx(a, b), idx(a, b)] = E(a, f1, α1) + E(b, f2, α2)
        if a + 1 <= nlev - 1 && b >= 1          # b1† b2
            v = J * sqrt(a + 1) * sqrt(b)
            H[idx(a + 1, b - 1), idx(a, b)] = v; H[idx(a, b), idx(a + 1, b - 1)] = v
        end
    end
    F = eigen(Symmetric(H))
    dr(a, b) = F.values[argmax(abs.(F.vectors[idx(a, b), :]))]
    dr(1, 1) - dr(1, 0) - dr(0, 1) + dr(0, 0)
end

# ================================================================== gates and coherence-limited fidelity
"""Two-qubit gate time (s) from the exchange J (Hz): cz = π/(√2·2πJ) (|11⟩–|02⟩ resonance), iswap = π/(2·2πJ),
cr = π/(2·2π Ω_ZX) with Ω_ZX = J Ω α/(Δ(Δ + α)) (cross resonance, leading order; Magesan & Gambetta 2020)."""
function gate_time_2q(kind::AbstractString, J; Ω = 50e6, Δ = 200e6, α = -300e6)
    pos(abs(J), "J")
    kind == "cz" && return 1 / (2sqrt(2) * abs(J))
    kind == "iswap" && return 1 / (4abs(J))
    if kind == "cr"
        Ωzx = abs(J * Ω * α / (Δ * (Δ + α)))
        Ωzx > 0 || throw(ArgumentError("cross resonance needs Δ ≠ 0 and Δ ≠ −α"))
        return 1 / (4Ωzx)
    end
    throw(ArgumentError("native two-qubit gate must be cz, iswap or cr, got $(kind)"))
end

"Pure-dephasing time Tφ from T1 and T2 (1/Tφ = 1/T2 − 1/(2T1)); Inf when T2 = 2T1."
function tphi(T1, T2)
    pos(T1, "T1"); pos(T2, "T2")
    T2 <= 2T1 * (1 + 1e-12) || throw(ArgumentError("T2 = $(T2) exceeds 2T1 = $(2T1)"))
    r = 1 / T2 - 1 / (2T1)
    r <= 0 ? Inf : 1 / r
end

"""Coherence-limited average gate infidelity of a gate of duration t on `nq` qubits with (T1, T2) each:
1 − F = d/(d+1) · nq · (t/2)(1/T1 + 1/Tφ), d = 2^nq (first order in t/T; amplitude damping + pure dephasing)."""
function coherence_error(t, nq, T1, T2)
    nonneg(t, "t")
    d = 2^nq
    d / (d + 1) * nq * (t / 2) * (1 / T1 + 1 / tphi(T1, T2))
end

end # module
