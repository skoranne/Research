# LNPhonon: elastic / acoustic-phonon kinematics, G4CMP lattice parameters, layered heat conduction and the thermo-optic
# budget for the X-cut LNOI designs (LaTeX/ln_phonon.tex, chapter "Phonons and thermal transport").
# Add-on module (not part of MetaFD): scripts/82_ln_phonon.jl does `include(".../phonon/LNPhonon.jl"); using .LNPhonon`.
#
#   * Christoffel equation with piezoelectric stiffening (trigonal 3m), phase/group velocities, mode-resolved Debye DOS
#     fractions (G4CMP LDOS/STDOS/FTDOS), Debye temperature, phonon-focusing (caustic) histograms.
#   * Least-squares "effective" Cij that reproduces the piezo-stiffened slowness surface (G4CMP has no piezo stiffening).
#   * G4CMP config.txt writer.
#   * Axisymmetric multilayer steady heat conduction (Hankel transform, anisotropic layers) and adiabatic pulse heating.
module LNPhonon

using LinearAlgebra, Printf, Random, Statistics

export voigt, cijkl, trigonal_C, cubic_C, piezo_3m, christoffel, phase_velocities, group_velocity, mode_fractions,
       debye_temperature, caustic_hist, fit_effective_C, g4cmp_config, layered_dT, gaussian_source_dT,
       iso_average_lame

const VOIGT = [1 6 5; 6 2 4; 5 4 3]
voigt(i, j) = VOIGT[i, j]

"4th-rank stiffness from a 6x6 Voigt matrix."
function cijkl(C::AbstractMatrix)
    T = zeros(3, 3, 3, 3)
    for i in 1:3, j in 1:3, k in 1:3, l in 1:3
        T[i, j, k, l] = C[voigt(i, j), voigt(k, l)]
    end
    T
end
"3rd-rank piezo tensor e_ijk from the 3x6 Voigt matrix."
function eijk(e::AbstractMatrix)
    T = zeros(3, 3, 3)
    for i in 1:3, j in 1:3, k in 1:3
        T[i, j, k] = e[i, voigt(j, k)]
    end
    T
end

"Trigonal (3m, 32, -3m) stiffness, IEEE axes (x = a, z = c, x in a mirror plane normal for LN): C66 = (C11 - C12)/2."
function trigonal_C(C11, C12, C13, C14, C33, C44)
    C66 = (C11 - C12) / 2
    [C11 C12 C13 C14 0 0;
     C12 C11 C13 -C14 0 0;
     C13 C13 C33 0 0 0;
     C14 -C14 0 C44 0 0;
     0 0 0 0 C44 C14;
     0 0 0 0 C14 C66]
end
cubic_C(C11, C12, C44) = [C11 C12 C12 0 0 0; C12 C11 C12 0 0 0; C12 C12 C11 0 0 0; 0 0 0 C44 0 0; 0 0 0 0 C44 0; 0 0 0 0 0 C44]
"3m piezoelectric matrix (C/m^2), IEEE axes: e15 = e24, e22 = -e21 = -e16, e31 = e32, e33."
piezo_3m(e15, e22, e31, e33) = [0 0 0 0 e15 -e22;
                                -e22 e22 0 e15 0 0;
                                e31 e31 e33 0 0 0]

"""Christoffel matrix for direction n (unit). C in Pa (6x6), ρ kg/m^3, optional piezo e (3x6, C/m^2) and clamped
permittivity εS (3x3, F/m): Γ_ik = C_ijkl n_j n_l + (e_pij n_p n_j)(e_qkl n_q n_l)/(n·εS·n)."""
function christoffel_matrix(n, C4, ρ; e3 = nothing, εS = nothing)
    Γ = zeros(3, 3)
    @inbounds for i in 1:3, k in 1:3
        s = 0.0
        for j in 1:3, l in 1:3
            s += C4[i, j, k, l] * n[j] * n[l]
        end
        Γ[i, k] = s
    end
    if e3 !== nothing
        γ = zeros(3)
        for i in 1:3, p in 1:3, j in 1:3
            γ[i] += e3[p, i, j] * n[p] * n[j]
        end
        Γ .+= γ * γ' ./ dot(n, εS * n)
    end
    Symmetric(Γ ./ ρ)
end

struct Elastic
    C4::Array{Float64,4}
    ρ::Float64
    e3::Union{Nothing,Array{Float64,3}}
    εS::Union{Nothing,Matrix{Float64}}
end
Elastic(C::AbstractMatrix, ρ; e = nothing, εS = nothing) = Elastic(cijkl(C), ρ, e === nothing ? nothing : eijk(e), εS)

"Phase velocities (ascending: ST, FT, L) and polarisations for direction n."
function christoffel(m::Elastic, n)
    n = n / norm(n)
    F = eigen(christoffel_matrix(n, m.C4, m.ρ; e3 = m.e3, εS = m.εS))
    sqrt.(max.(F.values, 0.0)), F.vectors
end
phase_velocities(m::Elastic, n) = christoffel(m, n)[1]

"Group velocity vector of mode `mode` (1 = ST, 2 = FT, 3 = L) at direction n: ∇_k ω for ω = v(n̂)|k| (central differences)."
function group_velocity(m::Elastic, n, mode; h = 1e-6)
    n = n / norm(n)
    v0 = phase_velocities(m, n)[mode]
    g = zeros(3)
    for a in 1:3
        dn = zeros(3); dn[a] = h
        vp = phase_velocities(m, n + dn)[mode]          # v is homogeneous of degree 0 in n after normalisation
        vm = phase_velocities(m, n - dn)[mode]
        g[a] = (vp - vm) / (2h)
    end
    # ω(k) = |k| v(k/|k|): ∇ω = v n + |k| ∇_k v = v n + (∂v/∂n)(I - n nᵀ)
    v0 .* n .+ (I - n * n') * g
end

"Uniform unit vectors (Fibonacci sphere)."
function sphere_points(N)
    φg = π * (3 - sqrt(5))
    [begin
        z = 1 - 2 * (i + 0.5) / N; r = sqrt(1 - z^2); θ = φg * i
        [r * cos(θ), r * sin(θ), z]
    end for i in 0:N-1]
end

"""Debye-limit mode fractions of the acoustic DOS: f_i ∝ ⟨v_i^-3⟩ over the sphere of phase-velocity directions.
Returns (fractions (ST, FT, L), ⟨v^-3⟩ per mode, Debye mean velocity v_m with 3/v_m^3 = Σ⟨v_i^-3⟩)."""
function mode_fractions(m::Elastic; N = 20000)
    s = zeros(3)
    for n in sphere_points(N)
        s .+= phase_velocities(m, n) .^ -3
    end
    s ./= N
    s ./ sum(s), s, (3 / sum(s))^(1 / 3)
end

"Debye temperature (K) from v_m (m/s), atoms per volume (1/m^3)."
debye_temperature(vm, nat_per_vol) = 6.62607015e-34 / 1.380649e-23 * vm * (3 * nat_per_vol / (4π))^(1 / 3)

"""Phonon-focusing histogram: Monte Carlo over uniform wave-vector directions, group-velocity rays from a point source
intersect a plane at distance L along axis `ax` (lab frame, rotated by R from the crystal frame: v_lab = R v_cryst).
Returns per-mode 2D histograms on [-W, W]^2 (units of L) and the ballistic arrival-time distribution."""
function caustic_hist(m::Elastic; N = 2_000_000, R = Matrix(1.0I, 3, 3), ax = 3, W = 1.0, nb = 201, seed = 1)
    rng = MersenneTwister(seed)
    H = [zeros(nb, nb) for _ in 1:3]
    tt = [Float64[] for _ in 1:3]
    others = setdiff(1:3, ax)
    for _ in 1:N
        n = randn(rng, 3); n ./= norm(n)
        for mode in 1:3
            vg = R * group_velocity(m, n, mode; h = 1e-5)
            vg[ax] <= 0 && continue
            x = vg[others[1]] / vg[ax]; y = vg[others[2]] / vg[ax]
            (abs(x) >= W || abs(y) >= W) && continue
            i = clamp(floor(Int, (x + W) / (2W) * nb) + 1, 1, nb); j = clamp(floor(Int, (y + W) / (2W) * nb) + 1, 1, nb)
            H[mode][i, j] += 1
            push!(tt[mode], sqrt(1 + x^2 + y^2) / norm(vg))     # time per unit L (s/m)
        end
    end
    H, tt
end

"""Least-squares trigonal Cij (no piezo) that reproduces the phase velocities of model `m` (piezo-stiffened) over the
sphere; used for G4CMP, which has no piezoelectric stiffening.  Returns (C11, C12, C13, C14, C33, C44) in Pa and rms rel err."""
function fit_effective_C(m::Elastic, p0; N = 1500, iters = 60)
    ns = sphere_points(N)
    target = [phase_velocities(m, n) for n in ns]
    resid(p) = begin
        mm = Elastic(trigonal_C(p...), m.ρ)
        local rr = Float64[]
        for (n, t) in zip(ns, target)
            append!(rr, (phase_velocities(mm, n) .- t) ./ t)
        end
        rr
    end
    p = collect(float.(p0)); λ = 1e-3
    r = resid(p); f = sum(abs2, r)
    for _ in 1:iters
        J = zeros(length(r), 6)
        for a in 1:6
            dp = zeros(6); dp[a] = 1e-6 * max(abs(p[a]), 1e9)
            J[:, a] = (resid(p .+ dp) .- r) ./ dp[a]
        end
        A = J' * J; g = J' * r
        step = -(A + λ * Diagonal(diag(A))) \ g
        pn = p .+ step; rn = resid(pn); fn = sum(abs2, rn)
        if fn < f
            p, r, f = pn, rn, fn; λ /= 3
            norm(step) < 1e-9 * norm(p) && break
        else
            λ *= 5
        end
    end
    p, sqrt(f / length(r))
end

"Voigt-Reuss-Hill isotropic Lamé constants (λ, μ) of a 6x6 stiffness."
function iso_average_lame(C)
    S = inv(C)
    KV = (C[1, 1] + C[2, 2] + C[3, 3] + 2 * (C[1, 2] + C[2, 3] + C[1, 3])) / 9
    GV = (C[1, 1] + C[2, 2] + C[3, 3] - (C[1, 2] + C[2, 3] + C[1, 3]) + 3 * (C[4, 4] + C[5, 5] + C[6, 6])) / 15
    KR = 1 / (S[1, 1] + S[2, 2] + S[3, 3] + 2 * (S[1, 2] + S[2, 3] + S[1, 3]))
    GR = 15 / (4 * (S[1, 1] + S[2, 2] + S[3, 3]) - 4 * (S[1, 2] + S[2, 3] + S[1, 3]) + 3 * (S[4, 4] + S[5, 5] + S[6, 6]))
    K = (KV + KR) / 2; G = (GV + GR) / 2
    (λ = K - 2G / 3, μ = G, K = K)
end

"G4CMP lattice config.txt text."
function g4cmp_config(; name, header, lattice_line, Cvoigt_GPa::Dict, dyn_GPa, scat_s3, decay_s4, decayTT, fr, debye_THz,
                      vsound, vtrans, notes = String[])
    io = IOBuffer()
    for h in header; println(io, "# ", h); end
    println(io, lattice_line)
    for (k, v) in sort(collect(Cvoigt_GPa); by = first)
        @printf(io, "stiffness %d %d %.3f GPa\n", k[1], k[2], v)
    end
    @printf(io, "dyn %.2f %.2f %.2f %.2f GPa\n", dyn_GPa...)
    @printf(io, "scat %.4g s3\n", scat_s3)
    @printf(io, "decay %.4g s4\n", decay_s4)
    @printf(io, "decayTT %.3f\n", decayTT)
    @printf(io, "LDOS %.5f\nSTDOS %.5f\nFTDOS %.5f\n", fr[3], fr[1], 1 - fr[3] - fr[1])
    @printf(io, "Debye %.3f THz\n", debye_THz)
    @printf(io, "vsound %.0f m/s\nvtrans %.0f m/s\n", vsound, vtrans)
    for nt in notes; println(io, "# ", nt); end
    String(take!(io))
end

# ======================================================================================== heat conduction
"""Steady temperature rise at r = 0 (and as a function of r) of an axisymmetric multilayer heated at the top surface
(z = 0) by a Gaussian flux q(r) = P/(π w²) exp(-r²/w²) (1/e² radius w√2... here w = 1/e radius of the intensity).
Layers (top to bottom): (thickness m, κ_r, κ_z) W/mK; the last layer sits on an isothermal sink (T = T_sink) or is a
half-space (thickness = Inf).  Hankel-space transfer (thermal quadrupole) method; top surface otherwise adiabatic.
Returns ΔT(r) for the given r grid (K) for P = 1 W."""
function layered_dT(layers, w, rs; nk = 4000)
    # q̂(k) = P/(2π) exp(-k² w²/4) (Hankel transform of the Gaussian flux, P = 1)
    kmax = 12 / w
    # log-spaced k grid + trapezoid
    ks = exp.(range(log(1e-4 / w), log(kmax), length = nk))
    Θ = zeros(length(ks))
    for (ik, k) in enumerate(ks)
        # thermal impedance Z(k) of the stack seen from the top: build bottom-up
        Zb = 0.0                      # isothermal sink below the last finite layer
        for (d, κr, κz) in reverse(layers)
            η = k * sqrt(κr / κz); β = κz * η
            if isinf(d)
                Zb = 1 / β
            else
                t = tanh(η * d)
                Zb = (Zb + t / β) / (1 + β * Zb * t)
            end
        end
        Θ[ik] = Zb * exp(-k^2 * w^2 / 4) / (2π)
    end
    map(rs) do r
        f = [Θ[i] * besselj0(ks[i] * r) * ks[i] for i in eachindex(ks)]
        s = 0.0
        for i in 1:length(ks)-1
            s += (f[i] + f[i+1]) / 2 * (ks[i+1] - ks[i])
        end
        s
    end
end
gaussian_source_dT(layers, w) = layered_dT(layers, w, [0.0])[1]

"Bessel J0 (Abramowitz-Stegun 9.4.1/9.4.3 polynomial approximations, |err| < 1e-7)."
function besselj0(x)
    ax = abs(x)
    if ax <= 3
        y = (x / 3)^2
        return 1 - 2.2499997y + 1.2656208y^2 - 0.3163866y^3 + 0.0444479y^4 - 0.0039444y^5 + 0.0002100y^6
    end
    y = 3 / ax
    f0 = 0.79788456 - 0.00000077y - 0.00552740y^2 - 0.00009512y^3 + 0.00137237y^4 - 0.00072805y^5 + 0.00014476y^6
    θ0 = ax - 0.78539816 - 0.04166397y - 0.00003954y^2 + 0.00262573y^3 - 0.00054125y^4 - 0.00029333y^5 + 0.00013558y^6
    f0 * cos(θ0) / sqrt(ax)
end

end # module
