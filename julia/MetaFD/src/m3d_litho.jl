# ==============================================================================
# m3d_litho.jl — Full-Wave Thick-Mask M3D (DUV Quartz/Cr & EUV), Anisotropic
#                EUV Mirror/Lens 4x4 Berreman TMM, and Lens Flare Physics
#
# Add-on module (include after rcwa.jl):
#   include("src/rcwa.jl"); include("src/m3d_litho.jl"); using .RCWA, .M3DLitho
#
# Conventions (identical to src/rcwa.jl and euv_bench/spec.json):
#   - Time dependence exp(-i ω t), z points UP, lengths in nm, ω = 2π / λ.
#   - Incident wave propagates DOWN (-z) in superstrate ε_inc (e.g. Quartz or vacuum).
#   - Reflected orders propagate UP (+z) in ε_inc; transmitted orders propagate DOWN (-z) in ε_sub.
#   - Polarization basis in medium ε (n = √ε):
#       e_s  = (-u_y, u_x, 0)
#       e_p+ = (kz u_x, kz u_y, -k_ρ) / (n ω)   (upgoing)
#       e_p- = (-kz u_x, -kz u_y, -k_ρ) / (n ω) (downgoing)
#   - r_s = e_s·E_r, r_p = e_p+·E_r;  t_s = e_s·E_t, t_p = e_p-·E_t.
#   - Unconditionally stable zero-thickness vacuum-gap Redheffer S-matrix cascading
#     for arbitrary stacks of patterned and uniform layers (zero growing exponentials).
# ==============================================================================
module M3DLitho

using LinearAlgebra, Printf, Statistics
using ..RCWA

export PatternLayer, M3DStack, M3DResult,
       redheffer_star, solve_m3d_stack, m3d_phase_metrology, kirchhoff_tma_1d,
       aerial_image_1d, aerial_cd_nils,
       AnisoLayer, BerremanResult, uniaxial_eps, berreman_anisotropic_stack,
       nevot_croce_stack, rayleigh_rice_tis, harvey_shack_psd_tis, corrugated_mirror_stack,
       # Standard material optical constants (n + iκ) at ArF 193.3 nm, KrF 248 nm, EUV 13.5 nm
       N_QZ_193, N_CR_193, N_CRO_193, N_MOSI_193, N_H2O_193,
       N_QZ_248, N_CR_248,
       N_TABN_EUV, N_RUTA_EUV, N_RU_EUV, N_SI_EUV, N_MO_EUV, N_SIO2_EUV, N_MOSI2_EUV,
       duv_cr_bim_stack, duv_altpsm_stack, duv_attpsm_stack,
       euv_mask_stack, euv_mirror_aniso_stack

# ------------------------------------------------------------------------------
# 1. Optical Constants (Standard Lithography Materials: Palik / CXRO / CXRO-Henke)
# ------------------------------------------------------------------------------
# 193.3 nm ArF Immersion / Dry Lithography
const N_QZ_193   = 1.5630 + 0.0000im   # Fused Silica (Quartz) substrate @ 193.3 nm
const N_CR_193   = 0.8400 + 1.6500im   # Thick Chromium absorber (Re ε = -2.02 < 0!) @ 193.3 nm
const N_CRO_193  = 1.9700 + 1.1900im   # Anti-reflective CrO_x cap @ 193.3 nm
const N_MOSI_193 = 2.3430 + 0.5860im   # 6% Attenuated PSM MoSiON @ 193.3 nm
const N_H2O_193  = 1.4366 + 0.0000im   # Immersion water @ 193.3 nm

# 248.0 nm KrF Lithography
const N_QZ_248   = 1.5080 + 0.0000im
const N_CR_248   = 0.8500 + 2.0100im

# 13.5 nm EUV Lithography (CXRO / euv_bench spec.json)
const N_TABN_EUV  = 0.9497 + 0.0310im  # Standard TaBN absorber
const N_RUTA_EUV  = 0.8860 + 0.0240im  # Low-n AttPSM absorber (Ru-Ta alloy)
const N_RU_EUV    = 0.8864 + 0.0170im  # Ru capping layer
const N_SI_EUV    = 0.9990 + 0.0018im  # Si spacer
const N_MO_EUV    = 0.9238 + 0.0064im  # Mo reflector
const N_SIO2_EUV  = 0.9780 + 0.0108im  # LTEM / SiO2 substrate
const N_MOSI2_EUV = 0.9693 + 0.0043im  # Interfacial MoSi2 silicide layer

# ------------------------------------------------------------------------------
# 2. General Multi-Layer Patterned M3D RCWA (Reflection + Transmission S-Matrix)
# ------------------------------------------------------------------------------
struct PatternLayer
    cell::MaskCell
    h::Float64
    form::Symbol
    coef::Symbol
    grid::Union{Nothing, NTuple{2, Int}}
end
PatternLayer(cell::MaskCell, h::Real; form::Symbol = :li, coef::Symbol = :analytic, grid = nothing) =
    PatternLayer(cell, Float64(h), form, coef, grid)

struct M3DStack
    λ::Float64
    eps_inc::ComplexF64                    # Superstrate permittivity (e.g. Quartz n^2 or vacuum 1.0)
    layers::Vector{PatternLayer}           # Top-to-bottom patterned (or uniform-cell) layers
    below::UniformStack                    # Uniform multilayer stack below patterned layers + eps_sub
end

struct M3DResult
    orders::Orders
    r_up::Array{ComplexF64, 3}             # (2 pol_in, N, 3 xyz) reflected E at z_top
    t_dn::Array{ComplexF64, 3}             # (2 pol_in, N, 3 xyz) transmitted E at z_bot
    rs::Matrix{ComplexF64}                 # (2, N) reflected s-pol amplitude
    rp::Matrix{ComplexF64}                 # (2, N) reflected p-pol amplitude
    ts::Matrix{ComplexF64}                 # (2, N) transmitted s-pol amplitude
    tp::Matrix{ComplexF64}                 # (2, N) transmitted p-pol amplitude
    kz_inc::Vector{ComplexF64}
    kz_sub::Vector{ComplexF64}
    eta_r::Matrix{Float64}                 # (2, N) reflected diffraction efficiency
    eta_t::Matrix{Float64}                 # (2, N) transmitted diffraction efficiency
end

const SMat = NTuple{4, Matrix{ComplexF64}} # (S11, S12, S21, S22)

"Exact Redheffer star product S_A ⋆ S_B (unconditionally stable for arbitrarily thick/lossy layers)."
function redheffer_star(A::SMat, B::SMat)::SMat
    A11, A12, A21, A22 = A
    B11, B12, B21, B22 = B
    m = size(A11, 1)
    Id = Matrix{ComplexF64}(I, m, m)
    F1 = lu(Id - B11 * A22)
    F2 = lu(Id - A22 * B11)
    D1_B11 = F1 \ B11
    D1_B12 = F1 \ B12
    D2_A21 = F2 \ A21
    D2_A22 = F2 \ A22
    S11 = A11 + A12 * (D1_B11 * A21)
    S12 = A12 * D1_B12
    S21 = B21 * D2_A21
    S22 = B22 + B21 * (D2_A22 * B12)
    (S11, S12, S21, S22)
end

"2×2 block-diagonal Ψ matrix for a uniform medium ε across all N Floquet orders."
function _psi_blockdiag(eps::ComplexF64, ω::Float64, kx::Vector{Float64}, ky::Vector{Float64})
    N = length(kx)
    Ψ = zeros(ComplexF64, 2N, 2N)
    kz = Vector{ComplexF64}(undef, N)
    @inbounds for i in 1:N
        q = kz_vac(eps, ω, kx[i], ky[i])
        kz[i] = q
        p = RCWA.psi_uniform(eps, ω, kx[i], ky[i], q)
        Ψ[i, i]     = p[1]; Ψ[i, N+i]     = p[2]
        Ψ[N+i, i]   = p[3]; Ψ[N+i, N+i]   = p[4]
    end
    Ψ, kz
end

"Exact zero-thickness vacuum-gap S-matrix of a single uniform layer (ε, d) in the 2N×2N basis."
function _uniform_layer_smat(eps::ComplexF64, d::Float64, ω::Float64,
                             kx::Vector{Float64}, ky::Vector{Float64},
                             Ψ0_blocks::Vector{NTuple{4, ComplexF64}})::SMat
    N = length(kx)
    S11 = zeros(ComplexF64, 2N, 2N)
    S12 = zeros(ComplexF64, 2N, 2N)
    @inbounds for i in 1:N
        q = kz_vac(eps, ω, kx[i], ky[i])
        Ψ = RCWA.psi_uniform(eps, ω, kx[i], ky[i], q)
        Ψi = RCWA.m2inv(Ψ)
        P0 = Ψ0_blocks[i]
        ΨiP0 = RCWA.m2mul(Ψi, P0)
        A = RCWA.m2scale(RCWA.m2add(RCWA.I2, ΨiP0), 0.5)
        B = RCWA.m2scale(RCWA.m2sub(RCWA.I2, ΨiP0), 0.5)
        Ai = RCWA.m2inv(A)
        x = cis(q * d)
        x2 = x * x
        BAi = RCWA.m2mul(B, Ai)
        D = RCWA.m2sub(A, RCWA.m2scale(RCWA.m2mul(BAi, B), x2))
        Di = RCWA.m2inv(D)
        s11 = RCWA.m2mul(Di, RCWA.m2sub(RCWA.m2scale(RCWA.m2mul(BAi, A), x2), B))
        s12 = RCWA.m2scale(RCWA.m2mul(Di, RCWA.m2sub(A, RCWA.m2mul(BAi, B))), x)
        S11[i, i]   = s11[1]; S11[i, N+i]   = s11[2]
        S11[N+i, i] = s11[3]; S11[N+i, N+i] = s11[4]
        S12[i, i]   = s12[1]; S12[i, N+i]   = s12[2]
        S12[N+i, i] = s12[3]; S12[N+i, N+i] = s12[4]
    end
    (S11, S12, copy(S12), copy(S11))
end

"Exact vacuum-gap S-matrix of a patterned layer using eigenmodes (Φ, q, Ψ)."
function _patterned_layer_smat(L::LayerMatrices, d::Float64, ω::Float64,
                               kx::Vector{Float64}, ky::Vector{Float64},
                               Ψ0::Matrix{ComplexF64})::SMat
    N = length(kx)
    M, Ω = RCWA.build_M(L, kx, ky, ω)
    F = eigen(M)
    q = [let s = sqrt(z); imag(s) < 0 ? -s : s end for z in F.values]
    Φ = F.vectors
    Ψ = (Ω * Φ) .* transpose(1 ./ (ω .* q))
    # Interface matrices: A = 0.5*(Φ^-1 + Ψ^-1 Ψ0), B = 0.5*(Φ^-1 - Ψ^-1 Ψ0)
    Φinv = inv(Φ)
    ΨinvΨ0 = Ψ \ Ψ0
    A = 0.5 .* (Φinv .+ ΨinvΨ0)
    B = 0.5 .* (Φinv .- ΨinvΨ0)
    X = cis.(q .* d)
    Ai = inv(A)
    XB = X .* B
    BAi = B * Ai
    XBAiX = (X .* BAi) .* transpose(X)
    D = A - XBAiX * B
    FD = lu(D)
    S11 = FD \ (XBAiX * A - B)
    S12 = FD \ (X .* (A - BAi * B))
    (S11, S12, copy(S12), copy(S11))
end

"Superstrate (ε_inc -> virtual vac gap) interface S-matrix."
function _superstrate_smat(eps_inc::ComplexF64, ω::Float64, kx::Vector{Float64}, ky::Vector{Float64},
                           Ψ0_blocks::Vector{NTuple{4, ComplexF64}})::SMat
    N = length(kx)
    S11 = zeros(ComplexF64, 2N, 2N); S12 = zeros(ComplexF64, 2N, 2N)
    S21 = zeros(ComplexF64, 2N, 2N); S22 = zeros(ComplexF64, 2N, 2N)
    @inbounds for i in 1:N
        q = kz_vac(eps_inc, ω, kx[i], ky[i])
        Ψi = RCWA.psi_uniform(eps_inc, ω, kx[i], ky[i], q)
        P0i = RCWA.m2inv(Ψ0_blocks[i])
        P0iΨi = RCWA.m2mul(P0i, Ψi)
        A = RCWA.m2scale(RCWA.m2add(RCWA.I2, P0iΨi), 0.5)
        B = RCWA.m2scale(RCWA.m2sub(RCWA.I2, P0iΨi), 0.5)
        Ai = RCWA.m2inv(A)
        s11 = RCWA.m2scale(RCWA.m2mul(Ai, B), -1.0)
        s12 = Ai
        s21 = RCWA.m2sub(A, RCWA.m2mul(B, RCWA.m2mul(Ai, B)))
        s22 = RCWA.m2mul(B, Ai)
        for (M, s) in ((S11, s11), (S12, s12), (S21, s21), (S22, s22))
            M[i, i] = s[1]; M[i, N+i] = s[2]; M[N+i, i] = s[3]; M[N+i, N+i] = s[4]
        end
    end
    (S11, S12, S21, S22)
end

"Substrate (virtual vac gap -> ε_sub) interface S-matrix."
function _substrate_smat(eps_sub::ComplexF64, ω::Float64, kx::Vector{Float64}, ky::Vector{Float64},
                         Ψ0_blocks::Vector{NTuple{4, ComplexF64}})::SMat
    N = length(kx)
    S11 = zeros(ComplexF64, 2N, 2N); S12 = zeros(ComplexF64, 2N, 2N)
    S21 = zeros(ComplexF64, 2N, 2N); S22 = zeros(ComplexF64, 2N, 2N)
    @inbounds for i in 1:N
        q = kz_vac(eps_sub, ω, kx[i], ky[i])
        Ψs = RCWA.psi_uniform(eps_sub, ω, kx[i], ky[i], q)
        ΨsiP0 = RCWA.m2mul(RCWA.m2inv(Ψs), Ψ0_blocks[i])
        A = RCWA.m2scale(RCWA.m2add(RCWA.I2, ΨsiP0), 0.5)
        B = RCWA.m2scale(RCWA.m2sub(RCWA.I2, ΨsiP0), 0.5)
        Ai = RCWA.m2inv(A)
        s11 = RCWA.m2scale(RCWA.m2mul(Ai, B), -1.0)
        s12 = Ai
        s21 = RCWA.m2sub(A, RCWA.m2mul(B, RCWA.m2mul(Ai, B)))
        s22 = RCWA.m2mul(B, Ai)
        for (M, s) in ((S11, s11), (S12, s12), (S21, s21), (S22, s22))
            M[i, i] = s[1]; M[i, N+i] = s[2]; M[N+i, i] = s[3]; M[N+i, N+i] = s[4]
        end
    end
    (S11, S12, S21, S22)
end

"Polarization unit vectors (e_s, e_p+, e_p-) in medium with permittivity ε."
function polar_vectors_med(kx, ky, kz, ω, eps::ComplexF64)
    kmed = sqrt(eps) * ω
    kr = hypot(kx, ky)
    ux, uy = kr <= 1e-12 * abs(kmed) ? (1.0, 0.0) : (kx / kr, ky / kr)
    es  = (-uy + 0im, ux + 0im, 0.0im)
    epu = (kz * ux / kmed, kz * uy / kmed, complex(-kr / kmed))
    epd = (-kz * ux / kmed, -kz * uy / kmed, complex(-kr / kmed))
    es, epu, epd
end

"""
    solve_m3d_stack(stack::M3DStack, o::Orders, inc::Incidence; cached_L=nothing) -> M3DResult

Full-wave multi-layer M3D RCWA solver returning complex reflected AND transmitted electric-field
amplitudes, s/p complex projections (both amplitude and phase), and diffraction efficiencies.
"""
function solve_m3d_stack(stack::M3DStack, o::Orders, inc::Incidence;
                         cached_L::Union{Nothing, Vector{LayerMatrices}} = nothing)::M3DResult
    ω = 2π / stack.λ
    N = length(o)
    cell0 = stack.layers[1].cell
    kx = [inc.kx0 + 2π * o.G[i, 1] / cell0.Lx for i in 1:N]
    ky = [inc.ky0 + 2π * o.G[i, 2] / cell0.Ly for i in 1:N]

    Ψ0, _ = _psi_blockdiag(1.0 + 0im, ω, kx, ky)
    Ψ0_blocks = [RCWA.psi_uniform(1.0 + 0im, ω, kx[i], ky[i], kz_vac(1.0 + 0im, ω, kx[i], ky[i])) for i in 1:N]

    # Start with identity S-matrix in virtual vacuum gap
    Id = Matrix{ComplexF64}(I, 2N, 2N)
    Z  = zeros(ComplexF64, 2N, 2N)
    S_tot::SMat = (copy(Z), copy(Id), copy(Id), copy(Z))

    # Cascade patterned layers top -> bottom
    for (idx, pl) in enumerate(stack.layers)
        if isempty(pl.cell.rects)
            S_lay = _uniform_layer_smat(pl.cell.eps_bg, pl.h, ω, kx, ky, Ψ0_blocks)
        else
            L = cached_L === nothing ? layer_matrices(pl.cell, o; form = pl.form, coef = pl.coef, grid = pl.grid) : cached_L[idx]
            S_lay = _patterned_layer_smat(L, pl.h, ω, kx, ky, Ψ0)
        end
        S_tot = redheffer_star(S_tot, S_lay)
    end

    # Cascade uniform multilayer stack below (exact per-order 2×2 Redheffer star!)
    if !isempty(stack.below.eps)
        # Fast O(N * L) per-order 2x2 S-matrix cascade for uniform stack (avoids dense 2N^3 for 81 layers!)
        S_u11 = zeros(ComplexF64, 2N, 2N); S_u12 = zeros(ComplexF64, 2N, 2N)
        S_u21 = zeros(ComplexF64, 2N, 2N); S_u22 = zeros(ComplexF64, 2N, 2N)
        @inbounds for i in 1:N
            # 2x2 per-order identity S-matrix
            a11 = (0.0im, 0.0im, 0.0im, 0.0im); a12 = RCWA.I2
            a21 = RCWA.I2;                       a22 = (0.0im, 0.0im, 0.0im, 0.0im)
            P0 = Ψ0_blocks[i]
            for j in eachindex(stack.below.eps)
                e = stack.below.eps[j]; d = stack.below.d[j]
                q = kz_vac(e, ω, kx[i], ky[i])
                Ψ = RCWA.psi_uniform(e, ω, kx[i], ky[i], q)
                ΨiP0 = RCWA.m2mul(RCWA.m2inv(Ψ), P0)
                A = RCWA.m2scale(RCWA.m2add(RCWA.I2, ΨiP0), 0.5)
                B = RCWA.m2scale(RCWA.m2sub(RCWA.I2, ΨiP0), 0.5)
                Ai = RCWA.m2inv(A)
                x = cis(q * d); x2 = x * x
                BAi = RCWA.m2mul(B, Ai)
                Di = RCWA.m2inv(RCWA.m2sub(A, RCWA.m2scale(RCWA.m2mul(BAi, B), x2)))
                b11 = RCWA.m2mul(Di, RCWA.m2sub(RCWA.m2scale(RCWA.m2mul(BAi, A), x2), B))
                b12 = RCWA.m2scale(RCWA.m2mul(Di, RCWA.m2sub(A, RCWA.m2mul(BAi, B))), x)
                # 2x2 Redheffer star: A ⋆ B (with b21 = b12, b22 = b11)
                d1 = RCWA.m2inv(RCWA.m2sub(RCWA.I2, RCWA.m2mul(b11, a22)))
                d2 = RCWA.m2inv(RCWA.m2sub(RCWA.I2, RCWA.m2mul(a22, b11)))
                n11 = RCWA.m2add(a11, RCWA.m2mul(a12, RCWA.m2mul(d1, RCWA.m2mul(b11, a21))))
                n12 = RCWA.m2mul(a12, RCWA.m2mul(d1, b12))
                n21 = RCWA.m2mul(b12, RCWA.m2mul(d2, a21))
                n22 = RCWA.m2add(b11, RCWA.m2mul(b12, RCWA.m2mul(d2, RCWA.m2mul(a22, b12))))
                a11, a12, a21, a22 = n11, n12, n21, n22
            end
            for (M, s) in ((S_u11, a11), (S_u12, a12), (S_u21, a21), (S_u22, a22))
                M[i, i] = s[1]; M[i, N+i] = s[2]; M[N+i, i] = s[3]; M[N+i, N+i] = s[4]
            end
        end
        S_tot = redheffer_star(S_tot, (S_u11, S_u12, S_u21, S_u22))
    end

    # Attach superstrate (top) and substrate (bottom) half-spaces
    S_ref = _superstrate_smat(stack.eps_inc, ω, kx, ky, Ψ0_blocks)
    S_trn = _substrate_smat(stack.below.eps_sub, ω, kx, ky, Ψ0_blocks)
    S_global = redheffer_star(redheffer_star(S_ref, S_tot), S_trn)

    # Incident amplitudes in superstrate ε_inc (s and p unit electric-field amplitude)
    kz0_inc = kz_vac(stack.eps_inc, ω, kx[1], ky[1])
    Ψ_inc0  = RCWA.psi_uniform(stack.eps_inc, ω, kx[1], ky[1], kz0_inc)
    es0, _, epd0 = polar_vectors_med(kx[1], ky[1], kz0_inc, ω, stack.eps_inc)
    a_inc = zeros(ComplexF64, 2N, 2)
    Pi0 = RCWA.m2inv(Ψ_inc0)
    for (p, A) in enumerate((es0, epd0))
        r1, r2 = -A[2], A[1]
        a_inc[1, p]   = Pi0[1] * r1 + Pi0[2] * r2
        a_inc[N+1, p] = Pi0[3] * r1 + Pi0[4] * r2
    end

    b_ref = S_global[1] * a_inc   # (2N × 2) reflected backward h-amplitudes in ε_inc
    a_trn = S_global[3] * a_inc   # (2N × 2) transmitted forward h-amplitudes in ε_sub

    r_up = zeros(ComplexF64, 2, N, 3); t_dn = zeros(ComplexF64, 2, N, 3)
    rs = zeros(ComplexF64, 2, N); rp = zeros(ComplexF64, 2, N)
    ts = zeros(ComplexF64, 2, N); tp = zeros(ComplexF64, 2, N)
    kz_inc = zeros(ComplexF64, N); kz_sub = zeros(ComplexF64, N)
    eta_r = zeros(Float64, 2, N); eta_t = zeros(Float64, 2, N)

    rkz0 = real(kz0_inc)
    for i in 1:N
        kzi = kz_vac(stack.eps_inc, ω, kx[i], ky[i]); kz_inc[i] = kzi
        kzs = kz_vac(stack.below.eps_sub, ω, kx[i], ky[i]); kz_sub[i] = kzs
        Ψi = RCWA.psi_uniform(stack.eps_inc, ω, kx[i], ky[i], kzi)
        Ψs = RCWA.psi_uniform(stack.below.eps_sub, ω, kx[i], ky[i], kzs)
        esi, epui, _ = polar_vectors_med(kx[i], ky[i], kzi, ω, stack.eps_inc)
        ess, _, epds = polar_vectors_med(kx[i], ky[i], kzs, ω, stack.below.eps_sub)
        for p in 1:2
            # Reflected (upgoing: ẽ = -Ψ b, div E = 0 => Ez = -(kx Ex + ky Ey)/kz)
            hxr, hyr = b_ref[i, p], b_ref[N+i, p]
            eyr = +(Ψi[1] * hxr + Ψi[2] * hyr)
            exr = -(Ψi[3] * hxr + Ψi[4] * hyr)
            ezr = -(kx[i] * exr + ky[i] * eyr) / kzi
            r_up[p, i, :] .= (exr, eyr, ezr)
            rs[p, i] = esi[1] * exr + esi[2] * eyr + esi[3] * ezr
            rp[p, i] = epui[1] * exr + epui[2] * eyr + epui[3] * ezr

            # Transmitted (downgoing: ẽ = +Ψ a, div E = 0 => Ez = +(kx Ex + ky Ey)/kz)
            hxt, hyt = a_trn[i, p], a_trn[N+i, p]
            eyt = -(Ψs[1] * hxt + Ψs[2] * hyt)
            ext = +(Ψs[3] * hxt + Ψs[4] * hyt)
            ezt = +(kx[i] * ext + ky[i] * eyt) / kzs
            t_dn[p, i, :] .= (ext, eyt, ezt)
            ts[p, i] = ess[1] * ext + ess[2] * eyt + ess[3] * ezt
            tp[p, i] = epds[1] * ext + epds[2] * eyt + epds[3] * ezt

            if abs(imag(kzi)) < 1e-10 * ω && imag(stack.eps_inc) == 0
                eta_r[p, i] = (abs2(rs[p, i]) + abs2(rp[p, i])) * real(kzi) / rkz0
            end
            if abs(imag(kzs)) < 1e-10 * ω && imag(stack.below.eps_sub) == 0
                eta_t[p, i] = (abs2(ts[p, i]) + abs2(tp[p, i])) * real(kzs) / rkz0
            end
        end
    end
    M3DResult(o, r_up, t_dn, rs, rp, ts, tp, kz_inc, kz_sub, eta_r, eta_t)
end

# ------------------------------------------------------------------------------
# 3. M3D Amplitude & Phase Metrology + Kirchhoff TMA + 1D Aerial Image (Bossung)
# ------------------------------------------------------------------------------
_wrap_pi(φ) = mod(φ + π, 2π) - π

"""
    m3d_phase_metrology(res::M3DResult; mode=:reflection, pol=:s, Lx, λ, mag=4.0)

Extract lithographic M3D amplitude & phase observables from orders m = 0, +1, -1:
  - amplitudes |a0|, |a+1|, |a-1| and phases arg(a0), arg(a+1), arg(a-1) [rad]
  - amplitude shadowing asymmetry A_pm1 = (|a+1| - |a-1|) / (|a+1| + |a-1|)
  - phase asymmetry dphi_pm1 = wrap(arg(a+1) - arg(a-1)) [rad]  (telecentricity / pattern shift!)
  - best-focus phase error dphi_10 = wrap(0.5*(arg(a+1)+arg(a-1)) - arg(a0)) [rad]
  - wafer-scale best-focus shift dz_bf [nm] at demagnification `mag`
"""
function m3d_phase_metrology(res::M3DResult; mode::Symbol = :reflection, pol::Symbol = :s,
                             Lx::Float64, λ::Float64, mag::Float64 = 4.0)
    p = pol === :s ? 1 : 2
    A = mode === :reflection ? (pol === :s ? res.rs : res.rp) : (pol === :s ? res.ts : res.tp)
    idx(m) = findfirst(k -> res.orders.G[k, 1] == m && res.orders.G[k, 2] == 0, 1:length(res.orders))
    i0, ip, im_ = idx(0), idx(1), idx(-1)
    a0, ap, am = A[p, i0], A[p, ip], A[p, im_]
    amp_asym = (abs(ap) - abs(am)) / max(abs(ap) + abs(am), 1e-30)
    dphi_pm1 = _wrap_pi(angle(ap) - angle(am))
    # Mean phase of ±1 relative to 0th order (for 2-beam/3-beam focus shift)
    dphi_10  = _wrap_pi(angle(ap / a0) + angle(am / a0)) * 0.5
    # Wafer-scale spatial frequency f_w = mag / Lx -> NA_1 = λ * f_w
    sin_th_w = min(λ * mag / Lx, 0.99)
    cos_th_w = sqrt(1 - sin_th_w^2)
    dz_bf_nm = -dphi_10 / ((2π / λ) * (1 - cos_th_w))
    (a0 = a0, ap1 = ap, am1 = am,
     amp0 = abs(a0), ampp1 = abs(ap), ampm1 = abs(am),
     phi0 = angle(a0), phip1 = angle(ap), phim1 = angle(am),
     amp_asym = amp_asym, dphi_pm1_rad = dphi_pm1, dphi_10_rad = dphi_10, dz_bf_wafer_nm = dz_bf_nm)
end

"Kirchhoff Thin-Mask Approximation (TMA) 1D complex diffraction orders (flat open/dark transmission/reflection)."
function kirchhoff_tma_1d(Lx::Float64, x1::Float64, x2::Float64, c_open::ComplexF64, c_abs::ComplexF64, o::Orders)
    out = zeros(ComplexF64, length(o))
    for i in 1:length(o)
        m = o.G[i, 1]
        seg = m == 0 ? complex((x2 - x1) / Lx) : (cispi(-2m * x2 / Lx) - cispi(-2m * x1 / Lx)) / (-2im * π * m)
        out[i] = (m == 0 ? c_open : 0.0im) + (c_abs - c_open) * seg
    end
    out
end

"""
    aerial_image_1d(orders_amp, o, Lx, λ, NA, mag, xs_wafer; defocus=0.0, sx_inc=0.0)

Coherent / single-source-point 1D vector-pupil wafer aerial image I(x) through defocus (nm).
Pupil cutoff: |mag * (sx_inc + m λ / Lx)| <= NA.
"""
function aerial_image_1d(amps::AbstractVector{ComplexF64}, o::Orders, Lx::Float64, λ::Float64,
                         NA::Float64, mag::Float64, xs_wafer::AbstractVector{Float64};
                         defocus::Float64 = 0.0, sx_inc::Float64 = 0.0)
    Lw = Lx / mag
    k0 = 2π / λ
    E = zeros(ComplexF64, length(xs_wafer))
    for i in 1:length(o)
        m = o.G[i, 1]
        s_wafer = mag * (sx_inc + m * λ / Lx)
        abs(s_wafer) <= NA || continue
        kz_w = k0 * sqrt(max(1.0 - s_wafer^2, 0.0))
        # Exact defocus aberration phase (non-paraxial spherical phase exp(i kz defocus))
        ph_def = cis(kz_w * defocus)
        # Obliquity / radiometric factor sqrt(cos θ_m / cos θ_w) simplified to exact scalar-pupil projection
        for (j, xw) in enumerate(xs_wafer)
            E[j] += amps[i] * ph_def * cis(2π * m * xw / Lw)
        end
    end
    abs2.(E)
end

"Extract wafer CD [nm], image placement center [nm], contrast, and NILS at threshold `thr`."
function aerial_cd_nils(xs::AbstractVector{Float64}, I::AbstractVector{Float64}, thr::Float64)
    Imax, Imin = maximum(I), minimum(I)
    contrast = (Imax - Imin) / max(Imax + Imin, 1e-30)
    # Find threshold crossings around the dark feature (minimum)
    kmin = argmin(I)
    n = length(xs)
    # Wrap-aware crossing search left and right of minimum
    xL = NaN; xR = NaN; slopeR = 0.0
    for step in 1:n÷2
        i1 = mod1(kmin - step, n); i2 = mod1(kmin - step + 1, n)
        if I[i1] >= thr && I[i2] < thr
            f = (thr - I[i2]) / (I[i1] - I[i2])
            xL = xs[i2] + f * (xs[i1] - xs[i2]); break
        end
    end
    for step in 1:n÷2
        i1 = mod1(kmin + step - 1, n); i2 = mod1(kmin + step, n)
        if I[i1] < thr && I[i2] >= thr
            f = (thr - I[i1]) / (I[i2] - I[i1])
            xR = xs[i1] + f * (xs[i2] - xs[i1])
            dx = xs[i2] - xs[i1]
            slopeR = (I[i2] - I[i1]) / dx
            break
        end
    end
    cd = isfinite(xL) && isfinite(xR) ? (xR - xL) : NaN
    xc = isfinite(xL) && isfinite(xR) ? 0.5 * (xL + xR) : NaN
    nils = isfinite(cd) ? cd * abs(slopeR) / max(thr, 1e-30) : NaN
    (cd = cd, x_center = xc, contrast = contrast, nils = nils, Imin = Imin, Imax = Imax)
end

# ------------------------------------------------------------------------------
# 4. Exact 4×4 Berreman Transfer-Matrix / S-Matrix for Anisotropic Multilayer Mirrors
# ------------------------------------------------------------------------------
struct AnisoLayer
    eps::Matrix{ComplexF64}    # 3×3 complex permittivity tensor
    d::Float64                 # thickness [nm]
end

struct BerremanResult
    J_R::Matrix{ComplexF64}    # 2×2 Jones reflection matrix [r_ss r_sp; r_ps r_pp]
    J_T::Matrix{ComplexF64}    # 2×2 Jones transmission matrix [t_ss t_sp; t_ps t_pp]
    Rs::Float64; Rp::Float64
    Ts::Float64; Tp::Float64
    retardance_rad::Float64    # wrap(arg(r_pp / r_ss)) [rad]
    diattenuation::Float64     # (Rs - Rp) / (Rs + Rp)
end

"""
    uniaxial_eps(no, ne; theta_c=0.0, phi_c=0.0) -> 3×3 ComplexF64 tensor

Uniaxial permittivity tensor ε = ε_o I + (ε_e - ε_o) c cᵀ with optic axis
c = (sin θ_c cos φ_c, sin θ_c sin φ_c, cos θ_c) (angles in radians).
"""
function uniaxial_eps(no::Number, ne::Number; theta_c::Real = 0.0, phi_c::Real = 0.0)
    eo = ComplexF64(no)^2; ee = ComplexF64(ne)^2
    cx = sin(theta_c) * cos(phi_c); cy = sin(theta_c) * sin(phi_c); cz = cos(theta_c)
    c = ComplexF64[cx, cy, cz]
    Matrix{ComplexF64}(eo * I, 3, 3) + (ee - eo) * (c * transpose(c))
end

"Build 4×4 Berreman differential matrix Δ for dψ/dz = i ω Δ ψ, ψ = [Ex, Ey, Hx, Hy]ᵀ."
function _berreman_delta(eps::Matrix{ComplexF64}, px::Float64, py::Float64)
    ezz = eps[3, 3]
    Δ = zeros(ComplexF64, 4, 4)
    # Row 1: Ex' / (iω) = Hy + px Ez = Hy + (px/ezz)(-px Hy + py Hx - ezx Ex - ezy Ey)
    Δ[1, 1] = -px * eps[3, 1] / ezz
    Δ[1, 2] = -px * eps[3, 2] / ezz
    Δ[1, 3] =  px * py / ezz
    Δ[1, 4] =  1.0 - px^2 / ezz
    # Row 2: Ey' / (iω) = -Hx + py Ez
    Δ[2, 1] = -py * eps[3, 1] / ezz
    Δ[2, 2] = -py * eps[3, 2] / ezz
    Δ[2, 3] = -1.0 + py^2 / ezz
    Δ[2, 4] = -px * py / ezz
    # Row 3: Hx' / (iω) = px Hz - (eyx Ex + eyy Ey + eyz Ez), Hz = px Ey - py Ex
    Δ[3, 1] = -px * py - eps[2, 1] + eps[2, 3] * eps[3, 1] / ezz
    Δ[3, 2] =  px^2    - eps[2, 2] + eps[2, 3] * eps[3, 2] / ezz
    Δ[3, 3] = -eps[2, 3] * py / ezz
    Δ[3, 4] =  eps[2, 3] * px / ezz
    # Row 4: Hy' / (iω) = py Hz + (exx Ex + exy Ey + exz Ez)
    Δ[4, 1] = -py^2    + eps[1, 1] - eps[1, 3] * eps[3, 1] / ezz
    Δ[4, 2] =  px * py + eps[1, 2] - eps[1, 3] * eps[3, 2] / ezz
    Δ[4, 3] =  eps[1, 3] * py / ezz
    Δ[4, 4] = -eps[1, 3] * px / ezz
    Δ
end

"Isotropic medium 4×4 eigenmode basis W = [W_dn (cols 1:2), W_up (cols 3:4)] in (s, p) unit-E basis."
function _iso_berreman_basis(eps::ComplexF64, px::Float64, py::Float64)
    n = sqrt(eps)
    q = sqrt(complex(eps - px^2 - py^2)); imag(q) < 0 && (q = -q)
    pr = hypot(px, py)
    ux, uy = pr <= 1e-13 ? (1.0, 0.0) : (px / pr, py / pr)
    # Unit E vectors: e_s = (-uy, ux, 0); e_p- = (-q ux, -q uy, -pr)/n; e_p+ = (q ux, q uy, -pr)/n
    # Maxwell H = (k/ω) × E:
    #   downgoing k/ω = (px, py, -q); upgoing k/ω = (px, py, +q)
    function col(ex, ey, ez, kz_s)
        hx = py * ez - kz_s * ey
        hy = kz_s * ex - px * ez
        ComplexF64[ex, ey, hx, hy]
    end
    # s-pol downgoing & upgoing
    c_sd = col(-uy, ux, 0.0, -q)
    c_su = col(-uy, ux, 0.0, +q)
    # p-pol downgoing & upgoing
    c_pd = col(-q * ux / n, -q * uy / n, -pr / n, -q)
    c_pu = col(+q * ux / n, +q * uy / n, -pr / n, +q)
    W = hcat(c_sd, c_pd, c_su, c_pu)
    W, q
end

"2×2 Redheffer star product for 4×4 Berreman S-matrices (each block 2×2)."
function _star2(A::SMat, B::SMat)::SMat
    A11, A12, A21, A22 = A; B11, B12, B21, B22 = B
    I2m = Matrix{ComplexF64}(I, 2, 2)
    D1 = inv(I2m - B11 * A22)
    D2 = inv(I2m - A22 * B11)
    (A11 + A12 * D1 * B11 * A21, A12 * D1 * B12, B21 * D2 * A21, B22 + B21 * D2 * A22 * B12)
end

"Exact 4×4 Berreman S-matrix of a single anisotropic layer in the virtual vacuum-gap (s,p) basis."
function _aniso_layer_smat(lay::AnisoLayer, ω::Float64, px::Float64, py::Float64, W0::Matrix{ComplexF64})::SMat
    Δ = _berreman_delta(lay.eps, px, py)
    # Check exact isotropic shortcut to avoid degenerate eigenvector conditioning
    e0 = lay.eps[1, 1]
    is_iso = maximum(abs, lay.eps - e0 * I) < 1e-13 * max(abs(e0), 1.0)
    if is_iso
        W, q = _iso_berreman_basis(e0, px, py)
        q_dn = ComplexF64[-q, -q]; q_up = ComplexF64[+q, +q]
    else
        F = eigen(Δ)
        vals = F.values; vecs = F.vectors
        # Classify 2 downgoing (Im q < 0 or Sz < 0) and 2 upgoing (Im q > 0 or Sz > 0)
        score = Float64[]
        for j in 1:4
            q = vals[j]
            if abs(imag(q)) > 1e-10
                push!(score, imag(q))   # >0 upgoing, <0 downgoing
            else
                v = vecs[:, j]
                sz = 0.5 * real(v[1] * conj(v[4]) - v[2] * conj(v[3]))
                push!(score, sz)
            end
        end
        perm = sortperm(score) # first 2 = downgoing (smallest/negative), last 2 = upgoing (largest/positive)
        dn = perm[1:2]; up = perm[3:4]
        W = hcat(vecs[:, dn], vecs[:, up])
        q_dn = vals[dn]; q_up = vals[up]
    end
    # Interface between virtual vacuum gap W0 and layer W:
    # W0 [a0; b0] = W [a; b] => [a; b] = (W^-1 W0) [a0; b0] = [A11 A12; A21 A22] [a0; b0]
    M = W \ W0
    M11 = M[1:2, 1:2]; M12 = M[1:2, 3:4]
    M21 = M[3:4, 1:2]; M22 = M[3:4, 3:4]
    # Propagation across thickness d (z_top to z_bot, Δz = -d for downgoing, +d for upgoing):
    # Downgoing: a(z_bot) = diag(exp(-i ω q_dn d)) a(z_top)  [Im(q_dn) <= 0 => |exp(-i ω q_dn d)| <= 1]
    # Upgoing:   b(z_top) = diag(exp(+i ω q_up d)) b(z_bot)  [Im(q_up) >= 0 => |exp(+i ω q_up d)| <= 1]
    Xd = Diagonal(cis.(-ω .* q_dn .* lay.d))
    Xu = Diagonal(cis.(+ω .* q_up .* lay.d))
    # Eliminate internal amplitudes using exact interface S-matrices + propagation (unconditionally stable!):
    # Top interface (gap -> layer):
    #   [b_top; a_lay_top] = S_top [a_top; b_lay_top]
    #   From M [a_top; b_top] = [a_lay_top; b_lay_top]:
    #   M21 a_top + M22 b_top = b_lay_top  =>  b_top = -M22^-1 M21 a_top + M22^-1 b_lay_top
    #   a_lay_top = (M11 - M12 M22^-1 M21) a_top + M12 M22^-1 b_lay_top
    M22i = inv(M22)
    T11 = -M22i * M21; T12 = M22i
    T21 = M11 - M12 * M22i * M21; T22 = M12 * M22i
    # Bottom interface (layer -> gap): N = W0^-1 W = M^-1
    N = inv(M)
    N11 = N[1:2, 1:2]; N12 = N[1:2, 3:4]; N21 = N[3:4, 1:2]; N22 = N[3:4, 3:4]
    N22i = inv(N22)
    B11 = -N22i * N21; B12 = N22i
    B21 = N11 - N12 * N22i * N21; B22 = N12 * N22i
    # Insert propagation (Xd, Xu) between T and B:
    # S_prop = (0, Xu, Xd, 0)
    Z2 = zeros(ComplexF64, 2, 2)
    S_prop = (Z2, Matrix(Xu), Matrix(Xd), Z2)
    _star2(_star2((T11, T12, T21, T22), S_prop), (B11, B12, B21, B22))
end

"""
    berreman_anisotropic_stack(λ, eps_inc, layers::Vector{AnisoLayer}, eps_sub; theta_deg=0.0, phi_deg=0.0)

Exact 4×4 Berreman S-matrix solver for arbitrary anisotropic (uniaxial/biaxial/tilted) multilayer
EUV mirrors, graded Bragg stacks, and birefringent lens coatings. Returns exact 2×2 complex Jones
reflection & transmission matrices `J_R = [r_ss r_sp; r_ps r_pp]` and `J_T = [t_ss t_sp; t_ps t_pp]`.
"""
function berreman_anisotropic_stack(λ::Float64, eps_inc::ComplexF64, layers::Vector{AnisoLayer},
                                    eps_sub::ComplexF64; theta_deg::Float64 = 0.0, phi_deg::Float64 = 0.0)::BerremanResult
    ω = 2π / λ
    n_inc = sqrt(eps_inc)
    s_th = real(n_inc) * sind(theta_deg)
    px = s_th * cosd(phi_deg); py = s_th * sind(phi_deg)

    W0, _    = _iso_berreman_basis(1.0 + 0im, px, py)
    W_inc, qi = _iso_berreman_basis(eps_inc, px, py)
    W_sub, qs = _iso_berreman_basis(eps_sub, px, py)

    # Top half-space interface (inc -> vac gap)
    Mi = W0 \ W_inc
    Mi22i = inv(Mi[3:4, 3:4])
    S_top = (-Mi22i * Mi[3:4, 1:2], Mi22i,
             Mi[1:2, 1:2] - Mi[1:2, 3:4] * Mi22i * Mi[3:4, 1:2], Mi[1:2, 3:4] * Mi22i)

    # Bottom half-space interface (vac gap -> sub)
    Ms = W_sub \ W0
    Ms22i = inv(Ms[3:4, 3:4])
    S_bot = (-Ms22i * Ms[3:4, 1:2], Ms22i,
             Ms[1:2, 1:2] - Ms[1:2, 3:4] * Ms22i * Ms[3:4, 1:2], Ms[1:2, 3:4] * Ms22i)

    # Cascade layers (cache identical layer tensors for fast 40-60 bilayer Mo/Si mirrors!)
    I2m = Matrix{ComplexF64}(I, 2, 2); Z2 = zeros(ComplexF64, 2, 2)
    S_acc::SMat = (copy(Z2), copy(I2m), copy(I2m), copy(Z2))
    cache = Dict{Tuple{Matrix{ComplexF64}, Float64}, SMat}()
    for lay in layers
        key = (lay.eps, lay.d)
        Sl = get!(cache, key) do
            _aniso_layer_smat(lay, ω, px, py, W0)
        end
        S_acc = _star2(S_acc, Sl)
    end
    S_glob = _star2(_star2(S_top, S_acc), S_bot)

    # Note: S_glob[1] maps incident [a_s; a_p] -> reflected [b_s; b_p], so col 1 = s in, col 2 = p in!
    # Transpose convention for Jones [r_ss r_sp; r_ps r_pp] where r_ab = a_out from b_in:
    # Actually S11[out, in] ALREADY has S11[1,1]=r_ss, S11[1,2]=r_sp, S11[2,1]=r_ps, S11[2,2]=r_pp!
    J_R = S_glob[1]
    J_T = S_glob[3]
    Rs = abs2(J_R[1, 1]) + abs2(J_R[2, 1])
    Rp = abs2(J_R[1, 2]) + abs2(J_R[2, 2])
    tfac = (imag(eps_sub) == 0 && abs(imag(qs)) < 1e-12) ? real(qs) / real(qi) : 0.0
    Ts = (abs2(J_T[1, 1]) + abs2(J_T[2, 1])) * tfac
    Tp = (abs2(J_T[1, 2]) + abs2(J_T[2, 2])) * tfac
    # Note: at normal incidence, e_p+ = -e_p- in x/y so r_pp = -r_ss for a flat isotropic mirror (spec convention)
    ret = _wrap_pi(angle(-J_R[2, 2] / J_R[1, 1]))
    diat = (Rs - Rp) / max(Rs + Rp, 1e-30)
    BerremanResult(J_R, J_T, Rs, Rp, Ts, Tp, ret, diat)
end

# ------------------------------------------------------------------------------
# 5. EUV & DUV Mirror Lens Flare: Névot–Croce, Rayleigh–Rice, Harvey–Shack & Full-Wave
# ------------------------------------------------------------------------------
"""
    nevot_croce_stack(λ, layers, eps_sub, sigma_nm; theta_deg=0.0, pol=:s)

Exact Parratt / Airy multilayer specular reflection including Névot–Croce interfacial roughness
attenuation factor `exp(-2 kz_j kz_{j+1} σ²)` at every interface (amplitude AND phase!).
"""
function nevot_croce_stack(λ::Float64, layers::Vector{Tuple{ComplexF64, Float64}},
                           eps_sub::ComplexF64, sigma_nm::Float64;
                           theta_deg::Float64 = 0.0, pol::Symbol = :s)
    ω = 2π / λ
    kp = ω * sind(theta_deg)
    kz(e) = (q = sqrt(complex(e * ω^2 - kp^2)); imag(q) < 0 ? -q : q)
    # Media top to bottom: [vac, lay_1, ..., lay_L, sub]
    eps_all = vcat([1.0 + 0im], [l[1] for l in layers], [eps_sub])
    d_all   = [l[2] for l in layers]
    qs = [kz(e) for e in eps_all]
    fres(j) = begin
        e1, e2, q1, q2 = eps_all[j], eps_all[j+1], qs[j], qs[j+1]
        r0 = pol === :s ? (q1 - q2) / (q1 + q2) : (e2 * q1 - e1 * q2) / (e2 * q1 + e1 * q2)
        # Névot–Croce roughness factor at interface j -> j+1
        r0 * exp(-2.0 * q1 * q2 * sigma_nm^2)
    end
    r = fres(length(eps_all) - 1)
    for j in length(d_all):-1:1
        rj = fres(j)
        ph = cis(2.0 * qs[j+1] * d_all[j])
        r = (rj + r * ph) / (1.0 + rj * r * ph)
    end
    r
end

"Total Integrated Scatter (TIS) of a rough mirror (Debye–Waller / Rayleigh–Rice) & multi-mirror flare."
function rayleigh_rice_tis(λ::Float64, sigma_msfr_nm::Float64; theta_deg::Float64 = 6.0, n_mirrors::Int = 1)
    arg = (4π * sigma_msfr_nm * cosd(theta_deg) / λ)^2
    tis_1 = 1.0 - exp(-arg)
    tis_lin = arg
    # Cumulative flare across N identical uncorrelated projection mirrors: 1 - (1 - TIS)^N
    flare_n = 1.0 - (1.0 - tis_1)^n_mirrors
    (tis_exact = tis_1, tis_small_sigma = tis_lin, flare_n_mirrors = flare_n)
end

"""
    harvey_shack_psd_tis(λ, A, B, C; f_min=1e-6, f_max=1e-3, theta_deg=6.0, n_mirrors=6)

Integrate an isotropic 2D K-correlation (ABC / Harvey–Shack) MSFR surface PSD:
  PSD_2D(f) = A / (1 + (B f)^2)^(C/2)   [nm⁴]  over spatial frequency band [f_min, f_max] [nm⁻¹]
returning RMS roughness σ_MSFR [nm], single-mirror TIS, and multi-mirror EUV/DUV flare fraction.
"""
function harvey_shack_psd_tis(λ::Float64, A::Float64, B::Float64, C::Float64;
                              f_min::Float64 = 1e-6, f_max::Float64 = 1e-3,
                              theta_deg::Float64 = 6.0, n_mirrors::Int = 6, npts::Int = 4000)
    # Log-spaced trapezoidal integration of 2π f PSD_2D(f) df = 2π f^2 PSD_2D(f) d(ln f)
    u = range(log(f_min), log(f_max), length = npts)
    du = step(u)
    var = 0.0
    for (k, ui) in enumerate(u)
        f = exp(ui)
        psd = A / (1.0 + (B * f)^2)^(C / 2.0)
        w = (k == 1 || k == npts) ? 0.5 : 1.0
        var += w * (2π * f^2 * psd) * du
    end
    sigma_nm = sqrt(var)
    rr = rayleigh_rice_tis(λ, sigma_nm; theta_deg, n_mirrors)
    (sigma_msfr_nm = sigma_nm, tis_1 = rr.tis_exact, flare_n = rr.flare_n_mirrors)
end

"""
    corrugated_mirror_stack(λ, Lx, amp_nm, n_slices, eps_mirror; n_harm=1, phase2=0.0) -> M3DStack

Build a deterministic sinusoidal / multi-harmonic rough mirror surface z(x) = a1 cos(2π x/Lx)
(+ a2 cos(4π x/Lx + φ2)) discretized into `n_slices` staircase patterned layers for full-wave
RCWA flare & specular Debye–Waller / Rayleigh–Rice phase/amplitude verification.
"""
function corrugated_mirror_stack(λ::Float64, Lx::Float64, amp_nm::Float64, n_slices::Int,
                                 eps_mirror::ComplexF64; amp2_nm::Float64 = 0.0, phase2::Float64 = 0.0,
                                 below::UniformStack = UniformStack(ComplexF64[], Float64[], eps_mirror))
    # Surface height z(x) ∈ [-h_max, +h_max]; sample densely to find intervals where z(x) > z_slice
    nsamp = 4096
    xs = [(i - 0.5) * Lx / nsamp for i in 1:nsamp]
    zs = [amp_nm * cos(2π * x / Lx) + amp2_nm * cos(4π * x / Lx + phase2) for x in xs]
    zmin, zmax = minimum(zs), maximum(zs)
    dz = (zmax - zmin) / n_slices
    layers = PatternLayer[]
    for s in 1:n_slices
        # Top-to-bottom slices: slice 1 is top [zmax - dz, zmax], slice n_slices is bottom [zmin, zmin + dz]
        zc = zmax - (s - 0.5) * dz
        # Find contiguous x intervals where z(x) >= zc
        rects = Rect[]
        in_seg = false; x1 = 0.0
        for i in 1:nsamp
            if zs[i] >= zc && !in_seg
                x1 = (i - 1) * Lx / nsamp; in_seg = true
            elseif zs[i] < zc && in_seg
                push!(rects, Rect(x1, (i - 1) * Lx / nsamp, 0.0, Lx, eps_mirror)); in_seg = false
            end
        end
        in_seg && push!(rects, Rect(x1, Lx, 0.0, Lx, eps_mirror))
        cell = MaskCell(Lx, Lx, 1.0 + 0im, rects, 1)
        push!(layers, PatternLayer(cell, dz; form = :li, coef = :analytic))
    end
    M3DStack(λ, 1.0 + 0im, layers, below)
end

# ------------------------------------------------------------------------------
# 6. Pre-built Standardized Lithographic Thick-Mask & Mirror Benchmark Stacks
# ------------------------------------------------------------------------------
"""193.3 nm ArF Thick Binary Cr-on-Quartz Mask (BIM): Quartz superstrate -> CrO(20nm) + Cr(73nm) -> air/water."""
function duv_cr_bim_stack(; pitch::Float64 = 260.0, cd::Float64 = 130.0,
                          h_cr::Float64 = 73.0, h_cro::Float64 = 20.0,
                          immersion::Bool = false, λ::Float64 = 193.3, form::Symbol = :li)
    x1 = 0.5 * (pitch - cd); x2 = 0.5 * (pitch + cd)
    # Light enters from Quartz (top) -> Cr (73 nm) -> CrO ARC (20 nm) -> Air/Water (bottom)
    # (Or standard mask orientation: Quartz -> CrO/Cr -> air; we model Quartz -> Cr 73nm -> CrO 20nm -> air/water)
    c_cr  = MaskCell(pitch, pitch, 1.0 + 0im, [Rect(x1, x2, 0.0, pitch, N_CR_193^2)], 1)
    c_cro = MaskCell(pitch, pitch, 1.0 + 0im, [Rect(x1, x2, 0.0, pitch, N_CRO_193^2)], 1)
    esub  = immersion ? N_H2O_193^2 : (1.0 + 0im)
    layers = h_cro > 0 ? [PatternLayer(c_cr, h_cr; form), PatternLayer(c_cro, h_cro; form)] :
                         [PatternLayer(c_cr, h_cr; form)]
    M3DStack(λ, N_QZ_193^2, layers, UniformStack(ComplexF64[], Float64[], esub))
end

"""
193.3 nm ArF Etched-Quartz Alternating Phase-Shift Mask (Alt-PSM):
  2-layer patterned M3D stack!
  Pitch P = 2*(w_line + w_space) with 2 spaces per period:
    - Space 0 (0°): unetched Quartz
    - Space π (180°): etched into Quartz by d_etch = λ / (2 (n_Qz - 1)) ≈ 171.67 nm (with optional trench bias!)
    - Cr lines (80 nm) separating the 0° and 180° trenches!
"""
function duv_altpsm_stack(; half_pitch::Float64 = 130.0, h_cr::Float64 = 80.0,
                          trench_bias::Float64 = 0.0, undercut::Float64 = 0.0,
                          λ::Float64 = 193.3, form::Symbol = :li)
    P = 4.0 * half_pitch   # full Alt-PSM period: [0° space | Cr | 180° etched space | Cr]
    d_etch = λ / (2.0 * (real(N_QZ_193) - 1.0))  # exact 180° thin-mask etch depth = 171.6696 nm
    # Layer 1 (top, etched into Quartz, thickness d_etch):
    #   Background = Quartz; 180° trench at [2*hp - undercut - bias/2, 3*hp + undercut + bias/2] is air!
    t1 = 2.0 * half_pitch - undercut - 0.5 * trench_bias
    t2 = 3.0 * half_pitch + undercut + 0.5 * trench_bias
    c_etch = MaskCell(P, P, N_QZ_193^2, [Rect(t1, t2, 0.0, P, 1.0 + 0im)], 1)
    # Layer 2 (bottom, Cr absorber, thickness h_cr):
    #   Two Cr lines at [hp, 2*hp] and [3*hp, 4*hp] in air
    c_cr = MaskCell(P, P, 1.0 + 0im, [
        Rect(half_pitch, 2.0 * half_pitch, 0.0, P, N_CR_193^2),
        Rect(3.0 * half_pitch, 4.0 * half_pitch, 0.0, P, N_CR_193^2),
    ], 1)
    M3DStack(λ, N_QZ_193^2, [PatternLayer(c_etch, d_etch; form), PatternLayer(c_cr, h_cr; form)],
             UniformStack(ComplexF64[], Float64[], 1.0 + 0im))
end

"""193.3 nm ArF 6% MoSi Attenuated Phase-Shift Mask (Att-PSM): Quartz -> MoSi(68 nm) -> air."""
function duv_attpsm_stack(; pitch::Float64 = 260.0, cd::Float64 = 130.0,
                          h_mosi::Float64 = 68.0, λ::Float64 = 193.3, form::Symbol = :li)
    x1 = 0.5 * (pitch - cd); x2 = 0.5 * (pitch + cd)
    c_mosi = MaskCell(pitch, pitch, 1.0 + 0im, [Rect(x1, x2, 0.0, pitch, N_MOSI_193^2)], 1)
    M3DStack(λ, N_QZ_193^2, [PatternLayer(c_mosi, h_mosi; form)], UniformStack(ComplexF64[], Float64[], 1.0 + 0im))
end

"""13.5 nm EUV Thick Reflective Mask (TaBN or Low-n RuTa absorber on Ru + 40×(Si/Mo) + SiO2)."""
function euv_mask_stack(cell::MaskCell; h_abs::Float64 = 60.0, nbil::Int = 40,
                        λ::Float64 = 13.5, form::Symbol = :li, coef::Symbol = :analytic, grid = nothing)
    st = UniformStack(vcat([N_RU_EUV^2], repeat([N_SI_EUV^2, N_MO_EUV^2], nbil)),
                      vcat([2.5], repeat([4.17, 2.78], nbil)), N_SIO2_EUV^2)
    M3DStack(λ, 1.0 + 0im, [PatternLayer(cell, h_abs; form, coef, grid)], st)
end

"""
13.5 nm EUV Anisotropic Multilayer Projection Mirror (40–60 bilayers of Mo/Si + Ru cap + optional
interfacial MoSi2 + stress/form uniaxial birefringence Δn = n_e - n_o tilted at angle `theta_c`).
"""
function euv_mirror_aniso_stack(; nbil::Int = 40, d_si::Float64 = 4.17, d_mo::Float64 = 2.78,
                                d_ru::Float64 = 2.5, d_silicide::Float64 = 0.0,
                                delta_n_mo::ComplexF64 = 0.0 + 0im, delta_n_si::ComplexF64 = 0.0 + 0im,
                                theta_c_deg::Float64 = 0.0, phi_c_deg::Float64 = 0.0)
    thc = deg2rad(theta_c_deg); phc = deg2rad(phi_c_deg)
    layers = AnisoLayer[]
    push!(layers, AnisoLayer(uniaxial_eps(N_RU_EUV, N_RU_EUV), d_ru))
    e_si  = uniaxial_eps(N_SI_EUV, N_SI_EUV + delta_n_si; theta_c = thc, phi_c = phc)
    e_mo  = uniaxial_eps(N_MO_EUV, N_MO_EUV + delta_n_mo; theta_c = thc, phi_c = phc)
    e_sil = uniaxial_eps(N_MOSI2_EUV, N_MOSI2_EUV + 0.5 * delta_n_mo; theta_c = thc, phi_c = phc)
    for _ in 1:nbil
        if d_silicide > 0
            push!(layers, AnisoLayer(e_si, d_si - d_silicide))
            push!(layers, AnisoLayer(e_sil, d_silicide))
            push!(layers, AnisoLayer(e_mo, d_mo - d_silicide))
            push!(layers, AnisoLayer(e_sil, d_silicide))
        else
            push!(layers, AnisoLayer(e_si, d_si))
            push!(layers, AnisoLayer(e_mo, d_mo))
        end
    end
    layers
end

end # module M3DLitho
