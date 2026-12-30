# subgrid1d.jl -- energy-conserving space-time subgridding (local time stepping) for the 1D
# Maxwell system (normalised units, thesis sign convention)
#       eps E_t = H_x ,      H_t = E_x                        (mu = 1)
# on a coarse | fine | coarse block layout with PEC walls at the two outer ends.
#
# Each block is a staggered summation-by-parts (SBP) discretisation
#   E nodes x_0..x_N (mass M_E = eps h diag(1/2,1,...,1,1/2)),  H nodes x_{1/2}..x_{N-1/2} (M_H = h I)
#   D_f = A^{-1} B / h                 (B: a*(E_{i+1}-E_i), A symmetric tridiagonal, row sums = a)
#   M_E D_b H = -B^T A^{-1} H + e_N lam_R - e_0 lam_L      (D_b = weighted adjoint of D_f + traces)
# so that (D_b H, E)_{M_E} + (H, D_f E)_{M_H} = E_N lam_R - E_0 lam_L exactly.
#   yee2:     A = I, a = 1                          (classical Yee with half-cell end masses)
#   compact4: A = tridiag(alpha, 1, alpha), alpha = 1/22, a = 12/11 in the interior, end rows
#             (1+alpha, alpha) [or nexp explicit rows (1+2alpha)] -- symmetric, SPD.
# Time: leapfrog in every block, fine blocks take r substeps of tau = dt/r.  The interface
# magnetic field lam (one unknown per interface and coarse step) is held constant over the coarse
# step and fixed by the time-averaged continuity constraint
#   (E_c^{n+1} + E_c^n)/2 = (1/r) sum_m (E_f^{n+(m+1)/r} + E_f^{n+m/r})/2        at the interface
# which makes the sum of the block energies W_c + W_f exactly conserved (see compact4 tex, Sec. subgrid).
# Because the system is linear, the constraint is solved exactly with a precomputed response of the
# fine block to a unit interface field (2x2 linear system per coarse step, no iteration).
module SubGrid1D
using LinearAlgebra, Printf
using ..MetaFDCore: STAGGERED

export SGBlock, SGProblem, SGUniform, sg_step!, sg_energy, rho_eff, xE, xH, set_pulse!, l2err, block_energy_now

"Symmetric tridiagonal LU (no pivoting; A is SPD and diagonally dominant)."
struct SymTri
    n::Int; e::Vector{Float64}; l::Vector{Float64}; u::Vector{Float64}
end
function SymTri(d::Vector{Float64}, e::Vector{Float64})
    n = length(d); u = similar(d); l = zeros(n)
    u[1] = d[1]
    for i in 2:n
        l[i] = e[i-1] / u[i-1]; u[i] = d[i] - l[i] * e[i-1]
    end
    SymTri(n, e, l, u)
end
function trisolve!(x, T::SymTri)
    n = T.n
    @inbounds for i in 2:n; x[i] -= T.l[i] * x[i-1]; end
    @inbounds x[n] /= T.u[n]
    @inbounds for i in n-1:-1:1; x[i] = (x[i] - T.e[i] * x[i+1]) / T.u[i]; end
    x
end

mutable struct SGBlock
    N::Int; h::Float64; x0::Float64
    scheme::Symbol; α::Float64; a::Float64
    d::Vector{Float64}; e::Vector{Float64}; T::SymTri
    mE::Vector{Float64}
    pecL::Bool; pecR::Bool
    E::Vector{Float64}; H::Vector{Float64}; Hold::Vector{Float64}
    g::Vector{Float64}; r::Vector{Float64}
end
xE(b::SGBlock) = b.x0 .+ (0:b.N) .* b.h
xH(b::SGBlock) = b.x0 .+ ((0:b.N-1) .+ 0.5) .* b.h

"""
    SGBlock(N, h, x0; scheme=:yee2, eps=1.0, pecL=false, pecR=false, nexp=0)

Block of N cells on [x0, x0+N h].  `nexp` rows next to each end use the explicit (Yee) row
(1+2 alpha) H' = a (E_{i+1}-E_i)/h; the next row is the transition row (1+alpha, alpha).
"""
function SGBlock(N::Int, h::Float64, x0::Float64; scheme::Symbol = :yee2, eps = 1.0, pecL = false, pecR = false,
                 nexp::Int = 0)
    s = STAGGERED[scheme]
    s.b == 0 || error("subgrid1d supports 3-point schemes only (:yee2, :compact4)")
    α, a = s.α, s.a
    e = fill(α, N - 1)
    for i in 1:N-1
        (i <= nexp || i + 1 > N - nexp) && (e[i] = 0.0)
    end
    d = [a - (i > 1 ? e[i-1] : 0.0) - (i < N ? e[i] : 0.0) for i in 1:N]
    epsv = eps isa Number ? fill(Float64(eps), N + 1) : collect(Float64, eps)
    w = ones(N + 1); w[1] = 0.5; w[end] = 0.5
    mE = epsv .* w .* h
    SGBlock(N, h, x0, scheme, α, a, d, e, SymTri(d, e), mE, pecL, pecR,
            zeros(N + 1), zeros(N), zeros(N), zeros(N), zeros(N + 1))
end

"out = D_f E (H nodes)."
function dfwd!(out, b::SGBlock, E)
    ah = b.a / b.h
    @inbounds for i in 1:b.N; out[i] = ah * (E[i+1] - E[i]); end
    trisolve!(out, b.T)
end
"r = -B^T A^{-1} H (E nodes, NOT divided by the mass)."
function dbwd_raw!(r, b::SGBlock, H)
    g = b.g; g .= H; trisolve!(g, b.T)
    N = b.N; a = b.a
    @inbounds begin
        r[1] = a * g[1]
        for i in 2:N; r[i] = a * (g[i] - g[i-1]); end
        r[N+1] = -a * g[N]
    end
    r
end

"""
One leapfrog step of size dt on a block with interface fields (λL, λR) held fixed.
Returns the block energy at the START of the step,
    W^n = 1/2 (E^n, E^n)_{M_E} + 1/2 (H^{n+1/2}, H^{n-1/2})_{M_H}.
"""
function substep!(b::SGBlock, dt, λL, λR)
    b.Hold .= b.H
    dfwd!(b.g, b, b.E)
    @inbounds for i in 1:b.N; b.H[i] += dt * b.g[i]; end
    W = 0.0
    @inbounds for i in 1:b.N+1; W += 0.5 * b.mE[i] * b.E[i]^2; end
    @inbounds for i in 1:b.N; W += 0.5 * b.h * b.H[i] * b.Hold[i]; end
    dbwd_raw!(b.r, b, b.H)
    b.r[1] -= λL; b.r[end] += λR
    @inbounds for i in 1:b.N+1; b.E[i] += dt * b.r[i] / b.mE[i]; end
    b.pecL && (b.E[1] = 0.0)
    b.pecR && (b.E[end] = 0.0)
    W
end

"r substeps of size dt/r on the fine block; returns (W at start, time-averaged E at the two ends)."
function fine_run!(F::SGBlock, r::Int, dt, λL, λR)
    τ = dt / r
    aL = 0.0; aR = 0.0; W = 0.0
    for m in 1:r
        eL = F.E[1]; eR = F.E[end]
        w = substep!(F, τ, λL, λR)
        m == 1 && (W = w)
        aL += (eL + F.E[1]) / 2; aR += (eR + F.E[end]) / 2
    end
    W, aL / r, aR / r
end

mutable struct SGProblem
    L::SGBlock; F::SGBlock; R::SGBlock
    r::Int; dt::Float64
    K::Matrix{Float64}; Kinv::Matrix{Float64}
    respE::NTuple{2, Vector{Float64}}; respH::NTuple{2, Vector{Float64}}
    λ::Vector{Float64}
    t::Float64
end

"""
    SGProblem(L, F, R, r, dt)

Coarse block L (its right end is interface Γ_L), fine block F (h_F = h_L / r), coarse block R
(its left end is interface Γ_R).  Precomputes the response of F to unit interface fields.
"""
function SGProblem(L::SGBlock, F::SGBlock, R::SGBlock, r::Int, dt::Float64)
    @assert isapprox(L.x0 + L.N * L.h, F.x0) && isapprox(F.x0 + F.N * F.h, R.x0)
    Es, Hs = copy(F.E), copy(F.H)
    resp = map(((1.0, 0.0), (0.0, 1.0))) do (lL, lR)
        F.E .= 0; F.H .= 0
        _, aL, aR = fine_run!(F, r, dt, lL, lR)
        (copy(F.E), copy(F.H), aL, aR)
    end
    F.E .= Es; F.H .= Hs
    G = [resp[1][3] resp[2][3]; resp[1][4] resp[2][4]]        # d(avg E_F at L,R)/d(λL,λR)
    K = [dt/(2L.mE[end])-G[1, 1]  -G[1, 2];
         -G[2, 1]  -dt/(2R.mE[1])-G[2, 2]]
    SGProblem(L, F, R, r, dt, K, inv(K), (resp[1][1], resp[2][1]), (resp[1][2], resp[2][2]), zeros(2), 0.0)
end

"One coarse step of the coupled problem. Returns the total discrete energy at the start of the step."
function sg_step!(P::SGProblem)
    dt = P.dt; L, F, R = P.L, P.F, P.R
    eL0 = L.E[end]; eR0 = R.E[1]
    WL = substep!(L, dt, 0.0, 0.0)
    WR = substep!(R, dt, 0.0, 0.0)
    WF, fL, fR = fine_run!(F, P.r, dt, 0.0, 0.0)
    cL = (eL0 + L.E[end]) / 2; cR = (eR0 + R.E[1]) / 2
    r1 = fL - cL; r2 = fR - cR
    λL = P.Kinv[1, 1] * r1 + P.Kinv[1, 2] * r2
    λR = P.Kinv[2, 1] * r1 + P.Kinv[2, 2] * r2
    L.E[end] += dt * λL / L.mE[end]
    R.E[1] -= dt * λR / R.mE[1]
    F.E .+= λL .* P.respE[1] .+ λR .* P.respE[2]
    F.H .+= λL .* P.respH[1] .+ λR .* P.respH[2]
    P.λ[1] = λL; P.λ[2] = λR
    P.t += dt
    WL + WF + WR
end

"Uniform single-block reference (PEC at both ends)."
mutable struct SGUniform
    B::SGBlock; dt::Float64; t::Float64
end
sg_step!(U::SGUniform) = (W = substep!(U.B, U.dt, 0.0, 0.0); U.t += U.dt; W)

"Interface continuity defect |avg E_c - avg E_f| is zero by construction; this returns the last λ."
lambdas(P::SGProblem) = copy(P.λ)

"""
Normalised spectral radius ρ_eff = (h/2) ||M_H^{1/2} D_f M_E^{-1/2}||_2 of a block (eps = 1).
The leapfrog energy of the block is positive definite iff c dt/h < 1/ρ_eff.
"""
function rho_eff(scheme::Symbol, N::Int; pecL = false, pecR = false, nexp = 0)
    b = SGBlock(N, 1.0, 0.0; scheme = scheme, pecL = pecL, pecR = pecR, nexp = nexp)
    Df = zeros(N, N + 1)
    for j in 1:N+1
        ej = zeros(N + 1); ej[j] = 1
        Df[:, j] = dfwd!(zeros(N), b, ej)
    end
    keep = [j for j in 1:N+1 if !((j == 1 && pecL) || (j == N + 1 && pecR))]
    Lm = Df[:, keep] * Diagonal(1 ./ sqrt.(b.mE[keep]))    # M_H = h I with h = 1
    opnorm(Lm) / 2
end

"Set E^0 = f(x) and H^{-dt/2} = g(x, -dt/2) on a block (g(x,t) = exact H)."
function set_pulse!(b::SGBlock, Ef, Hf, dt)
    b.E .= Ef.(xE(b)); b.H .= Hf.(xH(b), -dt / 2)
    b.pecL && (b.E[1] = 0.0); b.pecR && (b.E[end] = 0.0)
    b
end
set_pulse!(P::SGProblem, Ef, Hf) = (set_pulse!(P.L, Ef, Hf, P.dt); set_pulse!(P.F, Ef, Hf, P.dt / P.r);
                                    set_pulse!(P.R, Ef, Hf, P.dt); P)

"Mass-weighted L2 error of E against Eex(x) over all blocks."
l2err(P::SGProblem, Eex) = sqrt(sum(sum(b.mE .* (b.E .- Eex.(xE(b))) .^ 2) for b in (P.L, P.F, P.R)))
l2err(U::SGUniform, Eex) = sqrt(sum(U.B.mE .* (U.B.E .- Eex.(xE(U.B))) .^ 2))
end # module
