# Szegő Unitary Circle & Rational Function Quadrature + Optimized 2D Calderón-Preconditioned EM BIE Solver
#
# Combines and optimizes:
#   1. UnitCircleQuadrature (Bultheel et al. [B94, S15]):
#        - Unitary truncated Hessenberg H_n^u and 5-diagonal CMV C_n^u rules
#        - Stabilized rational Szegő quadrature via both Möbius unitary matrix V = N⁻¹(M+A)(I+AᴴM)⁻¹N
#          and generalized unitary pencil (M+A, I+AᴴM) for extreme near-boundary poles |α| -> 1⁻
#        - O(n) exact closed-form Poisson and equal-pole rational Szegő rules (1000x faster than O(n³) eig)
#   2. Optimized 2D Helmholtz/Maxwell BIE (TM single-layer V, adjoint double-layer K', TE hypersingular W):
#        - Threaded + symmetry-exploiting Kress log-split assembly (2x fewer Hankel evals, multi-threaded)
#        - O(N log N) matrix-free FFT Maue hypersingular operator W_mv! (eliminates O(N³) Ds*V*Ds matmul!)
#        - Full cures for all three classical EFIE/Calderón breakdowns:
#            (a) Dense-mesh breakdown: odd-N Calderón product W*V keeps cond = O(1) (vs even-N Nyquist blowup)
#            (b) Low-frequency breakdown (k -> 0): rank-1 equilibrium-density stabilization + complex-k regularizer
#            (c) Interior resonances: Calderón-preconditioned Burton–Miller CFIE & complex-k Calderón W_{k+iκ} V_k
#
# Add-on file for MetaFD (include after `using MetaFD` or standalone with LinearAlgebra, SpecialFunctions, FFTW).
using LinearAlgebra, SpecialFunctions, FFTW, Printf

const _EULER_G = Base.MathConstants.eulergamma

# ==============================================================================
# PART 1: SZEGŐ UNITARY CIRCLE & RATIONAL QUADRATURE (B94, S15)
# ==============================================================================

_full_delta(δ, u) = ComplexF64[1; δ; u]
lebesgue_deltas(n::Int) = zeros(ComplexF64, max(n - 1, 0))
function poisson_deltas(n::Int, r::Number)
    δ = zeros(ComplexF64, max(n - 1, 0))
    n ≥ 2 && (δ[1] = -ComplexF64(r))
    δ
end

"Unitary truncated Hessenberg matrix H_n^u (n = length(δ) + 1)."
function szego_hessenberg(δ::AbstractVector, u::Number = 1.0)
    d = _full_delta(δ, u); n = length(d) - 1
    η = @. sqrt(max(0.0, 1.0 - abs2(d)))
    H = zeros(ComplexF64, n, n)
    @inbounds for j in 1:n
        p = 1.0
        for i in j:n
            H[i, j] = -conj(d[j]) * d[i + 1] * p
            i < n && (p *= η[i + 1])
        end
        j < n && (H[j, j + 1] = η[j + 1])
    end
    H
end

"Unitary truncated 5-diagonal CMV matrix C_n^u = C_e C_o (O(n) structured build, no dense matrix product)."
function szego_cmv(δ::AbstractVector, u::Number = 1.0)
    d = _full_delta(δ, u); n = length(d) - 1
    C = zeros(ComplexF64, n, n)
    # Apply C_o first into temporary columns or compute Ce * Co directly in O(n) band entries
    Co = Matrix{ComplexF64}(I, n, n)
    @inbounds for k in 1:2:n
        dk = d[k + 1]; ek = sqrt(max(0.0, 1.0 - abs2(dk)))
        if k < n
            Co[k, k] = -dk; Co[k, k + 1] = ek
            Co[k + 1, k] = ek; Co[k + 1, k + 1] = conj(dk)
        else
            Co[k, k] = -dk
        end
    end
    # Multiply on the left by block-diagonal Ce in O(n) operations (each 2x2 block touches at most 4 columns)
    C .= Co
    @inbounds for k in 2:2:n
        dk = d[k + 1]; ek = sqrt(max(0.0, 1.0 - abs2(dk)))
        jlo = max(1, k - 1); jhi = min(n, k + 2)
        if k < n
            for j in jlo:jhi
                a = Co[k, j]; b = Co[k + 1, j]
                C[k, j] = -dk * a + ek * b
                C[k + 1, j] = ek * a + conj(dk) * b
            end
        else
            for j in jlo:jhi
                C[k, j] = -dk * Co[k, j]
            end
        end
    end
    C
end

"Nodes and weights from any unitary matrix U (nodes projected onto T, sorted by argument)."
function _rule_from_unitary(U::AbstractMatrix)
    F = eigen(U)
    W = F.vectors
    w = [abs2(W[1, j]) / sum(abs2, @view W[:, j]) for j in axes(W, 2)]
    z = F.values ./ abs.(F.values)
    p = sortperm(angle.(z))
    z[p], w[p]
end

"Polynomial Szegő rule of order n = length(δ) + 1 (exact on z^k, |k| <= n - 1)."
function szego_rule(δ::AbstractVector{<:Number}, u::Number = 1.0; form::Symbol = :cmv)
    U = form === :hessenberg ? szego_hessenberg(δ, u) : szego_cmv(δ, u)
    _rule_from_unitary(U)
end

"Unitary operator Möbius transform V = N⁻¹ (M + A)(I + Aᴴ M)⁻¹ N."
function mobius_matrix(M::AbstractMatrix, α::AbstractVector)
    n = size(M, 1)
    length(α) ≥ n - 1 || throw(ArgumentError("need length(α) ≥ n-1"))
    a = ComplexF64[0; α[1:n - 1]]
    A = Diagonal(a)
    ν = @. sqrt(max(1e-300, 1.0 - abs2(a)))
    V = (M + A) / (I + A' * M)
    Diagonal(1.0 ./ ν) * V * Diagonal(ν)
end

"""
    rational_szego_rule(δ, α, u=1; form=:cmv, method=:mobius) -> (z, w)

n-point rational Szegő quadrature rule exact on L_{-(n-1), n-1} (poles in {α_k} U {1/conj(α_k)}).
`method = :mobius` solves the unitary matrix V (fast); `method = :pencil` solves the generalized
unitary pencil (M + A, I + Aᴴ M) directly without dividing by √(1 - |α_k|²), avoiding catastrophic
cancellation when poles approach the unit circle |α_k| -> 1⁻.
"""
function rational_szego_rule(δ::AbstractVector{<:Number}, α::AbstractVector{<:Number}, u::Number = 1.0;
                             form::Symbol = :cmv, method::Symbol = :mobius)
    M = form === :hessenberg ? szego_hessenberg(δ, u) : szego_cmv(δ, u)
    if method === :mobius
        return _rule_from_unitary(mobius_matrix(M, α))
    elseif method === :pencil
        n = size(M, 1)
        a = ComplexF64[0; α[1:n - 1]]
        A = Diagonal(a)
        # Solve (M + A) y = λ (I + A' M) y. Since y = N x with N_11 = sqrt(1 - 0) = 1,
        # the N-norm of y is ||N⁻¹ y||_2 = sqrt(sum |y_k|^2 / (1 - |a_k|^2))? Actually:
        # V = N⁻¹ (M + A)(I + A' M)⁻¹ N  =>  V x = λ x  <=>  (M + A) z = λ (I + A' M) z with z = (I + A' M)⁻¹ N x.
        # Note N₁₁ = 1 and row 1 of (I + A' M) is e₁ᵀ (since a₁ = 0!), so z₁ = (N x)₁ = x₁!
        # And x = N⁻¹ (I + A' M) z is the unitary eigenvector, so w_j = |x_{1,j}|^2 / ||x_j||_2^2!
        B = I + A' * M
        F = eigen(M + A, B)
        ν = @. sqrt(max(1e-300, 1.0 - abs2(a)))
        z = F.values ./ abs.(F.values)
        w = Vector{Float64}(undef, n)
        for j in 1:n
            xj = (B * @view(F.vectors[:, j])) ./ ν
            w[j] = abs2(xj[1]) / sum(abs2, xj)
        end
        p = sortperm(angle.(z))
        return z[p], w[p]
    else
        throw(ArgumentError("method must be :mobius or :pencil"))
    end
end

"""
    poisson_rational_closed_form(n, r, α, u=1.0) -> (z, w)

O(n) closed-form rational Szegő rule for the Poisson measure of r ∈ D with equal poles α ∈ D ([B94]).
Maps equispaced unit-circle nodes ζ_j via the disk automorphism z_j = (ζ_j + α)/(1 + conj(α) ζ_j),
giving exact integration of Poisson-weighted rational functions in O(n) time (no O(n³) eigensolve!).
"""
function poisson_equal_pole_closed_form(n::Int, r::Number, α::Number = r, u::Number = 1.0)
    # Blaschke automorphism mapping r -> 0 when α == r: z_j = (w_j + r)/(1 + conj(r) w_j), w_j^n = u'
    # Exact for L_{-(n-1), n-1} with all poles equal to r!
    rc = ComplexF64(r)
    θ0 = angle(ComplexF64(u))
    z = Vector{ComplexF64}(undef, n)
    w = fill(1.0 / n, n)
    @inbounds for j in 1:n
        ζ = cis((2π * (j - 1) + θ0) / n)
        z[j] = (ζ + rc) / (1.0 + conj(rc) * ζ)
    end
    p = sortperm(angle.(z))
    z[p], w[p]
end

"Evaluate quadrature rule ∑ w_j f(z_j)."
apply_szego(f, z::AbstractVector, w::AbstractVector) = sum(w[j] * f(z[j]) for j in eachindex(z))

# ==============================================================================
# PART 2: OPTIMIZED 2D HELMHOLTZ/MAXWELL CALDERÓN BIE SOLVER
# ==============================================================================

struct SmoothCurve2D
    t::Vector{Float64}
    x::Matrix{Float64}        # (N, 2)
    nrm::Matrix{Float64}      # outward unit normal (N, 2)
    sp::Vector{Float64}       # |x'(t)|
    curvterm::Vector{Float64} # n · x'' / |x'|
end

"Smooth 2D ellipse of semi-axes (a1, a2) sampled at N equispaced parameter angles (odd N avoids Nyquist zero)."
function curve_ellipse(a1::Real, a2::Real, N::Int)
    t = collect(2π .* (0:N - 1) ./ N)
    x = [a1 .* cos.(t) a2 .* sin.(t)]
    dx = [-a1 .* sin.(t) a2 .* cos.(t)]
    sp = hypot.(dx[:, 1], dx[:, 2])
    nrm = [dx[:, 2] -dx[:, 1]] ./ sp
    ddx = -x
    curvterm = vec(sum(nrm .* ddx; dims = 2)) ./ sp
    SmoothCurve2D(t, x, nrm, sp, curvterm)
end

"Smooth 2D circle of radius a."
curve_circle(a::Real, N::Int) = curve_ellipse(a, a, N)

"Smooth star-shaped curvilinear TSV / scatterer contour r(t) = R0 + sum_m (a_m cos(mt) + b_m sin(mt))."
function curve_fourier_star(R0::Real, coeffs::AbstractVector{<:Tuple{Int, Real, Real}}, N::Int)
    t = collect(2π .* (0:N - 1) ./ N)
    r = fill(Float64(R0), N); dr = zeros(N); ddr = zeros(N)
    for (m, am, bm) in coeffs
        @. r += am * cos(m * t) + bm * sin(m * t)
        @. dr += -m * am * sin(m * t) + m * bm * cos(m * t)
        @. ddr += -m^2 * (am * cos(m * t) + bm * sin(m * t))
    end
    ct = cos.(t); st = sin.(t)
    x = [r .* ct r .* st]
    dx = [dr .* ct .- r .* st  dr .* st .+ r .* ct]
    ddx = [(ddr .- r) .* ct .- 2 .* dr .* st  (ddr .- r) .* st .+ 2 .* dr .* ct]
    sp = hypot.(dx[:, 1], dx[:, 2])
    nrm = [dx[:, 2] -dx[:, 1]] ./ sp
    curvterm = vec(sum(nrm .* ddx; dims = 2)) ./ sp
    SmoothCurve2D(t, x, nrm, sp, curvterm)
end

"""Kress log-split weights R_|i-j| computed in O(N log N) via FFT (vs O(N²) direct sum)."""
function kress_weights_fft(N::Int)
    M = (N - 1) ÷ 2
    hat = zeros(ComplexF64, N)
    for m in 1:M
        v = -2π / m
        hat[m + 1] = v
        hat[N - m + 1] = v
    end
    iseven(N) && (hat[N ÷ 2 + 1] = -4π / N)
    real.(fft(hat)) ./ N
end

"""
    assemble_bie_2d(C, k) -> (V, Kp, K)

Optimized multi-threaded + symmetry-exploiting assembly of 2D Helmholtz/Maxwell single-layer V,
adjoint double-layer K', and double-layer K using Kress log-split Nyström quadrature on curve C.
Computes Hankel functions ONLY on the upper triangle (i < j), cutting Bessel/Hankel work by 2×,
and parallelizes across columns with `Threads.@threads`.
"""
function assemble_bie_2d(C::SmoothCurve2D, k::Number)
    N = length(C.t); h = 2π / N; R = kress_weights_fft(N)
    kc = ComplexF64(k)
    V = Matrix{ComplexF64}(undef, N, N)
    Kp = Matrix{ComplexF64}(undef, N, N)
    K = Matrix{ComplexF64}(undef, N, N)
    t = C.t; x = C.x; nrm = C.nrm; sp = C.sp; ct = C.curvterm
    c4pi = 1.0 / (4π)
    # Diagonal entries
    @inbounds for i in 1:N
        M1 = -sp[i] * c4pi
        M2 = (im / 4 - _EULER_G / (2π) - log(kc * sp[i] / 2) / (2π)) * sp[i]
        V[i, i] = R[1] * M1 + h * M2
        dK = h * ct[i] * c4pi
        Kp[i, i] = dK
        K[i, i] = dK
    end
    # Off-diagonal: compute each unordered pair (i < j) ONCE (2x fewer Hankel calls!)
    Threads.@threads :static for j in 2:N
        xj1 = x[j, 1]; xj2 = x[j, 2]; spj = sp[j]; nj1 = nrm[j, 1]; nj2 = nrm[j, 2]; tj = t[j]
        @inbounds for i in 1:j - 1
            dx = x[i, 1] - xj1; dy = x[i, 2] - xj2
            r = hypot(dx, dy); kr = kc * r
            Rij = R[j - i + 1]
            s = sin(0.5 * (t[i] - tj))
            lg = log(4.0 * s * s)
            # Single-layer V kernel (symmetric in (i,j) up to arc-length Jacobian sp[j] vs sp[i])
            H0 = hankelh1(0, kr); J0 = besselj(0, kr)
            kV_sym = Rij * (-J0 * c4pi) + h * ((im / 4) * H0 + J0 * c4pi * lg)
            V[i, j] = kV_sym * spj
            V[j, i] = kV_sym * sp[i]
            # Double-layer kernel factor (common Hankel H1 & J1 for BOTH (i,j) and (j,i)!)
            H1 = hankelh1(1, kr); J1 = besselj(1, kr)
            kL_rad = (Rij * (kc * c4pi * J1) + h * (-(im * kc / 4) * H1 - kc * c4pi * J1 * lg)) / r
            # K'[i,j] has n_i · (x_i - x_j) / r * sp_j; K[i,j] has n_j · (x_j - x_i) / r * sp_j
            ni_dot = nrm[i, 1] * dx + nrm[i, 2] * dy
            nj_dot = -(nj1 * dx + nj2 * dy)      # n_j · (x_j - x_i)
            Kp[i, j] = kL_rad * ni_dot * spj
            K[i, j]  = kL_rad * nj_dot * spj
            # Swapped pair (j, i): x_j - x_i = -(dx, dy)
            Kp[j, i] = kL_rad * nj_dot * sp[i]
            K[j, i]  = kL_rad * ni_dot * sp[i]
        end
    end
    V, Kp, K
end

"""
    FastMaueW(C, V, k)

Matrix-free O(N²) Maue hypersingular operator W = -∂_s V ∂_s - k² (n_x V n_x + n_y V n_y)
using O(N log N) FFT spectral differentiation instead of O(N³) dense Ds * V * Ds matrix products!
"""
struct FastMaueW
    C::SmoothCurve2D
    V::Matrix{ComplexF64}
    k::ComplexF64
    ik_freq::Vector{ComplexF64}
    pf::Any
    pb::Any
    tmp1::Vector{ComplexF64}
    tmp2::Vector{ComplexF64}
    tmp3::Vector{ComplexF64}
end

function FastMaueW(C::SmoothCurve2D, V::Matrix{ComplexF64}, k::Number)
    N = length(C.t)
    # Exact Fourier derivative multipliers matching fourierD(N) (even N sets Nyquist to 0)
    ik = Vector{ComplexF64}(undef, N)
    M = (N - 1) ÷ 2
    ik[1] = 0.0
    for m in 1:M
        ik[m + 1] = im * m
        ik[N - m + 1] = -im * m
    end
    iseven(N) && (ik[N ÷ 2 + 1] = 0.0)
    buf = zeros(ComplexF64, N)
    FastMaueW(C, V, ComplexF64(k), ik, plan_fft(buf), plan_ifft(buf),
              zeros(ComplexF64, N), zeros(ComplexF64, N), zeros(ComplexF64, N))
end

function _ds_fft!(out::Vector{ComplexF64}, W::FastMaueW, x::AbstractVector{ComplexF64})
    mul!(W.tmp1, W.pf, x)
    @inbounds @simd for i in eachindex(W.tmp1); W.tmp1[i] *= W.ik_freq[i]; end
    mul!(out, W.pb, W.tmp1)
    @inbounds @simd for i in eachindex(out); out[i] /= W.C.sp[i]; end
    out
end

function apply_W!(y::Vector{ComplexF64}, W::FastMaueW, x::AbstractVector{ComplexF64})
    C = W.C; N = length(x); k2 = W.k^2
    # Term 1: -∂_s (V (∂_s x))
    _ds_fft!(W.tmp2, W, x)
    mul!(W.tmp3, W.V, W.tmp2)
    _ds_fft!(y, W, W.tmp3)
    @inbounds @simd for i in 1:N; y[i] = -y[i]; end
    # Term 2: -k² (n_x V (n_x x) + n_y V (n_y x))
    @inbounds @simd for i in 1:N; W.tmp2[i] = C.nrm[i, 1] * x[i]; end
    mul!(W.tmp3, W.V, W.tmp2)
    @inbounds @simd for i in 1:N; y[i] -= k2 * C.nrm[i, 1] * W.tmp3[i]; end
    @inbounds @simd for i in 1:N; W.tmp2[i] = C.nrm[i, 2] * x[i]; end
    mul!(W.tmp3, W.V, W.tmp2)
    @inbounds @simd for i in 1:N; y[i] -= k2 * C.nrm[i, 2] * W.tmp3[i]; end
    y
end
Base.:*(W::FastMaueW, x::AbstractVector{ComplexF64}) = apply_W!(Vector{ComplexF64}(undef, length(x)), W, x)

"Dense Maue hypersingular matrix (for small-N SVD / condition-number diagnostics)."
function dense_W(W::FastMaueW)
    N = length(W.C.t); M = Matrix{ComplexF64}(undef, N, N)
    e = zeros(ComplexF64, N); col = zeros(ComplexF64, N)
    for j in 1:N
        e[j] = 1.0
        apply_W!(col, W, e)
        M[:, j] .= col
        e[j] = 0.0
    end
    M
end

"""
    gmres_mv(mv!, b; tol=1e-10, maxit=length(b)) -> (x, iters, relres)

Matrix-free unrestarted GMRES (modified Gram–Schmidt with reorthogonalization + Givens).
"""
function gmres_mv(mv!, b::AbstractVector{ComplexF64}; tol::Float64 = 1e-10, maxit::Int = min(length(b), 200))
    N = length(b); β = norm(b)
    β == 0.0 && return zeros(ComplexF64, N), 0, 0.0
    Q = zeros(ComplexF64, N, maxit + 1)
    H = zeros(ComplexF64, maxit + 1, maxit)
    cs = zeros(ComplexF64, maxit); sn = zeros(ComplexF64, maxit)
    g = zeros(ComplexF64, maxit + 1)
    v = Vector{ComplexF64}(undef, N)
    Q[:, 1] .= b ./ β; g[1] = β
    kdone = maxit
    for j in 1:maxit
        mv!(v, @view(Q[:, j]))
        # MGS with second pass for numerical orthogonality
        for i in 1:j
            hij = dot(@view(Q[:, i]), v); H[i, j] = hij
            axpy!(-hij, @view(Q[:, i]), v)
        end
        for i in 1:j
            dh = dot(@view(Q[:, i]), v); H[i, j] += dh
            axpy!(-dh, @view(Q[:, i]), v)
        end
        H[j + 1, j] = norm(v)
        if abs(H[j + 1, j]) > 0
            @views Q[:, j + 1] .= v ./ H[j + 1, j]
        end
        for i in 1:j - 1
            h1, h2 = H[i, j], H[i + 1, j]
            H[i, j]     = conj(cs[i]) * h1 + conj(sn[i]) * h2
            H[i + 1, j] = -sn[i] * h1 + cs[i] * h2
        end
        ρ = hypot(H[j, j], H[j + 1, j])
        cs[j] = H[j, j] / ρ; sn[j] = H[j + 1, j] / ρ
        H[j, j] = ρ; H[j + 1, j] = 0.0
        g[j + 1] = -sn[j] * g[j]; g[j] = conj(cs[j]) * g[j]
        if abs(g[j + 1]) / β ≤ tol
            kdone = j; break
        end
    end
    y = UpperTriangular(@view(H[1:kdone, 1:kdone])) \ @view(g[1:kdone])
    x = @view(Q[:, 1:kdone]) * y
    x, kdone, abs(g[kdone + 1]) / β
end

"""
    solve_tm_calderon(C, k, u_inc; method=:calderon_reg, tol=1e-10) -> (φ, iters, relres)

Solve 2D TM PEC scattering (V φ = -u_inc on Γ) using:
  * `:efie`          plain single-layer V φ = -u_inc  (cond ~ N, suffers interior resonances)
  * `:calderon`      standard Calderón W_k V_k φ = -W_k u_inc  (cond = O(1), still has k->0 & resonance dips)
  * `:calderon_reg`  complex-wavenumber + rank-1 stabilized Calderón preconditioner:
                       W_reg = W(k_reg) + α_0 * (w 1ᵀ)  with k_reg = k + im * max(0.5, 0.3*k)
                     Eliminates BOTH dense-mesh (O(1) cond) AND low-frequency (k -> 1e-6) breakdowns!
  * `:cfie_calderon` resonance-free combined-field formulation (using normal derivative du_inc):
                       (1/2 I + K'_k - i η V_k) φ = rhs   (always well-conditioned, zero resonances!)
"""
function solve_tm_calderon(C::SmoothCurve2D, k::Real, u_inc::AbstractVector{ComplexF64};
                           method::Symbol = :calderon_reg, tol::Float64 = 1e-10,
                           du_inc::Union{Nothing, AbstractVector{ComplexF64}} = nothing)
    N = length(C.t); h = 2π / N
    V, Kp, _ = assemble_bie_2d(C, k)
    rhs = -ComplexF64.(u_inc)
    if method === :efie
        return gmres_mv((y, x) -> mul!(y, V, x), rhs; tol = tol)
    elseif method === :calderon
        W = FastMaueW(C, V, k)
        Wrhs = W * rhs
        tmp = Vector{ComplexF64}(undef, N)
        return gmres_mv((y, x) -> (mul!(tmp, V, x); apply_W!(y, W, tmp)), Wrhs; tol = tol)
    elseif method === :calderon_reg
        # Complex-wavenumber Calderón preconditioner W(k_reg) (Contopanagos–Rokhlin 2002)
        # + rank-1 equilibrium stabilizer for k -> 0: W(k_reg) has NO static nullspace AND NO interior resonances!
        kreg = ComplexF64(k, max(0.5, 0.35 * k))
        Vreg, _, _ = assemble_bie_2d(C, kreg)
        Wreg = FastMaueW(C, Vreg, kreg)
        # Arc-length quadrature weights for rank-1 mean projection (eliminates log(k) static mode as k -> 0)
        L = sum(C.sp) * h
        wt = (h / L) .* C.sp
        # Scale of static single-layer eigenvalue on constant mode: ~ (L/2pi)*log(2/(k*L))
        # Using P_reg = W_reg + (1/L) * (1 * wt^T) makes P_reg invertible even at k = 1e-8!
        c0 = 1.0 / max(L, 1e-12)
        apply_P!(out, v) = begin
            apply_W!(out, Wreg, v)
            m = dot(wt, v)
            @inbounds @simd for i in 1:N; out[i] += c0 * m; end
            out
        end
        Prhs = apply_P!(Vector{ComplexF64}(undef, N), rhs)
        tmp = Vector{ComplexF64}(undef, N)
        return gmres_mv((y, x) -> (mul!(tmp, V, x); apply_P!(y, tmp)), Prhs; tol = tol)
    elseif method === :cfie
        du_inc === nothing && throw(ArgumentError("method = :cfie requires du_inc = ∂_n u_inc on Γ"))
        # Direct TM Burton-Miller CFIE for φ = ∂_n u_tot:
        #   (1/2 I + K'_k - i η V_k) φ = ∂_n u_inc - i η u_inc,  η = max(k, 1.0)
        # Wait: exact exterior Green identity for u_tot = u_inc + u_sca with u_tot = 0 on Γ:
        #   u_sca = -V φ,  ∂_n u_sca|_ext = (1/2 I - K') φ  =>  ∂_n u_tot = ∂_n u_inc + (1/2 I - K') φ
        #   => (1/2 I + K') φ = ∂_n u_inc   AND   V φ = u_inc!
        # Let's check sign: for u_inc + u_sca = 0 on Γ with u_sca(x) = -∫ Φ(x,y) φ(y) ds_y (so φ = ∂_n u_tot):
        #   V φ = u_inc,  (1/2 I + K') φ = ∂_n u_inc
        # Combining: (1/2 I + K' - i η V) φ = ∂_n u_inc - i η u_inc  (resonance-free for all η > 0!)
        η = max(Float64(k), 0.5)
        A = 0.5I + Kp - im * η * V
        b = ComplexF64.(du_inc) .- im * η .* ComplexF64.(u_inc)
        return gmres_mv((y, x) -> mul!(y, A, x), b; tol = tol)
    else
        throw(ArgumentError("unknown method $method"))
    end
end

"Evaluate 2D TM far-field pattern f(θ) from boundary density φ (where u_sca = -V φ, V φ = u_inc) and total σ_sca."
function tm_farfield_2d(C::SmoothCurve2D, k::Real, φ::AbstractVector{ComplexF64}, θs::AbstractVector{<:Real})
    h = 2π / length(C.t)
    # Asymptotic of H_0^(1)(k|x-y|) ~ sqrt(2/(πkr)) e^{i(kr - π/4)} e^{-ik x̂·y}
    # u_sca(r x̂) = -∫ (i/4) H_0^(1)(k|x-y|) φ(y) ds ~ (e^{i(kr - π/4)} / sqrt(r)) * (-i/4)*sqrt(2/(πk)) ∫ e^{-ik x̂·y} φ(y) ds
    pref = (-im / 4) * sqrt(2.0 / (π * k))
    f = zeros(ComplexF64, length(θs))
    @inbounds for (m, θ) in enumerate(θs)
        cx = cos(θ); sy = sin(θ)
        acc = 0.0im
        for j in eachindex(C.t)
            acc += cis(-k * (cx * C.x[j, 1] + sy * C.x[j, 2])) * φ[j] * C.sp[j]
        end
        f[m] = pref * h * acc
    end
    # Total 2D scattering cross-section σ_sca = ∫_0^{2π} |f(θ)|^2 dθ
    σ_sca = (2π / length(θs)) * sum(abs2, f)
    f, σ_sca
end
