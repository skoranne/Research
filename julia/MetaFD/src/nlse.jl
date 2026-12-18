# Split-step Fourier solvers for the nonlinear Schrödinger equation (NLSE / GNLSE) and for the
# coupled fundamental/second-harmonic (SHG) envelope equations.  One code path for CPU (FFTW) and
# GPU (CUDA.CUFFT): every array lives on the device chosen by `dev` (identity -> Array, CuArray ->
# GPU) and all updates are broadcasts or in-place FFT plans (AbstractFFTs plan_fft!/plan_ifft!).
#
# ---------------------------------------------------------------------------------------------
# UNITS / CONVENTIONS (unit-agnostic code; the helpers below use the "physical" set)
#   physical set:  T [ps], z [m], ω and Ω [rad/ps], β_k [ps^k/m], γ [1/(W m)], |A|^2 = P [W]
#                  (SHG model: |a_j|^2 = intensity [W/m^2], Γ [W^-1/2])
#   Any consistent set works (scripts/20_nlse.jl part (g) uses the MetaFD normalised units:
#   length 1 um, time a/c, field 1e9 V/m, |A| = complex field amplitude).
#   Field:  E(z,t) = Re[ A(z,T) exp(i(β0 z - ω0 t)) ],  T = t - β1ref z  (retarded time).
#   Spectrum: A(T) = Σ_Ω Ã(Ω) exp(-iΩT)  (Agrawal convention), i.e. the optical frequency of a
#   component is ω0 + Ω.  With Julia's fft (kernel e^{-iω_k t}) this means Ω = -2π fftfreq.
#   GNLSE (Agrawal, Nonlinear Fiber Optics, eq. 2.3.36):
#     ∂A/∂z = D̂ A + iγ (1 + i s ∂_T) [ A ∫ R(t') |A(T-t')|^2 dt' ]
#     D̂ in Fourier space:  D(Ω) = i Σ_{k≥2} β_k Ω^k / k!  - α/2          (β-series)
#                     or   D(Ω) = i [ k(ω0+Ω) - k(ω0) - k'(ωref) Ω ]       (full dispersion)
#     s = 1/ω0 (self-steepening, off by default), R(t) = (1-fR) δ(t) + fR hR(t),
#     hR = Blow–Wood: (τ1²+τ2²)/(τ1 τ2²) e^{-t/τ2} sin(t/τ1), τ1 = 12.2 fs, τ2 = 32 fs, fR = 0.18.
#   SHG (Boyd convention, plane wave / intensity-normalised a_j = sqrt(2 n_j ε0 c) A_j):
#     ∂a1/∂z = D1 a1 + iΓ σ(z) a2 a1*,   ∂a2/∂z = D2 a2 + iΓ σ(z) a1²
#     D1(Ω) = i[k(ω0+Ω) - k(ω0) - k'(ω0)Ω],  D2(Ω) = i[k(2ω0+Ω) - 2k(ω0) - k'(ω0)Ω - K_G]
#     (D2(0) = Δk = k(2ω0)-2k(ω0): phase mismatch; GVM and GVD of both waves included exactly)
#     Γ = 2 ω0 d_eff / (n1 c sqrt(2 n2 ε0 c)) so that undepleted I2 = Γ² I1² L² (= 8π²d²L²I1²/(n1²n2ε0cλ²)).
#     QPM: :domains -> σ(z) = ±1 alternating every Λ/2 (resolved; dz must divide Λ/2),
#          :averaged -> σ = 2/π, K_G = 2π/Λ (first-order QPM, large steps allowed).
#   State = N×m matrix (m = 1 NLSE, m = 2 SHG); FFTs along dim 1.
# Steppers: :ssfm  symmetric (Strang) split, 2nd order; Kerr substep exact when s = fR = 0,
#                  otherwise classical RK4 for the nonlinear substep.
#           :rk4ip Runge–Kutta in the interaction picture (Hult, JLT 25, 3770 (2007)), 4th order.
# ---------------------------------------------------------------------------------------------
using FFTW

const C_M_PS = 2.99792458e-4        # speed of light, m/ps
const C_UM_PS = 299.792458          # um/ps
const EPS0_SI = 8.8541878128e-12
const C_SI = 299_792_458.0

# ------------------------------------------------------------------------- grid & dispersion
struct TimeGrid
    N::Int; dt::Float64
    t::Vector{Float64}        # centred time samples
    Ω::Vector{Float64}        # physical angular detuning of each FFT bin (Agrawal sign)
end
TimeGrid(N::Integer, Tw::Real) = (dt = Tw / N;
    TimeGrid(N, dt, collect(((0:N-1) .- N ÷ 2) .* dt), -2π .* collect(fftfreq(N, 1 / dt))))

"λ [um] <-> ω [rad/ps]"
omega_of_lambda(λum) = 2π * C_UM_PS / λum
lambda_of_omega(ω) = 2π * C_UM_PS / ω
"wavenumber k(ω) = n ω / c [1/m] for an index function n(λ_um); ω in rad/ps"
wavenumber(nfun, ω) = nfun(lambda_of_omega(ω)) * ω / C_M_PS

"""
    kderivs(kfun, ω0; order=4, h=1e-5) -> [k, k', k'', ..., k^(order)]
Derivatives of k(ω) by central differences in 512-bit BigFloat (kfun must accept BigFloat;
`sellmeier_LN` does).  Relative step h·ω0; truncation O(h²) ~ 1e-10.
"""
function kderivs(kfun, ω0; order = 4, h = 1e-5)
    setprecision(BigFloat, 512) do
        w = BigFloat(ω0); dh = w * BigFloat(h)
        out = Float64[Float64(kfun(w))]
        for n in 1:order
            s = sum((-1)^j * binomial(n, j) * kfun(w + (BigFloat(n) / 2 - j) * dh) for j in 0:n)
            push!(out, Float64(s / dh^n))
        end
        out
    end
end
"β_k (k = 0..order) [ps^k/m] at λ0 for index function nfun(λ_um)."
beta_coeffs(nfun, λ0um; order = 4) = kderivs(ω -> wavenumber(nfun, ω), omega_of_lambda(λ0um); order = order)
"group index c k'(ω)"
group_index(nfun, λ0um) = beta_coeffs(nfun, λ0um; order = 1)[2] * C_M_PS
"zero-dispersion wavelength (β2 = 0) by bisection in [a, b] um"
function zdw(nfun, a, b; tol = 1e-7)
    f(λ) = beta_coeffs(nfun, λ; order = 2)[3]
    fa = f(a); sign(fa) == sign(f(b)) && return NaN
    while b - a > tol
        m = (a + b) / 2; fm = f(m)
        sign(fm) == sign(fa) ? (a = m; fa = fm) : (b = m)
    end
    (a + b) / 2
end

"D(Ω) = i Σ β_k Ω^k/k! (β = [β2, β3, ...]) + i β1rel Ω - α/2"
function dispersion_beta(Ω::AbstractVector, β::AbstractVector; β1rel = 0.0, α = 0.0)
    [im * (β1rel * w + sum((b * w^(k + 1) / factorial(k + 1) for (k, b) in enumerate(β)); init = 0.0)) - α / 2
     for w in Ω]
end
"""
D(Ω) = i[k(ω0+Ω) - kref - k1ref Ω] for a wavenumber function kfun(ω) (any units consistent with Ω).
Bins with ω0+Ω outside `band` (ω_lo, ω_hi) get an amplitude damping -absorb instead (Sellmeier
validity / negative frequencies).
"""
function dispersion_k(Ω::AbstractVector, ω0, kfun; kref = kfun(ω0), k1ref = kderivs(kfun, ω0; order = 1)[2],
                      band = (0.0, Inf), absorb = 0.0)
    [begin
         ω = ω0 + w
         band[1] < ω < band[2] ? im * (kfun(ω) - kref - k1ref * w) : complex(-absorb)
     end for w in Ω]
end
"full dispersion from an index function nfun(λ_um), physical units (Ω rad/ps, 1/m)"
dispersion_index(Ω, λ0um, nfun; λband = (0.4, 5.0), kw...) =
    dispersion_k(Ω, omega_of_lambda(λ0um), ω -> wavenumber(nfun, ω);
                 band = (omega_of_lambda(λband[2]), omega_of_lambda(λband[1])), kw...)

# ------------------------------------------------------------------------- nonlinear models
"Kerr / GNLSE nonlinearity. hRw = dt·FFT of the sampled Raman response (device) or nothing."
struct KerrModel{V, W}
    γ::Float64; s::Float64; fR::Float64
    hRw::V
    Ωd::W                 # device copy of Ω (for ∂_T)
end
"Blow–Wood Raman response sampled on the grid (t ≥ 0 causal, no wrap)."
function raman_blow_wood(g::TimeGrid; τ1 = 0.0122, τ2 = 0.032)
    t = (0:g.N-1) .* g.dt
    h = @. (τ1^2 + τ2^2) / (τ1 * τ2^2) * exp(-t / τ2) * sin(t / τ1)
    h[g.N÷2+1:end] .= 0
    g.dt > τ1 / 4 && @warn "raman_blow_wood: dt = $(g.dt) > τ1/4 = $(τ1 / 4); the Raman response is under-resolved" maxlog = 1
    hw = fft(complex.(h)) .* g.dt
    hw ./ real(hw[1])                     # normalise ∫h dt = 1 on the grid (h̃(0) = 1)
end
function KerrModel(g::TimeGrid, γ; s = 0.0, raman = false, fR = 0.18, τ1 = 0.0122, τ2 = 0.032,
                   dev = identity, ctype = ComplexF64)
    hRw = raman ? dev(ctype.(raman_blow_wood(g; τ1 = τ1, τ2 = τ2))) : nothing
    KerrModel(Float64(γ), Float64(s), raman ? Float64(fR) : 0.0, hRw, dev(real(ctype).(g.Ω)))
end
simple(m::KerrModel) = m.s == 0 && m.fR == 0

"χ2 SHG coupling. qpm ∈ (:none, :domains, :averaged); Λ QPM period (same length unit as z)."
struct SHGModel
    Γ::Float64; qpm::Symbol; Λ::Float64
end
qpm_sign(m::SHGModel, z) = m.qpm === :domains ? (iseven(floor(Int, 2z / m.Λ)) ? 1.0 : -1.0) :
                           m.qpm === :averaged ? 2 / π : 1.0

# ------------------------------------------------------------------------- problem / workspace
mutable struct SplitStep{TA, TR, PF, PI, M}
    A::TA; D::TA; Eh::TA                    # state, linear operator, exp(D dz/2)
    AI::TA; k1::TA; k2::TA; k3::TA; k4::TA; w::TA
    r::TR                                   # real scratch (N×1)
    pf::PF; pb::PI                          # in-place forward/inverse FFT along dim 1
    pf1::Any; pb1::Any                      # plans for N×1 scratch (Raman / steepening)
    model::M
    dz::Float64; z::Float64; dt::Float64
    scheme::Symbol
end
"""
    SplitStep(A0, D, model, dz; dt, dev=identity, scheme=:rk4ip, ctype=ComplexF64)
A0, D: N-vectors (NLSE) or N×m matrices (coupled); copied to the device with `dev`.
"""
function SplitStep(A0, D, model, dz; dt, dev = identity, scheme = :rk4ip, ctype = ComplexF64)
    mat(x) = ndims(x) == 1 ? reshape(x, :, 1) : x
    A = dev(ctype.(mat(A0))); Dd = dev(ctype.(mat(D)))
    Eh = exp.(Dd .* real(ctype)(dz / 2))
    z0() = (x = similar(A); fill!(x, 0); x)
    w = z0()
    r = similar(A, real(ctype), size(A, 1), 1)
    pf = plan_fft!(w, 1); pb = plan_ifft!(w, 1)
    w1 = similar(A, size(A, 1), 1)
    SplitStep(A, Dd, Eh, z0(), z0(), z0(), z0(), z0(), w, r, pf, pb, plan_fft!(w1, 1), plan_ifft!(w1, 1),
              model, Float64(dz), 0.0, Float64(dt), scheme)
end
"change step (recomputes exp(D dz/2))"
set_dz!(p::SplitStep, dz) = (p.dz = dz; p.Eh .= exp.(p.D .* real(eltype(p.D))(dz / 2)); p)

@inline function linhalf!(p::SplitStep, X)
    p.pf * X; X .*= p.Eh; p.pb * X; X
end

# nonlinear right-hand side N(X) -> out
function nl!(out, X, m::KerrModel, p::SplitStep, z)
    R = real(eltype(X)); γ = R(m.γ); fR = R(m.fR); s = R(m.s)     # keep Float32 runs in Float32
    if simple(m)
        @. out = im * γ * abs2(X) * X
        return out
    end
    P = p.r; P .= abs2.(view(X, :, 1))
    if m.fR > 0
        c = out                                   # use out as complex scratch (Kerr model: m = 1)
        c .= P; p.pf1 * c; c .*= m.hRw; p.pb1 * c
        P .= (1 - fR) .* P .+ fR .* real.(c)
    end
    out .= X .* P                                  # U
    if m.s != 0
        p.w .= out; p.pf * p.w; p.w .*= (-im) .* m.Ωd; p.pb * p.w    # ∂_T U
        @. out = im * γ * (out + im * s * p.w)
    else
        out .*= im * γ
    end
    out
end
function nl!(out, X, m::SHGModel, p::SplitStep, z)
    g = real(eltype(X))(m.Γ * qpm_sign(m, z))
    a1 = view(X, :, 1); a2 = view(X, :, 2)
    view(out, :, 1) .= (im * g) .* a2 .* conj.(a1)
    view(out, :, 2) .= (im * g) .* a1 .^ 2
    out
end

# classical RK4 for the nonlinear substep over h (coefficients frozen at zm)
function nl_rk4!(p::SplitStep, h, zm)
    h = real(eltype(p.A))(h)
    A, k1, k2, k3, k4, Y = p.A, p.k1, p.k2, p.k3, p.k4, p.AI
    nl!(k1, A, p.model, p, zm)
    Y .= A .+ (h / 2) .* k1; nl!(k2, Y, p.model, p, zm)
    Y .= A .+ (h / 2) .* k2; nl!(k3, Y, p.model, p, zm)
    Y .= A .+ h .* k3;       nl!(k4, Y, p.model, p, zm)
    A .+= (h / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
end
nl_step!(p::SplitStep, h, zm) = nl_rk4!(p, h, zm)
function nl_step!(p::SplitStep{<:Any, <:Any, <:Any, <:Any, <:KerrModel}, h, zm)
    simple(p.model) || return nl_rk4!(p, h, zm)
    γh = real(eltype(p.A))(p.model.γ * h)
    p.A .*= cis.(γh .* abs2.(p.A))            # exact SPM rotation
end

"one step of the chosen scheme"
function nlse_step!(p::SplitStep)
    zm = p.z + p.dz / 2; h = real(eltype(p.A))(p.dz)
    if p.scheme === :ssfm
        linhalf!(p, p.A); nl_step!(p, h, zm); linhalf!(p, p.A)
    else      # RK4IP
        A, AI, k1, k2, k3, k4 = p.A, p.AI, p.k1, p.k2, p.k3, p.k4
        AI .= A; linhalf!(p, AI)
        nl!(k1, A, p.model, p, zm); k1 .*= h; linhalf!(p, k1)
        A .= AI .+ k1 ./ 2; nl!(k2, A, p.model, p, zm); k2 .*= h
        A .= AI .+ k2 ./ 2; nl!(k3, A, p.model, p, zm); k3 .*= h
        A .= AI .+ k3; linhalf!(p, A); nl!(k4, A, p.model, p, zm); k4 .*= h
        A .= AI .+ k1 ./ 6 .+ k2 ./ 3 .+ k3 ./ 3; linhalf!(p, A); A .+= k4 ./ 6
    end
    p.z += p.dz
    p
end

"""
    propagate!(p, L; nsave=0) -> (zs, snapshots)
Advance by L with round(L/dz) steps (dz adjusted to divide L; for resolved QPM domains dz is
instead adjusted to divide Λ/2 and the propagated length is the nearest multiple of dz). nsave > 0 stores host copies
of A at nsave+1 equally spaced z (including start).
"""
function propagate!(p::SplitStep, L; nsave = 0)
    if p.model isa SHGModel && p.model.qpm === :domains
        # resolved domains: dz must divide Λ/2 so that no step straddles a domain wall
        half = p.model.Λ / 2; m = max(1, round(Int, half / p.dz)); dz = half / m
        abs(dz - p.dz) > 1e-12 * dz && set_dz!(p, dz)
        abs(rem(p.z, dz, RoundNearest)) > 1e-9 * dz && error("propagate!: z = $(p.z) is not on the QPM step lattice dz = $dz")
        n = max(1, round(Int, L / dz))
        abs(n * dz - L) > 1e-9 * L && @warn "propagate!: L = $L is not a multiple of dz = Λ/2m; propagating $(n * dz)" maxlog = 1
    else
        n = max(1, round(Int, L / p.dz)); abs(L / n - p.dz) > 1e-12 * p.dz && set_dz!(p, L / n)
    end
    zs = Float64[]; snaps = Matrix{ComplexF64}[]
    save() = (push!(zs, p.z); push!(snaps, Array(p.A)))
    nsave > 0 && save()
    every = nsave > 0 ? max(1, n ÷ nsave) : typemax(Int)
    for i in 1:n
        nlse_step!(p)
        nsave > 0 && i % every == 0 && save()
    end
    zs, snaps
end
"∫|A_j|² dT per field (host vector)"
energies(p::SplitStep) = vec(Array(sum(abs2, p.A; dims = 1))) .* p.dt
field(p::SplitStep, j = 1) = Array(view(p.A, :, j))

"power spectrum on increasing Ω: (Ω, |Ã|²) ; A on grid g (host)"
function spectrum(A::AbstractVector, g::TimeGrid)
    S = abs2.(fft(A)); o = sortperm(g.Ω)
    g.Ω[o], S[o]
end

# ------------------------------------------------------------------------- SHG helpers (physical units)
"Γ [W^-1/2] for intensity-normalised fields (|a|² = I in W/m²); d_eff in m/V"
shg_gamma(λ1um, n1, n2, d_eff) = 2 * (2π * C_SI / (λ1um * 1e-6)) * d_eff / (n1 * C_SI * sqrt(2 * n2 * EPS0_SI * C_SI))
"Δk = k(2ω) - 2k(ω) [1/m] and coherence length Lc = π/|Δk| [m]"
function shg_mismatch(nfun, λ1um)
    Δk = 2π * nfun(λ1um / 2) / (λ1um / 2 * 1e-6) - 2 * 2π * nfun(λ1um) / (λ1um * 1e-6)
    Δk, π / abs(Δk)
end
"""
    shg_setup(nfun, λ1um, g; d_eff, qpm=:none, Λ=Inf, phase_matched=false, λband)
-> (D::N×2, model::SHGModel, info).  T in ps, z in m. phase_matched=true removes the mismatch
(hypothetical perfect birefringent/Δk=0 matching, keeping GVM/GVD).
"""
function shg_setup(nfun, λ1um, g::TimeGrid; d_eff, qpm = :none, Λ = Inf, phase_matched = false,
                   λband = (0.35, 5.0))
    ω0 = omega_of_lambda(λ1um)
    kf = ω -> wavenumber(nfun, ω)
    k1d = kderivs(kf, ω0; order = 1)[2]
    band = (omega_of_lambda(λband[2]), omega_of_lambda(λband[1]))
    D1 = dispersion_k(g.Ω, ω0, kf; k1ref = k1d, band = band)
    Δk, Lc = shg_mismatch(nfun, λ1um)
    KG = qpm === :averaged ? 2π / Λ : 0.0
    kref2 = 2kf(ω0) + KG + (phase_matched ? Δk : 0.0)
    D2 = dispersion_k(g.Ω, 2ω0, kf; kref = kref2, k1ref = k1d, band = band)
    n1 = nfun(λ1um); n2 = nfun(λ1um / 2)
    Γ = shg_gamma(λ1um, n1, n2, d_eff)
    hcat(D1, D2), SHGModel(Γ, qpm, Λ), (; Δk, Lc, n1, n2, Γ, ω0,
        gvm = kderivs(kf, 2ω0; order = 1)[2] - k1d)
end
