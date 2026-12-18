# Force-free (learned flow-map) integrator, after FlashMD: Spies, Corradini, Chong, Bigi, Ceriotti,
# arXiv:2612.20905 (Dec 2026).  Add-on file (not part of the MetaFD module): scripts do
#     include(joinpath(@__DIR__, "..", "src", "forcefree.jl")); using .ForceFree
#
# METHOD (as in the paper)
#   A network f_θ maps a phase-space point x(t) = (q, p) to x(t+τ) for a stride τ many times the
#   stable step of a classical integrator, with no force evaluation inside the stride. It outputs
#   increments Δq, Δp in mass-scaled coordinates (q = √m x, p = p_x/√m). Loss = MAE on Δq, Δp, each
#   normalised by a per-species (here: per-dimension or per-group) RMS of the targets. Training pairs
#   (x(t), x(t+τ)) come from a fine-step reference integrator, sampled at fixed intervals along NVE
#   trajectories and augmented with time-reversed copies  (R y, R x),  R(q,p) = (q,-p). One model per
#   stride. Nothing is enforced: the map is neither symplectic nor energy conserving. Thermostats and
#   bias forces act outside the map through the symmetric splitting
#         e^{τ/2 L_O} e^{τ/2 L_V} [f_θ] e^{τ/2 L_V} e^{τ/2 L_O}
#   with L_O an Ornstein–Uhlenbeck (Langevin) or GLE step on (p, s):
#         d(p,s) = -A_p (p,s) dt + B_p dW,   B_p B_pᵀ = k_B T (A_p + A_pᵀ)
#   (propagated exactly: T = exp(-A_p dt), S Sᵀ = k_B T (I - T Tᵀ)), and L_V a kick by a bias force.
#
# WHAT IS HERE
#   1. Reference integrators: Verlet compositions (Yoshida 4/6/8) for separable H = |p|²/2 + V(q) in
#      mass-scaled coordinates; OrdinaryDiffEq (Vern9 by default) for anything else.
#   2. Pair sampling with time-reversal augmentation (generic: any `advance!` and any involution R).
#   3. Flow-map models (Flux): (a) residual MLP (paper style) or a periodic 1D CNN (field problems);
#      (b) G-SympNet (Jin et al., Neural Netw. 132, 166 (2020)): composition of gradient shears
#      p += ∇_q V_θ(q), q += ∇_p T_θ(p), symplectic by construction; (c) PairGNN: a minimal
#      E(3)-equivariant message-passing network on pair distances for periodic particle systems
#      (stand-in for PET; outputs per-atom Δq, Δp as sums of r̂_ij and p_j with invariant weights).
#   4. Generic trainer: Adam + gradient clipping, 1% warm-up + cosine decay, best-validation model.
#   5. Rollout with optional Langevin/GLE thermostat and bias force using the splitting above.
#   6. Diagnostics: energy drift, per-group kinetic temperature, Hermite-interpolated Poincaré
#      sections, Benettin Lyapunov exponents of maps, histogram distances, LJ RDF / MSD.
module ForceFree

using LinearAlgebra, Random, Statistics, Printf
using Flux
using Flux: NNlib
import OrdinaryDiffEq

export YOSHIDA4_W, YOSHIDA6_W, YOSHIDA8_W, VERLET_W, SepIntegrator, ODEIntegrator, advance!, reset!,
       sample_pairs, FlowMap, mlp_flowmap, symp_flowmap, cnn_flowmap, delta, predict, step_map, fit!,
       train_flowmap, onestep_error, Langevin, GLE, NoThermostat, peaked_gle, rollout, kinetic_T,
       energy_series, drift_stats, hermite_section, lyapunov_map, hist2d, hist_l1, horizon,
       to64, nparams

# ============================================================================ 1. reference integrators
"Yoshida (1990) symmetric composition weights for a 2nd-order symmetric base step."
const VERLET_W = [1.0]
const YOSHIDA4_W = let w1 = 1 / (2 - 2^(1 / 3)); [w1, 1 - 2w1, w1] end
const YOSHIDA6_W = let w = [0.784513610477560, 0.235573213359357, -1.17767998417887]   # solution A (w3,w2,w1)
    w0 = 1 - 2sum(w); [w; w0; reverse(w)]
end
const YOSHIDA8_W = let w = [0.914844246229740, 0.253693336566229, -1.44485223686048, -0.158240635368243,
                            1.93813913762276, -1.96061023297549, 0.102799849391985]          # solution D (w7..w1)
    w0 = 1 - 2sum(w); [w; w0; reverse(w)]
end

"""
    SepIntegrator(force!, n, h; ws=YOSHIDA8_W)
Composition of velocity-Verlet (KDK) steps for H = |p|²/2 + V(q) in mass-scaled coordinates
(q̇ = p, ṗ = F(q)); `force!(f, q)` writes F(q). State x = [q; p] (length 2n). `nforce` counts
force evaluations (cost accounting).
"""
mutable struct SepIntegrator{F}
    force!::F; n::Int; h::Float64; ws::Vector{Float64}; f::Vector{Float64}; nforce::Int; t::Float64
end
SepIntegrator(force!, n, h; ws = YOSHIDA8_W) = SepIntegrator(force!, n, Float64(h), collect(Float64, ws), zeros(n), 0, 0.0)
reset!(I::SepIntegrator) = (I.t = 0.0; I)
function advance!(I::SepIntegrator, x::AbstractVector, Δt)
    Δt == 0 && return x
    n = I.n; q = view(x, 1:n); p = view(x, n+1:2n); f = I.f
    m = max(1, round(Int, abs(Δt) / I.h)); h = Δt / m
    I.force!(f, q); I.nforce += 1
    for _ in 1:m, w in I.ws
        a = w * h
        @. p += (a / 2) * f
        @. q += a * p
        I.force!(f, q); I.nforce += 1
        @. p += (a / 2) * f
    end
    I.t += Δt
    x
end

"""
    ODEIntegrator(rhs!, n; p=nothing, alg=Vern9(), reltol=1e-13, abstol=1e-13)
General (possibly non-autonomous) ODE ẋ = rhs!(dx, x, p, t); `t` is carried between calls.
"""
mutable struct ODEIntegrator{F, P, A}
    rhs!::F; n::Int; p::P; alg::A; reltol::Float64; abstol::Float64; t::Float64; nrhs::Int
end
ODEIntegrator(rhs!, n; p = nothing, alg = OrdinaryDiffEq.Vern9(), reltol = 1e-13, abstol = 1e-13) =
    ODEIntegrator(rhs!, n, p, alg, reltol, abstol, 0.0, 0)
reset!(I::ODEIntegrator) = (I.t = 0.0; I)
function advance!(I::ODEIntegrator, x::AbstractVector, Δt)
    Δt == 0 && return x
    prob = OrdinaryDiffEq.ODEProblem(I.rhs!, Vector{Float64}(x), (I.t, I.t + Δt), I.p)
    sol = OrdinaryDiffEq.solve(prob, I.alg; reltol = I.reltol, abstol = I.abstol, save_everystep = false,
                               save_start = false, maxiters = 10^8)
    x .= sol.u[end]; I.t += Δt; I.nrhs += sol.stats.nf
    x
end

# ============================================================================ 2. training pairs
"""
    sample_pairs(integ, x0s, strides; interval, norigins, burn=0, reverse=nothing, accept=x->true)
For each initial state in `x0s`: integrate `burn`, then take `norigins` time origins spaced by
`interval`; for each stride τ record (x(t), x(t+τ)). With `reverse` = R (an involution with
Φ_τ ∘ R ∘ Φ_τ = R, e.g. (q,p)->(q,-p)) the time-reversed copy (R x(t+τ), R x(t)) is added.
Returns Dict(τ => (X, Y)) with d×M matrices. States failing `accept` stop that trajectory.
"""
function sample_pairs(integ, x0s, strides; interval, norigins, burn = 0.0, reverse = nothing, accept = x -> true)
    τs = sort(collect(Float64, strides))
    out = Dict(τ => (Vector{Vector{Float64}}(), Vector{Vector{Float64}}()) for τ in τs)
    for x0 in x0s
        reset!(integ)
        x = copy(Vector{Float64}(x0)); advance!(integ, x, burn)
        for _ in 1:norigins
            accept(x) || break
            y = copy(x); t = 0.0; tsave = integ.t; ok = true
            ys = Vector{Vector{Float64}}()
            for τ in τs
                advance!(integ, y, τ - t); t = τ
                accept(y) || (ok = false; break)
                push!(ys, copy(y))
            end
            ok || break
            for (τ, yy) in zip(τs, ys)
                push!(out[τ][1], copy(x)); push!(out[τ][2], yy)
                if reverse !== nothing
                    push!(out[τ][1], reverse(yy)); push!(out[τ][2], reverse(x))
                end
            end
            if interval >= τs[end]
                advance!(integ, y, interval - τs[end]); x = y
            else
                integ.t = tsave; advance!(integ, x, interval)
            end
        end
    end
    Dict(τ => (reduce(hcat, v[1]), reduce(hcat, v[2])) for (τ, v) in out if !isempty(v[1]))
end

# ============================================================================ 3. flow-map models
"""
    FlowMap(net, μ, σ, sΔ, kind, τ)
x ↦ x + Δ(x).  kind = :res  (residual net):  Δ = sΔ ⊙ net((x-μ)/σ)
               kind = :symp (symplectic net): x̂ = (x-μ)/σ (σ one global scale, so conjugation keeps
                                              symplecticity),  Δ = σ (net(x̂) - x̂)
sΔ is the per-dimension (or per-group) RMS of the training increments; the MAE loss is computed on
Δ/sΔ, as in the paper.
"""
struct FlowMap{M, V}
    net::M; μ::V; σ::V; sΔ::V; kind::Symbol; τ::Float64
end
Flux.@layer FlowMap trainable = (net,)
function delta(fm::FlowMap, X)
    Xh = (X .- fm.μ) ./ fm.σ
    fm.kind === :symp ? fm.σ .* (fm.net(Xh) .- Xh) : fm.sΔ .* fm.net(Xh)
end
"x(t+τ) for a state vector or a d×B matrix; the increment is added in the state's precision."
function predict(fm::FlowMap, x::AbstractVecOrMat)
    T = eltype(fm.μ)
    X = ndims(x) == 1 ? reshape(T.(x), :, 1) : T.(x)
    Δ = delta(fm, X)
    y = x .+ (ndims(x) == 1 ? vec(Δ) : Δ)
    y
end
step_map(fm::FlowMap) = x -> predict(fm, x)
nparams(m) = sum(length, Flux.trainables(m))
"Float64 copy of a model (for Lyapunov exponents / long rollouts of small maps)."
to64(fm) = Flux.f64(fm)

function group_stats(A::AbstractMatrix, groups; center = true)
    d = size(A, 1); g = groups === nothing ? collect(1:d) : groups
    μ = zeros(d); s = zeros(d)
    for k in unique(g)
        idx = findall(==(k), g)
        m = center ? mean(view(A, idx, :)) : 0.0
        r = sqrt(mean(abs2, view(A, idx, :) .- m))
        μ[idx] .= m; s[idx] .= max(r, 1e-12)
    end
    μ, s
end
"RMS of increments per group (uncentered: the paper normalises by RMS of the targets)."
rms_groups(D, groups) = group_stats(D, groups; center = false)[2]

"""
    mlp_flowmap(X, Y, τ; width=128, depth=4, act=swish, groups=nothing, center=true)
Residual MLP (paper style). `groups` (vector over dims) shares normalisation statistics.
"""
function mlp_flowmap(X, Y, τ; width = 128, depth = 4, act = swish, groups = nothing, center = true, T = Float32)
    d = size(X, 1)
    μ, σ = group_stats(X, groups; center = center)
    sΔ = rms_groups(Y .- X, groups)
    layers = Any[Dense(d => width, act)]
    for _ in 2:depth; push!(layers, Dense(width => width, act)); end
    push!(layers, Dense(width => d; init = (a...) -> 1f-3 .* Flux.glorot_uniform(a...)))
    FlowMap(Chain(layers...), T.(μ), T.(σ), T.(sΔ), :res, Float64(τ)) |> (T == Float64 ? Flux.f64 : identity)
end

# ---- G-SympNet modules
"Gradient shear: up=true: p += Kᵀ(a ⊙ tanh(Kq + b)) (= ∇_q Σ a log cosh); up=false: q += same in p."
struct GradMod{M, V}
    K::M; a::V; b::V; up::Bool
end
Flux.@layer GradMod trainable = (K, a, b)
GradMod(n::Int, w::Int, up::Bool) = GradMod(0.5f0 .* randn(Float32, w, n) ./ sqrt(Float32(n)), 1f-2 .* randn(Float32, w),
                                            randn(Float32, w), up)
function (g::GradMod)(x)
    n = size(x, 1) ÷ 2
    q = x[1:n, :]; p = x[n+1:end, :]
    if g.up
        vcat(q, p .+ g.K' * (g.a .* tanh.(g.K * q .+ g.b)))
    else
        vcat(q .+ g.K' * (g.a .* tanh.(g.K * p .+ g.b)), p)
    end
end
"Linear symplectic shear: p += S_sym q (up) or q += S_sym p, S_sym = (S + Sᵀ)/2."
struct LinMod{M}
    S::M; up::Bool
end
Flux.@layer LinMod trainable = (S,)
LinMod(n::Int, up::Bool) = LinMod(1f-2 .* randn(Float32, n, n), up)
function (l::LinMod)(x)
    n = size(x, 1) ÷ 2
    q = x[1:n, :]; p = x[n+1:end, :]; S = (l.S .+ l.S') ./ 2
    l.up ? vcat(q, p .+ S * q) : vcat(q .+ S * p, p)
end

"""
    symp_flowmap(X, Y, τ; n, width=64, nlayers=8)
G-SympNet (alternating up/low gradient shears, with linear shears in front): every layer is an exact
symplectic shear of (q, p) = (x[1:n], x[n+1:2n]) so the composed map is symplectic to round-off.
Normalisation: centering by μ and ONE global scale σ (per-dimension scaling would break symplecticity).
"""
function symp_flowmap(X, Y, τ; n, width = 64, nlayers = 8, T = Float32)
    d = size(X, 1); @assert d == 2n
    μ = vec(mean(X; dims = 2)); σ = sqrt(mean(abs2, X .- μ))
    sΔ = rms_groups(Y .- X, nothing)
    mods = Any[LinMod(n, false), LinMod(n, true)]
    for k in 1:nlayers; push!(mods, GradMod(n, width, isodd(k))); end
    FlowMap(Chain(mods...), T.(μ), fill(T(σ), d), T.(sΔ), :symp, Float64(τ))
end

# ---- periodic 1D CNN for field problems (NLSE): x = [Re A; Im A] (2N), translation equivariant.
# Each layer is a circular convolution written as a GEMM on a shift-stacked tensor (no cuDNN needed).
struct PeriodicCNN{L}
    layers::L; N::Int; k::Int
end
Flux.@layer PeriodicCNN trainable = (layers,)
"h: C×N×B -> (kC)×(N·B) with circular shifts -r..r along N"
function shiftstack(h, k)
    C, N, B = size(h); r = k ÷ 2
    parts = map(s -> circshift(h, (0, -s, 0)), Tuple(-r:r))      # parts[j][:, n, :] = h[:, n + s_j, :]
    reshape(vcat(parts...), k * C, N * B)
end
function (c::PeriodicCNN)(x)          # x: 2N × B (normalised)
    N = c.N; B = size(x, 2)
    re = x[1:N, :]; im_ = x[N+1:2N, :]
    h = permutedims(cat(re, im_, re .^ 2 .+ im_ .^ 2; dims = 3), (3, 1, 2))     # 3×N×B
    h = reshape(c.layers[1](shiftstack(h, c.k)), :, N, B)
    for j in 2:length(c.layers)-1
        h = h .+ reshape(c.layers[j](shiftstack(h, c.k)), :, N, B)
    end
    o = reshape(c.layers[end](shiftstack(h, c.k)), 2, N, B)
    vcat(o[1, :, :], o[2, :, :])
end
"""
    cnn_flowmap(X, Y, τ; N, channels=32, depth=6, k=5)
Residual periodic CNN on [Re A; Im A]. Normalisation is global (one scale for the whole field) so the
model stays translation equivariant.
"""
function cnn_flowmap(X, Y, τ; N, channels = 32, depth = 6, k = 5)
    d = size(X, 1); g = ones(Int, d)
    μ, σ = group_stats(X, g; center = false)
    sΔ = rms_groups(Y .- X, g)
    layers = Any[Dense(3k => channels, swish)]
    for _ in 1:depth-2; push!(layers, Dense(k * channels => channels, swish)); end
    push!(layers, Dense(k * channels => 2; init = (a...) -> 1f-3 .* Flux.glorot_uniform(a...)))
    FlowMap(PeriodicCNN(Tuple(layers), N, k), Float32.(μ), Float32.(σ), Float32.(sΔ), :res, Float64(τ))
end

# ============================================================================ 4. training
"""
    fit!(model, lossf, ntrain, getbatch, valbatches; steps, batch, lr=1e-3, warmup=0.01, clip=1.0,
         eval_every=steps÷20, log=stdout, rng)
Generic loop: Adam + ClipNorm, linear warm-up then cosine decay, keep the best-validation model
(returned on the CPU, as a deep copy). `getbatch(idx)` builds a device batch for training indices,
`lossf(model, batch)` returns a scalar.
"""
function fit!(model, lossf, ntrain, getbatch, valbatches; steps, batch, lr = 1e-3, warmup = 0.01, clip = 1.0,
              eval_every = max(1, steps ÷ 20), log = stdout, rng = Random.default_rng(), tocpu = Flux.cpu, maxtime = Inf)
    opt = Flux.setup(OptimiserChain(ClipNorm(clip), Adam(lr)), model)
    nw = max(1, round(Int, warmup * steps))
    best = Inf; bestm = deepcopy(tocpu(model)); perm = randperm(rng, ntrain); pos = 1
    valloss() = mean(lossf(model, b) for b in valbatches)
    hist = Tuple{Int, Float64, Float64}[]; tr = 0.0; ntr = 0
    t0 = time()
    for it in 1:steps
        # schedule progress = max(step fraction, wall-clock fraction of `maxtime`), so a time budget still ends decayed
        frac = max((it - nw) / max(1, steps - nw), (time() - t0) / maxtime)
        η = it <= nw ? lr * it / nw : lr * 0.5 * (1 + cos(π * min(1.0, frac)))
        Flux.adjust!(opt, η)
        if pos + batch - 1 > ntrain; perm = randperm(rng, ntrain); pos = 1; end
        b = getbatch(perm[pos:min(ntrain, pos + batch - 1)]); pos += batch
        l, gs = Flux.withgradient(m -> lossf(m, b), model)
        Flux.update!(opt, model, gs[1])
        tr += l; ntr += 1
        if it % eval_every == 0 || it == steps
            v = valloss(); push!(hist, (it, tr / ntr, v))
            if v < best; best = v; bestm = deepcopy(tocpu(model)); end
            log === nothing || (println(log, @sprintf("    step %6d  train %.4e  val %.4e  lr %.2e  (%.0fs)",
                                                      it, tr / ntr, v, η, time() - t0)); flush(log))
            tr = 0.0; ntr = 0
        end
        if time() - t0 > maxtime
            v = valloss(); push!(hist, (it, NaN, v))
            if v < best; best = v; bestm = deepcopy(tocpu(model)); end
            log === nothing || println(log, @sprintf("    time budget %.0fs reached at step %d (val %.4e)", maxtime, it, v))
            break
        end
    end
    bestm, best, hist
end

"""
    train_flowmap(fm, X, Y; steps, batch=256, lr=1e-3, valfrac=0.05, dev=identity, aug=nothing, rng, log)
Train a FlowMap on pairs (columns of X → Y). MAE on Δ/sΔ. `aug(rng, X, Y) -> (X, Y)` optionally
augments each batch (e.g. random global phase for U(1)-symmetric fields). Returns (model, val, hist).
"""
function train_flowmap(fm::FlowMap, X, Y; steps = 5000, batch = 256, lr = 1e-3, valfrac = 0.05, dev = identity,
                       aug = nothing, rng = Random.default_rng(), log = stdout, eval_every = max(1, steps ÷ 20), maxtime = Inf)
    M = size(X, 2); perm = randperm(rng, M); nv = max(1, round(Int, valfrac * M))
    iv = perm[1:nv]; it = perm[nv+1:end]
    T = eltype(fm.μ)
    Xt = T.(X[:, it]); Dt = T.((Y[:, it] .- X[:, it]) ./ Float64.(fm.sΔ))
    Xv = T.(X[:, iv]); Dv = T.((Y[:, iv] .- X[:, iv]) ./ Float64.(fm.sΔ))
    model = dev(fm)
    lossf(m, b) = mean(abs, delta(m, b[1]) ./ m.sΔ .- b[2])
    function getbatch(idx)
        x = Xt[:, idx]; d = Dt[:, idx]
        if aug !== nothing
            y = x .+ d .* fm.sΔ; x, y = aug(rng, x, y); d = (y .- x) ./ fm.sΔ
        end
        (dev(x), dev(d))
    end
    vb = [(dev(Xv[:, r]), dev(Dv[:, r])) for r in Iterators.partition(1:nv, 4096)]
    fit!(model, lossf, length(it), getbatch, vb; steps = steps, batch = batch, lr = lr, log = log, rng = rng,
         eval_every = eval_every, maxtime = maxtime)
end

"One-step relative errors on held-out pairs: (MAE(Δ)/MAE-scale, rel. L2 of x(t+τ) error)."
function onestep_error(map1, X, Y)
    P = reduce(hcat, [map1(X[:, j]) for j in 1:size(X, 2)])
    e = P .- Y; d = Y .- X
    (rel_inc = norm(e) / norm(d), rel_state = norm(e) / norm(Y), mae_n = mean(abs.(e)) / mean(abs.(d)))
end

# ============================================================================ 5. thermostats + rollout
abstract type AbstractThermostat end
struct NoThermostat <: AbstractThermostat end
"White Langevin (OU) on mass-scaled momenta: p ← c p + √(kT(1-c²)) ξ, c = e^{-γ dt}."
struct Langevin <: AbstractThermostat
    γ::Float64; kT::Float64
end
"""
    GLE(A, kT)
Generalised Langevin equation on (p, s) with drift matrix A ((m+1)×(m+1), first row/col = p) and
fluctuation-dissipation B Bᵀ = kT (A + Aᵀ), i.e. canonical stationary covariance kT·I. Applied
independently to every degree of freedom with its own auxiliary momenta s (m per dof).
"""
struct GLE <: AbstractThermostat
    A::Matrix{Float64}; kT::Float64
end
"""
    peaked_gle(kT; γ0, peaks=[(ω, γ, a)])
GLE with a white part γ0 and damped-oscillator memory K(t) = 2γ0δ(t) + Σ a² e^{-γt} cos ωt, i.e.
friction concentrated around each ω (two auxiliary momenta per peak). Not a fitted GLE4MD matrix:
a minimal, provably valid (A + Aᵀ ⪰ 0) colored-noise thermostat.
"""
function peaked_gle(kT; γ0 = 0.0, peaks = [(1.0, 0.5, 0.5)])
    m = 2length(peaks); A = zeros(m + 1, m + 1); A[1, 1] = γ0
    for (k, (ω, γ, a)) in enumerate(peaks)
        i = 2k; j = 2k + 1
        A[1, i] = a; A[i, 1] = -a
        A[i, i] = γ; A[j, j] = γ; A[i, j] = ω; A[j, i] = -ω
    end
    GLE(A, kT)
end

mutable struct OUState
    T::Matrix{Float64}; S::Matrix{Float64}; s::Matrix{Float64}   # s: m × ndof aux momenta
end
function prepare(th::Langevin, dt, ndof, rng)
    c = exp(-th.γ * dt); OUState(fill(c, 1, 1), fill(sqrt(th.kT * (1 - c^2)), 1, 1), zeros(0, ndof))
end
function prepare(th::GLE, dt, ndof, rng)
    T = exp(-th.A * dt); C = th.kT .* (I - T * T')
    C = (C + C') / 2; S = cholesky(Symmetric(C + 1e-14 * th.kT * I)).L
    m = size(th.A, 1) - 1
    s = sqrt(th.kT) .* randn(rng, m, ndof)           # start aux momenta at equilibrium
    OUState(T, Matrix(S), s)
end
prepare(::NoThermostat, dt, ndof, rng) = nothing
ou!(::Nothing, p, rng) = p
function ou!(st::OUState, p, rng)
    if size(st.T, 1) == 1
        c = st.T[1, 1]; σ = st.S[1, 1]
        @inbounds for i in eachindex(p); p[i] = c * p[i] + σ * randn(rng); end
    else
        Z = vcat(reshape(p, 1, :), st.s)
        Z = st.T * Z .+ st.S * randn(rng, size(Z)...)
        p .= vec(Z[1, :]); st.s .= Z[2:end, :]
    end
    p
end

"""
    rollout(step, x0, nsteps; τ, ndof=length(x0)÷2, thermostat=NoThermostat(), bias=nothing,
            every=1, rng, callback=nothing)
Iterate x ← O(τ/2) V(τ/2) step V(τ/2) O(τ/2) (x = [q; p], p = last ndof entries).
`step` is any x -> x(t+τ) (learned map or classical integrator). `bias(q)` is an extra force on
mass-scaled p. Returns the d × (nsteps÷every + 1) matrix of saved states.
"""
function rollout(step, x0, nsteps; τ, ndof = length(x0) ÷ 2, thermostat = NoThermostat(), bias = nothing,
                 every = 1, rng = Random.default_rng(), callback = nothing, maxabs = Inf)
    x = Vector{Float64}(x0); d = length(x)
    st = prepare(thermostat, τ / 2, ndof, rng)
    out = Matrix{Float64}(undef, d, nsteps ÷ every + 1); out[:, 1] = x; k = 1
    for it in 1:nsteps
        p = view(x, d-ndof+1:d); q = view(x, 1:d-ndof)
        ou!(st, p, rng)
        bias === nothing || (p .+= (τ / 2) .* bias(q))
        x = Vector{Float64}(step(x))
        p = view(x, d-ndof+1:d); q = view(x, 1:d-ndof)
        bias === nothing || (p .+= (τ / 2) .* bias(q))
        ou!(st, p, rng)
        if !all(isfinite, x) || maximum(abs, x) > maxabs
            return out[:, 1:k]                       # blow-up: truncate
        end
        callback === nothing || callback(it, x)
        if it % every == 0; k += 1; out[:, k] = x; end
    end
    out
end

# ============================================================================ 6. diagnostics
"Kinetic temperature per group of momentum dofs (mass-scaled p, k_B = 1): T_g = ⟨p²⟩ over the group."
kinetic_T(p::AbstractVecOrMat, groups) = [mean(abs2, selectdim(p, 1, findall(==(g), groups))) for g in sort(unique(groups))]
energy_series(H, traj) = [H(view(traj, :, j)) for j in 1:size(traj, 2)]
"(max |H-H0|, linear drift slope per unit time, rms fluctuation) for a series sampled every dt."
function drift_stats(E, dt)
    t = (0:length(E)-1) .* dt; E0 = E[1]
    sl = length(E) > 2 ? cov(t, E) / var(t) : 0.0
    (maxdev = maximum(abs, E .- E0), slope = sl, rms = std(E))
end

"""
    hermite_section(traj, dt; i=1, j=2, pi=3, pj=4)
Poincaré section q_i = 0, ṗ... with q̇_i = p_i > 0 for a trajectory sampled every dt (columns x=[q;p],
q̇ = p). Crossing times from cubic Hermite interpolation of q_i using p_i as its derivative (no force
evaluation); q_j by Hermite, p_j linear. Returns 2 × K matrix of (q_j, p_j).
"""
function hermite_section(traj, dt; i = 1, j = 2, pi = 3, pj = 4)
    pts = Vector{NTuple{2, Float64}}()
    herm(y0, y1, d0, d1, s) = (h00 = 2s^3 - 3s^2 + 1; h10 = s^3 - 2s^2 + s; h01 = -2s^3 + 3s^2; h11 = s^3 - s^2;
                               h00 * y0 + h10 * dt * d0 + h01 * y1 + h11 * dt * d1)
    for k in 1:size(traj, 2)-1
        a = traj[:, k]; b = traj[:, k+1]
        (a[i] < 0 && b[i] >= 0) || continue
        lo, hi = 0.0, 1.0
        for _ in 1:60
            mid = (lo + hi) / 2
            herm(a[i], b[i], a[pi], b[pi], mid) < 0 ? (lo = mid) : (hi = mid)
        end
        s = (lo + hi) / 2
        pis = (1 - s) * a[pi] + s * b[pi]
        pis > 0 || continue
        push!(pts, (herm(a[j], b[j], a[pj], b[pj], s), (1 - s) * a[pj] + s * b[pj]))
    end
    isempty(pts) ? zeros(2, 0) : [first.(pts)'; last.(pts)']
end

"""
    lyapunov_map(step, x0, n; τ, d0=1e-7, transient=0)
Largest Lyapunov exponent (per unit time) of the map x -> step(x) by Benettin renormalisation.
"""
function lyapunov_map(step, x0, n; τ, d0 = 1e-7, transient = 0, rng = MersenneTwister(1))
    x = Vector{Float64}(x0)
    for _ in 1:transient; x = Vector{Float64}(step(x)); end
    v = randn(rng, length(x)); v .*= d0 / norm(v)
    s = 0.0
    for k in 1:n
        y = Vector{Float64}(step(x .+ v)); x = Vector{Float64}(step(x))
        δ = y .- x; nd = norm(δ)
        (isfinite(nd) && nd > 0) || return NaN
        s += log(nd / d0); v = δ .* (d0 / nd)
    end
    s / (n * τ)
end

"2-D histogram (probability) of points (2×K) on a fixed grid."
function hist2d(P, xr, yr; nb = 60)
    H = zeros(nb, nb)
    for k in 1:size(P, 2)
        ix = floor(Int, (P[1, k] - xr[1]) / (xr[2] - xr[1]) * nb) + 1
        iy = floor(Int, (P[2, k] - yr[1]) / (yr[2] - yr[1]) * nb) + 1
        (1 <= ix <= nb && 1 <= iy <= nb) && (H[ix, iy] += 1)
    end
    H ./ max(1, sum(H))
end
"Total-variation-type distance ½Σ|P-Q| between two histograms (0 = identical, 1 = disjoint)."
hist_l1(P, Q) = 0.5 * sum(abs, P .- Q)

"First time at which ‖x - x_ref‖/scale exceeds tol (columns sampled every dt); Inf if never."
function horizon(traj, ref, dt; tol = 0.1, scale = 1.0)
    n = min(size(traj, 2), size(ref, 2))
    for k in 1:n
        norm(view(traj, :, k) .- view(ref, :, k)) / scale > tol && return (k - 1) * dt
    end
    size(traj, 2) < size(ref, 2) ? (n - 1) * dt : Inf
end

# ============================================================================ 7. Lennard-Jones + PairGNN
module LJ
using LinearAlgebra, Random, Statistics, Printf
using Flux
using Flux: NNlib

"""
LJ system: N atoms in a cubic box L (reduced units), species s[i] ∈ 1:ns with masses m[s],
truncated-and-shifted 12-6 potential (rc). Positions are kept unwrapped (minimum image in forces).
"""
struct System
    N::Int; L::Float64; rc::Float64; species::Vector{Int}; mass::Vector{Float64}; m::Vector{Float64}
end
System(N, ρ, species, mass; rc = 2.5) = System(N, (N / ρ)^(1 / 3), rc, species, mass, mass[species])

@inline mi(d, L) = d - L * round(d / L)
vshift(rc) = 4 * (rc^-12 - rc^-6)

"forces F (3×N) on physical positions X; returns potential energy"
function forces!(F, X, sys::System)
    N = sys.N; L = sys.L; rc2 = sys.rc^2; vs = vshift(sys.rc)
    Ue = zeros(Threads.maxthreadid() * 8)
    Threads.@threads :static for i in 1:N
        fx = 0.0; fy = 0.0; fz = 0.0; u = 0.0
        @inbounds for j in 1:N
            j == i && continue
            dx = mi(X[1, i] - X[1, j], L); dy = mi(X[2, i] - X[2, j], L); dz = mi(X[3, i] - X[3, j], L)
            r2 = dx * dx + dy * dy + dz * dz
            r2 < rc2 || continue
            ir2 = 1 / r2; ir6 = ir2^3
            f = 24 * ir2 * ir6 * (2ir6 - 1)
            fx += f * dx; fy += f * dy; fz += f * dz
            u += 2 * ir6 * (ir6 - 1) - vs / 2
        end
        @inbounds F[1, i] = fx; F[2, i] = fy; F[3, i] = fz
        Ue[(Threads.threadid() - 1) * 8 + 1] += u
    end
    sum(Ue)
end
potential(X, sys) = forces!(similar(X), X, sys)

"Flat mass-scaled state x = [q̃; p̃] (6N) ↔ (X physical 3×N, P = p̃ 3×N)."
function pack(X, P, sys)
    sm = sqrt.(sys.m)'
    vcat(vec(X .* sm), vec(P))
end
function unpack(x, sys)
    N = sys.N; sm = sqrt.(sys.m)'
    X = reshape(x[1:3N], 3, N) ./ sm; P = reshape(x[3N+1:6N], 3, N)
    X, P
end
"total energy per atom of a flat state"
function energy(x, sys)
    X, P = unpack(x, sys)
    (potential(X, sys) + 0.5 * sum(abs2, P)) / sys.N
end

"Velocity Verlet in mass-scaled form, `n` steps of dt; optional BAOAB Langevin (γ, kT)."
function vv!(X, P, F, sys, dt, n; γ = 0.0, kT = 1.0, rng = Random.default_rng())
    sm = sqrt.(sys.m)'
    c = exp(-γ * dt); σ = sqrt(kT * (1 - c^2))
    for _ in 1:n
        @. P += (dt / 2) * F / sm
        @. X += (dt / 2) * P / sm
        if γ > 0; @. P = c * P + σ * randn(rng); end
        @. X += (dt / 2) * P / sm
        forces!(F, X, sys)
        @. P += (dt / 2) * F / sm
    end
    X, P
end
"step function for rollout(): one classical VV(+nothing) stride of k steps"
function vv_stepper(sys, dt, k)
    F = zeros(3, sys.N)
    x -> begin
        X, P = unpack(x, sys); X = copy(X); P = copy(P)
        forces!(F, X, sys); vv!(X, P, F, sys, dt, k); pack(X, P, sys)
    end
end

function fcc(N, L)
    n = round(Int, (N / 4)^(1 / 3)); a = L / n
    b = [0 0 0; 0.5 0.5 0; 0.5 0 0.5; 0 0.5 0.5]
    X = zeros(3, 0)
    for i in 0:n-1, j in 0:n-1, k in 0:n-1, r in 1:4
        X = hcat(X, a .* ([i, j, k] .+ b[r, :]))
    end
    X
end
function init_state(sys, T; rng)
    X = fcc(sys.N, sys.L) .+ 0.01 .* randn(rng, 3, sys.N)
    P = sqrt(T) .* randn(rng, 3, sys.N)
    v = P ./ sqrt.(sys.m)'; vcm = sum(v .* sys.m'; dims = 2) ./ sum(sys.m)    # remove COM momentum
    P .-= vcm .* sqrt.(sys.m)'
    X, P
end

"g(r) for all pairs (or species pair) of a list of configurations (physical X)"
function rdf(Xs, sys; nb = 100, rmax = sys.L / 2, pair = nothing)
    edges = range(0, rmax; length = nb + 1); H = zeros(nb); npairs = 0
    for X in Xs
        for i in 1:sys.N, j in i+1:sys.N
            if pair !== nothing
                (sys.species[i], sys.species[j]) in (pair, reverse(pair)) || continue
            end
            npairs += 1
            r = sqrt(sum(abs2, mi.(X[:, i] .- X[:, j], sys.L)))
            r < rmax && (H[min(nb, floor(Int, r / rmax * nb) + 1)] += 1)
        end
    end
    rc = (edges[1:end-1] .+ edges[2:end]) ./ 2
    shell = (4π / 3) .* (edges[2:end] .^ 3 .- edges[1:end-1] .^ 3)
    g = H ./ (npairs .* shell ./ sys.L^3)
    collect(rc), g
end
"MSD(t) per species from unwrapped physical positions (vector of 3×N, equally spaced)"
function msd(Xs, sys; species = 1)
    idx = findall(==(species), sys.species); n = length(Xs)
    lags = unique(round.(Int, range(1, n - 1; length = min(n - 1, 40))))
    lags, [mean(mean(sum(abs2, Xs[t+l][:, idx] .- Xs[t][:, idx]; dims = 1)) for t in 1:max(1, (n - l) ÷ 8):n-l) for l in lags]
end
"Diffusion coefficient from the MSD slope over the second half of the lags"
function diffusion(Xs, sys, dtsave; species = 1)
    lags, m = msd(Xs, sys; species = species)
    h = lags .>= lags[end] ÷ 3
    t = lags[h] .* dtsave
    (cov(t, m[h]) / var(t)) / 6
end

# ---- graph construction (CPU, outside AD)
"directed edges i→j with r_ij = mi(X_j - X_i) < rc (both directions present)"
function edges(X, sys, rc; offset = 0)
    N = sys.N; L = sys.L; rc2 = rc^2
    src = Int[]; dst = Int[]; R = Float64[]
    for i in 1:N, j in i+1:N
        dx = mi(X[1, j] - X[1, i], L); dy = mi(X[2, j] - X[2, i], L); dz = mi(X[3, j] - X[3, i], L)
        r2 = dx * dx + dy * dy + dz * dz
        r2 < rc2 || continue
        push!(src, i + offset, j + offset); push!(dst, j + offset, i + offset)
        push!(R, dx, dy, dz, -dx, -dy, -dz)
    end
    src, dst, reshape(R, 3, :)
end

"""
PairGNN: minimal E(3)-equivariant message passing on pair vectors (stand-in for PET).
  invariants per edge: Gaussian RBF(r), u=r̂·p_i, w=r̂·p_j, p_i·p_j, u·w;  node: species, |p|²
  h ← h + U([h, Σ_j fc(r) M([h_i, h_j, e_ij])])   (nlayer times)
  Δq_i = τ p_i + sq_s [ Σ_j fc (a_ij r̂_ij + a'_ij p_j) + b_i p_i ]
  Δp_i =         sp_s [ Σ_j fc (c_ij r̂_ij + e_ij p_j) + d_i p_i ]
Not enforced (as in FlashMD): symplecticity, energy or momentum conservation.
"""
struct PairGNN{E, M, U, R, N, V}
    embed::E; msg::M; upd::U; eout::R; nout::N
    rbf::V; rbfw::Float32; rc::Float32; τ::Float64; ns::Int
    sq::V; sp::V; ps::Float32
end
Flux.@layer PairGNN trainable = (embed, msg, upd, eout, nout)
function PairGNN(; ns, τ, sq, sp, ps, rc = 2.2, H = 48, nlayer = 2, nrbf = 12)
    F = nrbf + 4
    mlp(a, b) = Chain(Dense(a => H, swish), Dense(H => b))
    msg = Tuple(Chain(Dense(2H + F => H, swish), Dense(H => H, swish)) for _ in 1:nlayer)
    upd = Tuple(mlp(2H, H) for _ in 1:nlayer)
    eout = Chain(Dense(2H + F => H, swish), Dense(H => 4; init = (a...) -> 1f-3 .* Flux.glorot_uniform(a...)))
    nout = Chain(Dense(H => H, swish), Dense(H => 2; init = (a...) -> 1f-3 .* Flux.glorot_uniform(a...)))
    PairGNN(Chain(Dense(ns + 1 => H, swish), Dense(H => H)), msg, upd, eout, nout,
            collect(Float32, range(0.8, rc; length = nrbf)), Float32(((rc - 0.8) / nrbf)^2), Float32(rc),
            Float64(τ), ns, Float32.(sq), Float32.(sp), Float32(ps))
end

"Batch of graphs: tensors already on the device. P is p̃/ps (3×Nn); targets normalised."
struct GBatch{M, I}
    rhat::M; r::M; src::I; dst::I; P::M; node::M; sqn::M; spn::M; nn::Int
    Dq::M; Dp::M
end

"core forward: returns (Δq residual, Δp) in normalised units (3×Nn each)"
function (m::PairGNN)(g::GBatch)
    P = g.P
    pi = NNlib.gather(P, g.src); pj = NNlib.gather(P, g.dst)
    u = sum(g.rhat .* pi; dims = 1); w = sum(g.rhat .* pj; dims = 1); pp = sum(pi .* pj; dims = 1)
    rb = exp.(-((g.r .- m.rbf) .^ 2) ./ m.rbfw)
    fc = 0.5f0 .* (cos.(Float32(π) .* min.(g.r ./ m.rc, 1f0)) .+ 1f0)
    ef = vcat(rb, u, w, pp, u .* w)
    h = m.embed(vcat(g.node, sum(abs2, P; dims = 1)))
    for l in eachindex(m.msg)
        mij = m.msg[l](vcat(NNlib.gather(h, g.src), NNlib.gather(h, g.dst), ef)) .* fc
        agg = NNlib.scatter(+, mij, g.src; dstsize = (size(mij, 1), g.nn))
        h = h .+ m.upd[l](vcat(h, agg))
    end
    eo = m.eout(vcat(NNlib.gather(h, g.src), NNlib.gather(h, g.dst), ef)) .* fc
    no = m.nout(h)
    vq = eo[1:1, :] .* g.rhat .+ eo[2:2, :] .* pj
    vp = eo[3:3, :] .* g.rhat .+ eo[4:4, :] .* pj
    dq = NNlib.scatter(+, vq, g.src; dstsize = (3, g.nn)) .+ no[1:1, :] .* P
    dp = NNlib.scatter(+, vp, g.src; dstsize = (3, g.nn)) .+ no[2:2, :] .* P
    dq, dp
end
gnn_loss(m::PairGNN, g::GBatch) = ((dq, dp) = m(g); (mean(abs, dq .- g.Dq) + mean(abs, dp .- g.Dp)) / 2)

"""
build a GBatch from flat states xs (6N each) and optional targets ys; dev moves arrays to device.
Targets: Dq = (Δq̃ - τ p̃)/sq_s, Dp = Δp̃/sp_s.
"""
function make_batch(m::PairGNN, xs, ys, sys; dev = identity)
    N = sys.N; B = length(xs); sqh = Array(m.sq); sph = Array(m.sp)
    src = Int[]; dst = Int[]; R = zeros(3, 0)
    Pn = zeros(Float32, 3, N * B); node = zeros(Float32, m.ns, N * B)
    sqn = zeros(Float32, 1, N * B); spn = zeros(Float32, 1, N * B)
    Dq = zeros(Float32, 3, N * B); Dp = zeros(Float32, 3, N * B)
    for (b, x) in enumerate(xs)
        X, P = unpack(x, sys); off = (b - 1) * N
        s, d, r = edges(X, sys, m.rc; offset = off)
        append!(src, s); append!(dst, d); R = hcat(R, r)
        Pn[:, off+1:off+N] .= P ./ m.ps
        for i in 1:N
            node[sys.species[i], off+i] = 1
            sqn[1, off+i] = sqh[sys.species[i]]; spn[1, off+i] = sph[sys.species[i]]
        end
        if ys !== nothing
            y = ys[b]
            dq = reshape(y[1:3N] .- x[1:3N], 3, N) .- m.τ .* P
            dp = reshape(y[3N+1:6N] .- x[3N+1:6N], 3, N)
            Dq[:, off+1:off+N] .= dq ./ sqn[:, off+1:off+N]
            Dp[:, off+1:off+N] .= dp ./ spn[:, off+1:off+N]
        end
    end
    r = sqrt.(sum(abs2, R; dims = 1))
    GBatch(dev(Float32.(R ./ r)), dev(Float32.(r)), dev(src), dev(dst), dev(Pn), dev(node), dev(sqn), dev(spn),
           N * B, dev(Dq), dev(Dp))
end

"per-species RMS of the Δq residual (after the ballistic prior) and of Δp"
function target_scales(xs, ys, sys, τ, ns)
    N = sys.N; sq = zeros(ns); sp = zeros(ns); cnt = zeros(ns)
    ps = sqrt(mean(mean(abs2, x[3N+1:6N]) for x in xs))
    for (x, y) in zip(xs, ys)
        P = reshape(x[3N+1:6N], 3, N)
        dq = reshape(y[1:3N] .- x[1:3N], 3, N) .- τ .* P
        dp = reshape(y[3N+1:6N] .- x[3N+1:6N], 3, N)
        for i in 1:N
            s = sys.species[i]; sq[s] += sum(abs2, dq[:, i]); sp[s] += sum(abs2, dp[:, i]); cnt[s] += 3
        end
    end
    sqrt.(sq ./ cnt), sqrt.(sp ./ cnt), ps
end

"one map step on a flat Float64 state; `dev` = Flux.gpu runs the network on the GPU (m already moved)"
function gnn_step(m::PairGNN, sys; dev = identity)
    N = sys.N
    x -> begin
        g = make_batch(m, [x], nothing, sys; dev = dev)
        dq, dp = m(g)
        dq = Array(dq .* g.sqn); dp = Array(dp .* g.spn)
        P = reshape(x[3N+1:6N], 3, N)
        y = copy(x)
        y[1:3N] .+= vec(m.τ .* P .+ Float64.(dq))
        y[3N+1:6N] .+= vec(Float64.(dp))
        y
    end
end
end # module LJ

end # module ForceFree
