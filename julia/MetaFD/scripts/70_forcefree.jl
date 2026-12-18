# Force-free (learned flow-map) integrators after FlashMD (arXiv:2612.20905): generic implementation
# in src/forcefree.jl, XPPAUT cross-check, nonlinear-optics and Lennard-Jones demos.
#
#   julia --project=. -t 16 scripts/70_forcefree.jl SECTION [args]
#
# SECTIONS (each writes results/forcefree/<section>.txt; tables also to <section>_table.txt)
#   hh        Hénon–Heiles: Yoshida orders, MLP vs G-SympNet maps at τ = 8×, 32× of h_VV = 0.05,
#             Poincaré sections / tori, energy drift, Lyapunov, cost
#   kink      corrected kink ODE (xpp/kink_corrected.ode), exact invariant I(E,W), learned maps
#   duffing   forced double-well Duffing, learned stroboscopic map: attractor statistics, λ1
#   xppgen    write XPPAUT case files (results/forcefree/xpp/cases/*.ode)
#   xpprun    run them on 10.0.0.102 (native xppaut 8.0), fetch outputs to results/forcefree/xpp/out
#   xppcmp    XPPAUT vs high-accuracy Julia vs learned maps (needs hh, kink, duffing models)
#   shg       χ2 SHG coupled-mode ODE (nlse.jl RK4IP ground truth): Manley–Rowe/power, Hamiltonian
#   ikeda     CW Kerr ring (Ikeda) map through nlse.jl Kerr propagation: learned k-round-trip maps
#   nlse      N = 128 NLSE, learned z-stride map (periodic CNN) vs SSFM / RK4IP
#   lj_data   binary isotopic LJ liquid (N = 256, m_B = 4 m_A), velocity-Verlet dt = 0.002 data
#   lj_train  STRIDE [dev]   train PairGNN for stride STRIDE×dt (8, 16, 32); dev = cpu|gpu
#   lj_eval   NVE/Langevin/GLE rollouts: RDF, diffusion, per-species T, energy drift, cost
#   summary   assemble results/forcefree/summary.txt
ENV["GKSwstype"] = "100"
using MetaFD, Flux, Random, LinearAlgebra, Statistics, Printf, Plots, DelimitedFiles, JLD2, FFTW
using OrdinaryDiffEq
include(joinpath(@__DIR__, "..", "src", "nlse.jl"))
include(joinpath(@__DIR__, "..", "src", "forcefree.jl"))
using .ForceFree
const LJm = ForceFree.LJ
FFTW.set_num_threads(1)
LinearAlgebra.BLAS.set_num_threads(1)   # small matrices: BLAS threading only adds overhead

const SECTION = isempty(ARGS) ? "hh" : ARGS[1]
const OUT = joinpath(@__DIR__, "..", "results", "forcefree"); mkpath(OUT)
const MODELS = joinpath(OUT, "models"); mkpath(MODELS)
const LOGNAME = SECTION in ("lj_train", "lj_eval", "nlse_train") && length(ARGS) >= 2 ? SECTION * "_" * ARGS[2] : SECTION
const LOG = open(joinpath(OUT, LOGNAME * ".txt"), SECTION in ("lj_train", "nlse_train") ? "a" : "w")
const TAB = open(joinpath(OUT, LOGNAME * "_table.txt"), "w")
say(a...) = (s = string(a...); println(s); println(LOG, s); flush(LOG))
tab(a...) = (s = string(a...); say(s); println(TAB, s); flush(TAB))
png(p, name) = savefig(p, joinpath(OUT, name))
say("# 70_forcefree.jl section=$SECTION  threads=$(Threads.nthreads())  host=$(gethostname())")

"wall time per call (median of a few repeats)"
function timeit(f, n)
    f(); ts = [(t = time_ns(); for _ in 1:n; f(); end; (time_ns() - t) / n / 1e9) for _ in 1:3]
    median(ts)
end
"classical fixed-step RK4 (comparator; OrdinaryDiffEq v7 no longer exports RK4 from the umbrella package)"
function rk4_fixed(rhs!, x, t0, τ, h; p = nothing)
    n = max(1, round(Int, τ / h)); h = τ / n; u = Vector{Float64}(x); t = t0
    k1 = similar(u); k2 = similar(u); k3 = similar(u); k4 = similar(u)
    for _ in 1:n
        rhs!(k1, u, p, t); rhs!(k2, u .+ (h / 2) .* k1, p, t + h / 2)
        rhs!(k3, u .+ (h / 2) .* k2, p, t + h / 2); rhs!(k4, u .+ h .* k3, p, t + h)
        u .+= (h / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4); t += h
    end
    u
end
"train unless a saved model exists (FF_RETRAIN=1 forces retraining)"
function train_or_load(name, trainf)
    f = joinpath(MODELS, name * ".jld2")
    if isfile(f) && get(ENV, "FF_RETRAIN", "0") != "1"
        say("   (loaded saved model $name)"); return loadmodel(name)
    end
    m = trainf(); savemodel(name, m); m
end
savemodel(name, m) = JLD2.jldsave(joinpath(MODELS, name * ".jld2"); model = Flux.cpu(m))
loadmodel(name) = JLD2.load(joinpath(MODELS, name * ".jld2"), "model")
revqp(x) = (n = length(x) ÷ 2; [x[1:n]; -x[n+1:end]])
"device from a CLI word: gpu (CUDA, falls back to CPU) or cpu"
function getdev(name)
    name == "gpu" || return identity, "cpu"
    @eval Main using CUDA
    Base.invokelatest(() -> Main.CUDA.functional()) ? (Flux.gpu, "gpu") : (say("CUDA not functional: CPU fallback"); (identity, "cpu"))
end

# =========================================================================== test systems
# Hénon–Heiles, x = [x, y, px, py]
hh_force!(f, q) = (f[1] = -q[1] - 2q[1] * q[2]; f[2] = -q[2] - q[1]^2 + q[2]^2; f)
hh_H(x) = 0.5 * (x[3]^2 + x[4]^2 + x[1]^2 + x[2]^2) + x[1]^2 * x[2] - x[2]^3 / 3
"IC on the x = 0 section at energy E with given (y, py); nothing if not allowed"
function hh_ic(E, y, py)
    r = 2E - py^2 - y^2 + 2y^3 / 3
    r <= 0 ? nothing : [0.0, y, sqrt(r), py]
end
function hh_random_ic(rng, E)
    while true
        x = hh_ic(E, -0.45 + 1.15rand(rng), -0.6 + 1.2rand(rng)); x === nothing || return x
    end
end

# Corrected kink ODE (xpp/kink_corrected.ode), x = [E, W]
const KCOR = RescaledKink(:corrected)
const KB = 2 * 0.15 / sqrt(3 * 0.05 * 2.25)
const KS = 5.25 / 2.25
kink_rhs_v!(du, u, v, t) = kink_rhs!(du, u, v, t, KCOR)
kink_D(E, v) = 1 - v^2 - KB * v^2 * E - v^2 * E^2
"exact first integral I = W² D(E)² + 2∫₀^E G D,  G = E(1/v² - s - (b/2)E - E²/3)"
function kink_I(x, v)
    E, W = x[1], x[2]; c0 = 1 / v^2 - KS; d0 = 1 - v^2
    g = [0.0, c0, -KB / 2, -1 / 3]                 # G coefficients E^0..E^3
    d = [d0, -KB * v^2, -v^2]                      # D coefficients
    pr = zeros(6); for i in 1:4, j in 1:3; pr[i+j-1] += g[i] * d[j]; end
    W^2 * kink_D(E, v)^2 + 2 * sum(pr[k] * E^k / k for k in 1:6)
end

# forced double-well Duffing, x = [x, v]
const DUF = (δ = 0.3, α = -1.0, β = 1.0, γ = 0.5, ω = 1.2)
duffing!(du, u, p, t) = (du[1] = u[2]; du[2] = -DUF.δ * u[2] - DUF.α * u[1] - DUF.β * u[1]^3 + DUF.γ * cos(DUF.ω * t); nothing)
const TDUF = 2π / DUF.ω

# ---------------------------------------------------------------------------- shared helpers
function report_map(name, step, τ, Xte, Yte)
    e = onestep_error(step, Xte, Yte)
    @sprintf("%-10s %6.3f  one-step rel.err(Δ) %.2e  rel.err(x) %.2e", name, τ, e.rel_inc, e.rel_state), e
end

# ============================================================================ HÉNON–HEILES
function sec_hh()
    rng = MersenneTwister(11)
    say("== Yoshida composition orders (HH, E≈0.11, T=10, ref Y8 h=1e-3) ==")
    @assert YOSHIDA6_W ≈ MetaFD.YOSHIDA6
    x0 = hh_ic(0.11, 0.1, 0.05)
    ref = advance!(SepIntegrator(hh_force!, 2, 1e-3), copy(x0), 10.0)
    for (nm, ws) in (("Verlet", VERLET_W), ("Yoshida4", YOSHIDA4_W), ("Yoshida6", YOSHIDA6_W), ("Yoshida8", YOSHIDA8_W))
        e = [norm(advance!(SepIntegrator(hh_force!, 2, h; ws = ws), copy(x0), 10.0) .- ref) for h in (0.2, 0.1, 0.05)]
        say(@sprintf("  %-9s err(h=.2,.1,.05) = %.2e %.2e %.2e   observed order %.2f", nm, e..., log2(e[2] / e[3])))
    end
    hv = 0.05; τs = [8hv, 32hv]
    integ = SepIntegrator(hh_force!, 2, 0.01)
    Es = 0.02 .+ (1 / 6 - 0.005 - 0.02) .* rand(rng, 500)
    x0s = [hh_random_ic(rng, E) for E in Es]
    ok(x) = abs(x[1]) < 2 && abs(x[2]) < 2
    t = @elapsed P = sample_pairs(integ, x0s, τs; interval = 2.0, norigins = 60, reverse = revqp, accept = ok)
    Pte = sample_pairs(integ, [hh_random_ic(rng, E) for E in 0.02 .+ 0.14rand(rng, 40)], τs; interval = 2.0, norigins = 20)
    say(@sprintf("data: %d ICs, E∈[0.02,1/6), %d pairs/stride (incl. time-reversed), %.1fs", length(x0s), size(P[τs[1]][1], 2), t))
    res = Dict{Tuple{String, Float64}, Any}()
    for τ in τs
        X, Y = P[τ]
        say("-- stride τ = $τ ($(round(Int, τ / hv))× h_VV) : MLP 4×128")
        m = train_or_load("hh_mlp_$τ", () -> train_flowmap(mlp_flowmap(X, Y, τ; width = 128, depth = 4), X, Y; steps = 30000,
                          batch = 512, lr = 2e-3, rng = rng, log = LOG, eval_every = 3000)[1])
        say("-- stride τ = $τ : G-SympNet (2 linear + 12 gradient modules, width 64)")
        s = train_or_load("hh_symp_$τ", () -> train_flowmap(symp_flowmap(X, Y, τ; n = 2, width = 64, nlayers = 12), X, Y;
                          steps = 30000, batch = 512, lr = 2e-3, rng = rng, log = LOG, eval_every = 3000)[1])
        res[("mlp", τ)] = to64(m); res[("symp", τ)] = to64(s)
    end
    # classical comparators at the same stride, and the fine-step reference
    vvτ(τ) = (I = SepIntegrator(hh_force!, 2, τ; ws = VERLET_W); x -> advance!(I, copy(x), τ))
    y4τ(τ) = (I = SepIntegrator(hh_force!, 2, τ; ws = YOSHIDA4_W); x -> advance!(I, copy(x), τ))
    refτ(τ) = (I = SepIntegrator(hh_force!, 2, 0.01); x -> advance!(I, copy(x), τ))
    vvfine(τ) = (I = SepIntegrator(hh_force!, 2, hv; ws = VERLET_W); x -> advance!(I, copy(x), τ))
    Ω = [zeros(2, 2) I(2); -I(2) zeros(2, 2)]
    function sympdefect(f, x)
        J = reduce(hcat, [(f(x .+ 1e-6 .* e) .- f(x .- 1e-6 .* e)) ./ 2e-6 for e in eachcol(Matrix(1.0I(4)))])
        norm(J' * Ω * J - Ω)
    end
    tab("\n## Hénon–Heiles (H = (p²+q²)/2 + x²y - y³/3), learned maps vs classical at the same stride")
    tab("| τ (×h_VV) | method | 1-step err(x) | ‖JᵀΩJ-Ω‖ | max|ΔH| T=2000 E=1/12 | section L1 vs ref (E=1/12) | max|ΔH| chaotic E=0.15 | λ1 (E=0.15) | cost µs/unit t |")
    Ereg = 1 / 12; Ech = 0.15
    icreg = [hh_ic(Ereg, y, 0.0) for y in range(-0.3, 0.45; length = 10)]
    icreg = filter(!isnothing, icreg)
    icch = hh_ic(Ech, 0.1, 0.1)
    Tlong = 2000.0
    secref = Dict{Float64, Any}()
    plt = Dict{Float64, Any}()
    for τ in τs
        Xte, Yte = Pte[τ]; nst = round(Int, Tlong / τ)
        # reference section at stride τ sampling, refined via Hermite (fine sampling 0.05 for the reference)
        Sref = reduce(hcat, [hermite_section(rollout(refτ(0.05), x, round(Int, Tlong / 0.05); τ = 0.05), 0.05) for x in icreg])
        xr = (-0.45, 0.65); yr = (-0.45, 0.45)
        Href = hist2d(Sref, xr, yr; nb = 50)
        λref = lyapunov_map(refτ(τ), icch, round(Int, 1000 / τ); τ = τ, transient = 10)
        p = scatter(Sref[1, :], Sref[2, :]; ms = 0.8, msw = 0, color = :black, label = "Yoshida-8 ref", xlabel = "y", ylabel = "p_y",
                    title = "HH E=1/12 section, τ=$τ", legend = :topright, size = (900, 700))
        for (nm, f) in (("ref(Y8,h=.01)", refτ(τ)), ("MLP", step_map(res[("mlp", τ)])), ("SympNet", step_map(res[("symp", τ)])),
                        ("Verlet@τ", vvτ(τ)), ("Yoshida4@τ", y4τ(τ)), ("Verlet h=.05", vvfine(τ)))
            e1 = nm == "ref(Y8,h=.01)" ? 0.0 : onestep_error(f, Xte[:, 1:min(end, 2000)], Yte[:, 1:min(end, 2000)]).rel_state
            sd = sympdefect(f, icch)
            trs = [rollout(f, x, nst; τ = τ, maxabs = 10) for x in icreg]
            dH = maximum(maximum(abs, energy_series(hh_H, tr) .- hh_H(tr[:, 1])) for tr in trs)
            S = reduce(hcat, [hermite_section(tr, τ) for tr in trs])
            l1 = size(S, 2) > 0 ? hist_l1(hist2d(S, xr, yr; nb = 50), Href) : NaN
            trc = rollout(f, icch, round(Int, 1000 / τ); τ = τ, maxabs = 10)
            dHc = maximum(abs, energy_series(hh_H, trc) .- Ech)
            λ = lyapunov_map(f, icch, round(Int, 1000 / τ); τ = τ, transient = 10)
            c = timeit(() -> f(icch), 200) / τ * 1e6
            tab(@sprintf("| %.2f (%d×) | %-13s | %.2e | %.1e | %.2e | %.3f | %.2e | %.4f | %.2f |", τ, round(Int, τ / hv), nm, e1, sd, dH, l1, dHc, λ, c))
            nm in ("MLP", "SympNet", "Verlet@τ") && size(S, 2) > 0 &&
                scatter!(p, S[1, :], S[2, :]; ms = 1.2, msw = 0, label = nm, alpha = 0.6)
        end
        say(@sprintf("  reference λ1(E=0.15) at stride sampling = %.4f", λref))
        png(p, "hh_section_tau$(τ).png")
    end
end

# ============================================================================ KINK
const KV = 0.5659
function kink_integ(v = KV)
    ODEIntegrator(kink_rhs_v!, 2; p = v, reltol = 1e-13, abstol = 1e-13)
end
"upward zero crossings of E for a trajectory sampled every dt; cubic Hermite in E using W = dE/dξ (no RHS calls)"
function crossings(tr, dt)
    ts = Float64[]
    for k in 1:size(tr, 2)-1
        a, b = tr[1, k], tr[1, k+1]
        (a < 0 && b >= 0) || continue
        h(s) = (2s^3 - 3s^2 + 1) * a + (s^3 - 2s^2 + s) * dt * tr[2, k] + (-2s^3 + 3s^2) * b + (s^3 - s^2) * dt * tr[2, k+1]
        lo, hi = 0.0, 1.0
        for _ in 1:60; m = (lo + hi) / 2; h(m) < 0 ? (lo = m) : (hi = m); end
        push!(ts, (k - 1 + (lo + hi) / 2) * dt)
    end
    ts
end
function sec_kink()
    rng = MersenneTwister(12)
    v = KV; integ = kink_integ(v)
    # invariant check on the reference
    x = [0.0, 0.3]; I0 = kink_I(x, v); xs = copy(x); advance!(integ, xs, 50.0)
    say(@sprintf("corrected kink v=%.4f: exact invariant I: I0=%.6e, |I(50)-I0| = %.2e (Vern9 1e-13)", v, I0, abs(kink_I(xs, v) - I0)))
    ok(x) = kink_D(x[1], v) > 0.15 && abs(x[2]) < 3
    W0s = 0.005 .+ 0.6 .* rand(rng, 400) .^ 1.5
    hc = 0.05; τs = [0.5, 2.0]
    t = @elapsed P = sample_pairs(integ, [[0.0, w] for w in W0s], τs; interval = 1.0, norigins = 40, reverse = revqp, accept = ok)
    Pte = sample_pairs(integ, [[0.0, w] for w in 0.005 .+ 0.6rand(rng, 30)], τs; interval = 1.0, norigins = 20, accept = ok)
    say(@sprintf("data: %d orbits W0∈[0.005,0.605], %d pairs/stride, %.1fs", length(W0s), size(P[τs[1]][1], 2), t))
    tab("\n## Corrected kink ODE (v = $v): learned maps vs reference (Vern9, tol 1e-13)")
    tab("| τ (×h_RK4=0.05) | W0 | method | 1-step err(x) | max|ΔI|/I0 T=200 | period err | phase err E(T=200) | cost µs/unit ξ |")
    rk4(τ, h) = x -> rk4_fixed(kink_rhs_v!, x, 0.0, τ, h; p = v)
    refτ(τ) = (I = kink_integ(v); x -> advance!(I, copy(x), τ))
    for τ in τs
        X, Y = P[τ]; Xte, Yte = Pte[τ]
        say("-- stride τ=$τ: MLP 4×128")
        m = train_or_load("kink_mlp_$τ", () -> train_flowmap(mlp_flowmap(X, Y, τ; width = 128, depth = 4), X, Y; steps = 30000,
                          batch = 512, lr = 2e-3, rng = rng, log = LOG, eval_every = 3000)[1])
        m = to64(m); nte = min(1000, size(Xte, 2))
        T = 200.0; n = round(Int, T / τ)
        for W0 in (0.01, 0.1, 0.3, 0.55)
            x0 = [0.0, W0]; I0 = kink_I(x0, v)
            trr = rollout(refτ(τ), x0, n; τ = τ)
            cref = crossings(rollout(refτ(0.01), x0, round(Int, T / 0.01); τ = 0.01), 0.01); Pref = mean(diff(cref))
            for (nm, f) in (("ref", refτ(τ)), ("MLP", step_map(m)), ("RK4 h=τ", rk4(τ, τ)), ("RK4 h=.05", rk4(τ, hc)))
                tr = rollout(f, x0, n; τ = τ, maxabs = 10)
                e1 = nm == "ref" ? 0.0 : onestep_error(f, Xte[:, 1:nte], Yte[:, 1:nte]).rel_state
                dI = maximum(abs, [kink_I(c, v) for c in eachcol(tr)] .- I0) / abs(I0)
                # period via finely resampled crossings: use Hermite-free linear crossing on stride samples (coarse) -> use ref fine for ref
                cr = crossings(tr, τ); Pm = length(cr) > 1 ? mean(diff(cr)) : NaN
                ph = size(tr, 2) == n + 1 ? abs(tr[1, end] - trr[1, end]) : NaN
                c = timeit(() -> f(x0), 100) / τ * 1e6
                tab(@sprintf("| %.1f (%d×) | %.3f | %-9s | %.2e | %.2e | %.2e | %.2e | %.1f |", τ, round(Int, τ / hc), W0, nm, e1, dI,
                             abs(Pm - Pref) / Pref, ph, c))
            end
        end
    end
end

# ============================================================================ DUFFING
function sec_duffing()
    rng = MersenneTwister(13)
    integ = ODEIntegrator(duffing!, 2; reltol = 1e-12, abstol = 1e-12)
    x0s = [[-2 + 4rand(rng), -2 + 4rand(rng)] for _ in 1:300]
    τs = [TDUF, 2TDUF]
    t = @elapsed P = sample_pairs(integ, x0s, τs; interval = 2TDUF, norigins = 60)
    say(@sprintf("data: %d ICs, %d pairs/stride (no time reversal: dissipative), %.1fs", length(x0s), size(P[τs[1]][1], 2), t))
    stepref(τ) = (I = ODEIntegrator(duffing!, 2; reltol = 1e-12, abstol = 1e-12); x -> (reset!(I); advance!(I, copy(x), τ)))
    rk4f(τ, h) = x -> rk4_fixed(duffing!, x, 0.0, τ, h)
    tab("\n## Forced Duffing (δ=0.3, α=-1, β=1, γ=0.5, ω=1.2), stroboscopic map (stride = k·T_force)")
    tab("| stride | method | 1-step err(x) | attractor hist L1 vs ref | λ1 per unit t | horizon (|Δx|>0.1) | cost µs/unit t |")
    xr = (-1.8, 1.8); yr = (-1.2, 1.2)
    for τ in τs
        X, Y = P[τ]
        m = train_or_load("duffing_mlp_$(round(τ / TDUF))T", () -> train_flowmap(mlp_flowmap(X, Y, τ; width = 128, depth = 4), X, Y;
                          steps = 30000, batch = 512, lr = 2e-3, rng = rng, log = LOG, eval_every = 3000)[1])
        m = to64(m)
        Xte = X[:, end-999:end]; Yte = Y[:, end-999:end]     # (last ICs' pairs; trained-on overlap is small but not zero)
        x0 = [0.5, 0.0]; nit = round(Int, 6000 * TDUF / τ)
        Aref = rollout(stepref(τ), x0, nit; τ = τ)[:, 101:end]
        Href = hist2d(Aref, xr, yr; nb = 40)
        p = scatter(Aref[1, :], Aref[2, :]; ms = 0.8, msw = 0, color = :black, label = "Vern9 1e-12", xlabel = "x", ylabel = "v",
                    title = "Duffing stroboscopic attractor, stride $(round(Int, τ / TDUF))T")
        for (nm, f) in (("ref", stepref(τ)), ("ref, IC 2", stepref(τ)), ("MLP", step_map(m)), ("RK4 h=T/20", rk4f(τ, TDUF / 20)),
                        ("RK4 h=T/100", rk4f(τ, TDUF / 100)))
            # "ref, IC 2": exact map from another initial condition = sampling-noise floor of the histogram distance
            A = rollout(f, nm == "ref, IC 2" ? [-0.7, 0.4] : x0, nit; τ = τ, maxabs = 10)[:, 101:end]
            e1 = startswith(nm, "ref") ? 0.0 : onestep_error(f, Xte, Yte).rel_state
            l1 = hist_l1(hist2d(A, xr, yr; nb = 40), Href)
            λ = lyapunov_map(f, x0, 2000; τ = τ, transient = 50)
            hz = horizon(rollout(f, x0, 200; τ = τ), rollout(stepref(τ), x0, 200; τ = τ), τ; tol = 0.1)
            c = timeit(() -> f(x0), 20) / τ * 1e6
            tab(@sprintf("| %dT | %-11s | %.2e | %.3f | %.4f | %.1f | %.1f |", round(Int, τ / TDUF), nm, e1, l1, λ, hz, c))
            nm == "MLP" && scatter!(p, A[1, :], A[2, :]; ms = 0.8, msw = 0, alpha = 0.5, label = "learned MLP")
        end
        png(p, "duffing_attractor_$(round(Int, τ / TDUF))T.png")
    end
end

# ============================================================================ XPPAUT
const XDIR = joinpath(OUT, "xpp"); const XCASES = joinpath(XDIR, "cases"); const XOUT = joinpath(XDIR, "out")
const XHOST = "10.0.0.102"
# methods: (tag, meth, dt, nout, extra)
const XMETH = [("rk4_1e-3", "rk4", 0.001, 100, ""), ("rk4_5e-2", "rk4", 0.05, 2, ""), ("rk4_1e-1", "rk4", 0.1, 1, ""),
               ("euler_1e-3", "euler", 0.001, 100, ""), ("modeuler_1e-2", "modeuler", 0.01, 10, ""),
               ("5dp_1e-6", "5dp", 0.1, 1, "tol=1e-6,atol=1e-6"), ("5dp_1e-10", "5dp", 0.1, 1, "tol=1e-10,atol=1e-10"),
               ("83dp_1e-10", "83dp", 0.1, 1, "tol=1e-10,atol=1e-10"), ("qualrk_1e-8", "qualrk", 0.1, 1, "tol=1e-8,atol=1e-8"),
               ("cvode_1e-6", "cvode", 0.1, 1, "tol=1e-6,atol=1e-6"), ("cvode_1e-10", "cvode", 0.1, 1, "tol=1e-10,atol=1e-10"),
               ("stiff_1e-8", "stiff", 0.1, 1, "tol=1e-8,atol=1e-8"), ("rosen_1e-8", "rosen", 0.1, 1, "tol=1e-8,atol=1e-8"),
               ("gear_1e-8", "gear", 0.1, 1, "tol=1e-8,atol=1e-8"), ("adams_1e-2", "adams", 0.01, 10, ""),
               ("symp_1e-2", "symp", 0.01, 10, ""), ("symp_1e-1", "symp", 0.1, 1, ""),
               ("2rb_1e-8", "2rb", 0.1, 1, "tol=1e-8,atol=1e-8"), ("ymp_1e-2", "ymp", 0.01, 10, ""), ("ymp_1e-1", "ymp", 0.1, 1, ""),
               ("backeul_1e-3", "backeul", 0.001, 100, "")]
# XPPAUT 8.0 selects METH by the FIRST LETTER of the value (checked: symp/symplectic/sxyz -> stiff, rosen/rosenbrock ->
# rk4 = 'rungekutta'); the symplectic and Rosenbrock integrators are 'ymp' and '2rb'.
const XNOTE = Dict("rosen_1e-8" => "meth=rosen parsed as rk4 (dt=0.1)", "symp_1e-2" => "meth=symp parsed as stiff",
                   "symp_1e-1" => "meth=symp parsed as stiff", "ymp_1e-2" => "true symplectic", "ymp_1e-1" => "true symplectic")
# cases: (name, body, total, kind, x0, param)
function xpp_cases()
    kink(v, W0) = """param v=$v, b=$(KB), s=$(KS)
dE/dt = W
dW/dt = (2*E*v^2*W^2 + b*v^2*W^2 - E*(1/v^2 - s - (b/2)*E - E^2/3))/(1 - v^2 - b*v^2*E - v^2*E^2)
E(0)=0.0
W(0)=$W0
"""
    hh(x0) = """x'=px
px'=-x-2*x*y
y'=py
py'=-y-x^2+y^2
x(0)=$(x0[1])
px(0)=$(x0[3])
y(0)=$(x0[2])
py(0)=$(x0[4])
"""
    duff = """x'=v
v'=-0.3*v+x-x^3+0.5*cos(1.2*t)
x(0)=0.5
v(0)=0.0
"""
    [("kink_v040_W001", kink(0.4, 0.01), 20.0, :kink, [0.0, 0.01], 0.4),
     ("kink_v05659_W001", kink(0.5659, 0.01), 20.0, :kink, [0.0, 0.01], 0.5659),
     ("kink_v060_W001", kink(0.6, 0.01), 20.0, :kink, [0.0, 0.01], 0.6),
     ("kink_v065_W001", kink(0.65, 0.01), 20.0, :kink, [0.0, 0.01], 0.65),
     ("kink_v05659_W03", kink(0.5659, 0.3), 200.0, :kink, [0.0, 0.3], 0.5659),
     ("kink_v05659_W055", kink(0.5659, 0.55), 200.0, :kink, [0.0, 0.55], 0.5659),
     ("hh_reg", hh(hh_ic(1 / 12, 0.1, 0.0)), 500.0, :hh, hh_ic(1 / 12, 0.1, 0.0), nothing),
     ("hh_chaos", hh(hh_ic(0.15, 0.1, 0.1)), 500.0, :hh, hh_ic(0.15, 0.1, 0.1), nothing),
     ("duffing", duff, 500.0, :duffing, [0.5, 0.0], nothing)]
end
function sec_xppgen()
    mkpath(XCASES)
    n = 0
    for (name, body, total, kind, x0, par) in xpp_cases(), (tag, meth, dt, nout, extra) in XMETH
        meth in ("symp", "ymp") && kind !== :hh && continue   # XPP's symplectic method assumes x'=y, y'=F(x) pairs
        opts = "total=$total,dt=$dt,nout=$nout,meth=$meth,maxstor=2000000,bounds=1e6" * (isempty(extra) ? "" : "," * extra)
        open(joinpath(XCASES, "$(name)__$(tag).ode"), "w") do io
            println(io, "# $name with XPPAUT method $tag (generated by scripts/70_forcefree.jl xppgen)")
            print(io, body); println(io, "@ $opts"); println(io, "done")
        end
        n += 1
    end
    say("wrote $n case files to $XCASES")
end
function sec_xpprun()
    mkpath(XOUT)
    rd = "forcefree_xpp/run"
    run(pipeline(`tar czf - -C $XDIR cases`, `ssh -o BatchMode=yes $XHOST "rm -rf ~/$rd && mkdir -p ~/$rd && tar xzf - -C ~/$rd"`))
    cmd = "cd ~/$rd/cases && ls *.ode | xargs -P 16 -I{} sh -c 'b=\$(basename {} .ode); timeout 900 ~/bin/xppaut {} -silent -outfile \$b.dat > \$b.log 2>&1'; ls *.dat | wc -l"
    t = @elapsed run(`ssh -o BatchMode=yes $XHOST $cmd`)
    run(pipeline(`ssh -o BatchMode=yes $XHOST "cd ~/$rd/cases && tar czf - *.dat *.log"`, `tar xzf - -C $XOUT`))
    say(@sprintf("XPPAUT 8.0 (native, %s): %d outputs in %.0fs", XHOST, length(filter(endswith(".dat"), readdir(XOUT))), t))
end

"high-accuracy reference at times ts for a case"
function xpp_reference(kind, x0, par, ts)
    if kind === :kink
        sol = solve(ODEProblem(kink_rhs_v!, x0, (0.0, ts[end]), par), Vern9(); reltol = 1e-14, abstol = 1e-14, saveat = ts,
                    maxiters = 10^8, callback = ContinuousCallback((u, t, i) -> kink_D(u[1], par) - 1e-6, terminate!))
        return sol.t, reduce(hcat, sol.u)
    elseif kind === :duffing
        sol = solve(ODEProblem(duffing!, x0, (0.0, ts[end])), Vern9(); reltol = 1e-14, abstol = 1e-14, saveat = ts, maxiters = 10^8)
        return sol.t, reduce(hcat, sol.u)
    else
        I = SepIntegrator(hh_force!, 2, 1e-3); x = copy(x0); U = zeros(4, length(ts)); U[:, 1] = x
        for k in 2:length(ts); advance!(I, x, ts[k] - ts[k-1]); U[:, k] = x; end
        return ts, U
    end
end
function sec_xppcmp()
    tab("\n## XPPAUT 8.0 vs high-accuracy Julia reference (Vern9 1e-14; HH: Yoshida-8 h=1e-3), output grid Δ=0.1")
    tab("| case | XPP method | t_end | err@t=10 | max err (t≤t_end) | invariant drift (rel) | t(|err|>1e-2) | note |")
    float32floor = Float64[]
    summary = Dict{String, Any}()
    for (name, body, total, kind, x0, par) in xpp_cases()
        inv = kind === :kink ? (x -> kink_I(x, par)) : kind === :hh ? hh_H : nothing
        for (tag, meth, dt, nout, extra) in XMETH
            f = joinpath(XOUT, "$(name)__$(tag).dat"); isfile(f) || continue
            D = try readdlm(f) catch; continue end
            size(D, 1) < 2 && continue
            t = D[:, 1]
            # reference at XPP's own output times (XPP stores t in float32; stiff/adaptive methods ignore nout)
            ts = Float64.(t); ts[1] = 0.0
            tr, U = xpp_reference(kind, x0, par, ts)
            # XPP columns: t then variables in declaration order; HH declared x,px,y,py -> reorder to [x,y,px,py]
            Xx = kind === :hh ? D[:, [2, 4, 3, 5]]' : D[:, 2:3]'
            nn = min(length(t), length(tr))
            idx = 1:nn
            err = [norm(Xx[:, k] .- U[:, k]) for k in idx]
            maxt = maximum(abs.(t[idx] .- tr[idx]))
            k10 = findfirst(>=(10.0 - 1e-4), t); e10 = k10 === nothing ? NaN : err[k10]
            div = findfirst(>(1e-2), err); tdiv = div === nothing ? Inf : t[div]
            dI = inv === nothing ? NaN : maximum(abs, [inv(Xx[:, k]) for k in idx] .- inv(x0)) / abs(inv(x0))
            tab(@sprintf("| %-17s | %-13s | %6.1f | %.2e | %.2e | %.2e | %s | %s |", name, tag, t[end], e10, maximum(err), dI,
                         isinf(tdiv) ? "never" : @sprintf("%.1f", tdiv), get(XNOTE, tag, "") * (nout_ignored ? " (nout ignored: output every dt)" : "")))
            nout_ignored = length(t) > round(Int, total / (dt * nout)) + 2
            summary["$(name)__$(tag)"] = (; e10, maxerr = maximum(err), dI, tdiv, tend = t[end])
            tag == "83dp_1e-10" && push!(float32floor, maximum(err[1:min(nn, 101)]) / max(1e-30, maximum(abs, U[:, 1:min(nn, 101)])))
            tag == "83dp_1e-10" && push!(float32floor, maximum(abs.(D[2:min(end, 101), 1] .- round.(D[2:min(end, 101), 1]; digits = 1))))
        end
    end
    say(@sprintf("float32 storage floor: XPP 83dp(1e-10) (rel. state error over t≤10, max |t - nominal grid|) per case = %s",
                 join((@sprintf("%.1e", x) for x in float32floor), ", ")))
    # learned maps on the same cases (from hh / kink / duffing sections)
    tab("\n## Learned force-free maps on the XPPAUT cases (invariant / statistics consistency, not pointwise accuracy)")
    tab("| case | map | stride | max|Δinvariant|/inv0 over run | err@t≈10 | t(|err|>1e-2) |")
    for (name, body, total, kind, x0, par) in xpp_cases()
        cands = kind === :kink ? (par == KV ? [("kink_mlp_0.5", 0.5), ("kink_mlp_2.0", 2.0)] : []) :
                kind === :hh ? [("hh_mlp_0.4", 0.4), ("hh_symp_0.4", 0.4), ("hh_mlp_1.6", 1.6), ("hh_symp_1.6", 1.6)] :
                [("duffing_mlp_1.0T", TDUF)]
        for (mn, τ) in cands
            isfile(joinpath(MODELS, mn * ".jld2")) || continue
            m = to64(loadmodel(mn)); n = round(Int, total / τ)
            trm = rollout(step_map(m), x0, n; τ = τ, maxabs = 10)
            ts = collect((0:size(trm, 2)-1) .* τ)
            _, U = xpp_reference(kind, x0, par, ts)
            nn = min(size(U, 2), size(trm, 2))
            err = [norm(trm[:, k] .- U[:, k]) for k in 1:nn]
            inv = kind === :kink ? (x -> kink_I(x, par)) : kind === :hh ? hh_H : nothing
            dI = inv === nothing ? NaN : maximum(abs, [inv(trm[:, k]) for k in 1:nn] .- inv(x0)) / abs(inv(x0))
            k10 = clamp(round(Int, 10 / τ) + 1, 1, nn); div = findfirst(>(1e-2), err)
            tab(@sprintf("| %-17s | %-12s | %.3f | %.2e | %.2e | %s |", name, mn, τ, dI, err[k10],
                         div === nothing ? "never" : @sprintf("%.1f", ts[div])))
        end
    end
end

# ============================================================================ SHG (χ2 coupled modes)
# canonical real coordinates: b1 = √2 a1, b2 = a2;  x = [Re b1, Re b2, Im b1, Im b2]
const SHG_Γ = 1.0; const SHG_Δk = 0.5
shg_a(x) = ((x[1] + im * x[3]) / sqrt(2), x[2] + im * x[4])
shg_x(a1, a2) = [sqrt(2) * real(a1), real(a2), sqrt(2) * imag(a1), imag(a2)]
shg_P(x) = ((a1, a2) = shg_a(x); abs2(a1) + abs2(a2))
shg_H(x) = ((a1, a2) = shg_a(x); SHG_Δk * abs2(a2) + 2SHG_Γ * real(a1^2 * conj(a2)))
"reference: nlse.jl SplitStep (RK4IP) with a single (CW) time bin, D = [0, iΔk]"
mutable struct SHGInt
    ss::Any; dz::Float64; t::Float64; nstep::Int
end
function SHGInt(dz; scheme = :rk4ip)
    g = TimeGrid(1, 1.0)
    SHGInt(SplitStep(zeros(ComplexF64, 1, 2), reshape(ComplexF64[0, im * SHG_Δk], 1, 2), SHGModel(SHG_Γ, :none, Inf), dz;
                     dt = g.dt, scheme = scheme), dz, 0.0, 0)
end
ForceFree.reset!(I::SHGInt) = (I.t = 0.0; I)
function ForceFree.advance!(I::SHGInt, x::AbstractVector, Δz)
    a1, a2 = shg_a(x); I.ss.A[1, 1] = a1; I.ss.A[1, 2] = a2; I.ss.z = 0.0
    n = max(1, round(Int, Δz / I.dz)); set_dz!(I.ss, Δz / n)
    for _ in 1:n; nlse_step!(I.ss); end
    I.nstep += n; I.t += Δz
    x .= shg_x(I.ss.A[1, 1], I.ss.A[1, 2])
end
function shg_rhs!(du, u, p, z)
    a1, a2 = shg_a(u)
    d1 = im * SHG_Γ * a2 * conj(a1); d2 = im * SHG_Δk * a2 + im * SHG_Γ * a1^2
    du .= shg_x(d1, d2); nothing
end
function sec_shg()
    rng = MersenneTwister(14)
    I = SHGInt(0.01)
    x0 = shg_x(1.0 + 0im, 0.0im); xa = advance!(I, copy(x0), 20.0)
    xb = advance!(ODEIntegrator(shg_rhs!, 4), copy(x0), 20.0)
    say(@sprintf("ground truth: nlse.jl RK4IP dz=0.01 vs Vern9(1e-13) at z=20: |Δx| = %.2e; ΔP = %.1e, ΔH = %.1e", norm(xa - xb),
                 shg_P(xa) - shg_P(x0), shg_H(xa) - shg_H(x0)))
    ic() = (r1 = sqrt(0.2 + 1.3rand(rng)); r2 = sqrt(0.5rand(rng)); shg_x(r1 * cis(2π * rand(rng)), r2 * cis(2π * rand(rng))))
    hc = 0.01; τs = [16hc, 64hc]
    t = @elapsed P = sample_pairs(I, [ic() for _ in 1:600], τs; interval = 1.0, norigins = 30, reverse = revqp)
    Pte = sample_pairs(I, [ic() for _ in 1:40], τs; interval = 1.0, norigins = 20)
    say(@sprintf("data: 600 ICs (|a1|²∈[0.2,1.5], |a2|²∈[0,0.5]), %d pairs/stride, %.1fs", size(P[τs[1]][1], 2), t))
    tab("\n## χ2 SHG coupled-mode ODE (Γ=1, Δk=0.5): learned z-stride maps vs nlse.jl RK4IP (dz=0.01)")
    tab("| Δz (×dz_RK4IP) | method | 1-step err(x) | max|ΔP|/P z=500 (Manley–Rowe) | max|ΔH| z=500 | conversion err max||a2|²-ref| z≤50 | horizon (|Δx|>0.1) | cost µs/unit z |")
    x0 = shg_x(1.0 + 0im, 0.05 + 0im)
    for τ in τs
        X, Y = P[τ]; Xte, Yte = Pte[τ]
        m = train_or_load("shg_mlp_$τ", () -> train_flowmap(mlp_flowmap(X, Y, τ; width = 128, depth = 4), X, Y; steps = 30000,
                          batch = 512, lr = 2e-3, rng = rng, log = LOG, eval_every = 3000)[1])
        s = train_or_load("shg_symp_$τ", () -> train_flowmap(symp_flowmap(X, Y, τ; n = 2, width = 64, nlayers = 12), X, Y;
                          steps = 30000, batch = 512, lr = 2e-3, rng = rng, log = LOG, eval_every = 3000)[1])
        Ir = SHGInt(hc); ref = x -> advance!(Ir, copy(x), τ)
        Is = SHGInt(hc; scheme = :ssfm); ssfmτ = x -> advance!(Is, copy(x), τ)
        Iτ = SHGInt(τ); rk4ipτ = x -> advance!(Iτ, copy(x), τ)
        n = round(Int, 500 / τ); n50 = round(Int, 50 / τ)
        trr = rollout(ref, x0, n; τ = τ)
        p = plot(xlabel = "z", ylabel = "|a2|²", title = "SHG conversion, Δz=$τ", legend = :bottomright)
        plot!(p, (0:n50) .* τ, [abs2(shg_a(c)[2]) for c in eachcol(trr[:, 1:n50+1])]; lw = 2, color = :black, label = "RK4IP dz=0.01")
        for (nm, f) in (("RK4IP dz=.01", ref), ("MLP", step_map(to64(m))), ("SympNet", step_map(to64(s))),
                        ("SSFM dz=Δz", ssfmτ), ("RK4IP dz=Δz", rk4ipτ))
            tr = rollout(f, x0, n; τ = τ, maxabs = 10)
            e1 = nm == "RK4IP dz=.01" ? 0.0 : onestep_error(f, Xte[:, 1:min(end, 1000)], Yte[:, 1:min(end, 1000)]).rel_state
            dP = maximum(abs, [shg_P(c) for c in eachcol(tr)] .- shg_P(x0)) / shg_P(x0)
            dH = maximum(abs, [shg_H(c) for c in eachcol(tr)] .- shg_H(x0))
            k = min(n50 + 1, size(tr, 2))
            ce = maximum(abs, [abs2(shg_a(tr[:, j])[2]) - abs2(shg_a(trr[:, j])[2]) for j in 1:k])
            hz = horizon(tr, trr, τ; tol = 0.1)
            c = timeit(() -> f(x0), 50) / τ * 1e6
            tab(@sprintf("| %.2f (%d×) | %-12s | %.2e | %.2e | %.2e | %.2e | %.1f | %.1f |", τ, round(Int, τ / hc), nm, e1, dP, dH, ce, hz, c))
            nm in ("MLP", "SympNet", "SSFM dz=Δz") && plot!(p, (0:k-1) .* τ, [abs2(shg_a(tr[:, j])[2]) for j in 1:k]; label = nm, ls = :dash)
        end
        png(p, "shg_conversion_dz$(τ).png")
    end
end

# ============================================================================ IKEDA (CW Kerr ring)
# E_{n+1} = √(1-R) Ein + √R e^{iφ0} Kerr_L(E_n);  √(1-R)Ein = 1.5, √R = 0.7, φ0 = -0.4: chaotic (λ1 ≈ 0.28/trip)
const IK = (Ein = 1.5 / sqrt(0.51), R = 0.49, φ0 = -0.4, γL = 1.0)
mutable struct IkedaInt
    ss::Any; t::Float64
end
function IkedaInt()
    g = TimeGrid(1, 1.0)
    IkedaInt(SplitStep(zeros(ComplexF64, 1), zeros(ComplexF64, 1), KerrModel(g, IK.γL), 1.0; dt = g.dt, scheme = :ssfm), 0.0)
end
ForceFree.reset!(I::IkedaInt) = (I.t = 0.0; I)
function ForceFree.advance!(I::IkedaInt, x::AbstractVector, k)
    E = x[1] + im * x[2]
    for _ in 1:round(Int, k)
        I.ss.A[1, 1] = E; I.ss.z = 0.0; nlse_step!(I.ss)           # exact SPM over the ring fibre (D = 0)
        E = sqrt(1 - IK.R) * IK.Ein + sqrt(IK.R) * cis(IK.φ0) * I.ss.A[1, 1]
    end
    I.t += k; x[1] = real(E); x[2] = imag(E); x
end
function sec_ikeda()
    rng = MersenneTwister(15)
    I = IkedaInt()
    ex = advance!(I, [0.3, 0.2], 1)
    E0 = 0.3 + 0.2im; En = sqrt(1 - IK.R) * IK.Ein + sqrt(IK.R) * E0 * cis(IK.γL * abs2(E0))
    say(@sprintf("check: nlse.jl Kerr round trip vs closed form |Δ| = %.1e", abs(ex[1] + im * ex[2] - En)))
    one = x -> advance!(IkedaInt(), copy(x), 1)
    λ1 = lyapunov_map(one, [0.5, 0.0], 20000; τ = 1, transient = 100)
    say(@sprintf("Ikeda Kerr ring (Ein=%.2f, R=%.2f, φ0=%.2f): λ1 = %.4f per round trip", IK.Ein, IK.R, IK.φ0, λ1))
    ks = [2, 4]
    Aref1 = rollout(one, [0.5, 0.0], 100000; τ = 1)[:, 1001:end]
    x0s = [Aref1[:, rand(rng, 1:size(Aref1, 2))] .+ 0.3 .* randn(rng, 2) for _ in 1:800]     # ICs near the attractor
    P = sample_pairs(I, x0s, ks; interval = 4, norigins = 40)
    tab("\n## CW Kerr ring (Ikeda map via nlse.jl SPM, √(1-R)Ein=1.5, √R=0.7, φ0=-0.4): learned k-round-trip maps (λ1 = $(round(λ1; digits = 4)) per trip)")
    tab("| k trips | method | 1-step err(x) | attractor hist L1 | λ1 per trip | horizon trips (|Δ|>0.1) | cost µs/trip |")
    xr = extrema(Aref1[1, :]) .+ (-0.1, 0.1); yr = extrema(Aref1[2, :]) .+ (-0.1, 0.1)
    for k in ks
        X, Y = P[k]
        m = train_or_load("ikeda_mlp_$k", () -> train_flowmap(mlp_flowmap(X, Y, k; width = 128, depth = 5), X, Y; steps = 40000,
                          batch = 512, lr = 2e-3, rng = rng, log = LOG, eval_every = 4000)[1])
        m = to64(m)
        refk = x -> advance!(IkedaInt(), copy(x), k)
        Aref = rollout(refk, [0.5, 0.0], 100000 ÷ k; τ = k)[:, 1001:end]; Href = hist2d(Aref, xr, yr; nb = 50)
        p = scatter(Aref[1, :], Aref[2, :]; ms = 0.6, msw = 0, color = :black, label = "exact", title = "Kerr-ring attractor, k=$k")
        for (nm, f) in (("exact", refk), ("exact IC2", refk), ("MLP", step_map(m)))
            A = rollout(f, nm == "exact IC2" ? [1.0, 1.0] : [0.5, 0.0], 100000 ÷ k; τ = k, maxabs = 20)[:, 1001:end]
            e1 = startswith(nm, "exact") ? 0.0 : onestep_error(f, X[:, end-999:end], Y[:, end-999:end]).rel_state
            λ = lyapunov_map(f, [0.5, 0.0], 5000; τ = k, transient = 100)
            hz = horizon(rollout(f, [0.5, 0.0], 100; τ = k), rollout(refk, [0.5, 0.0], 100; τ = k), k; tol = 0.1)
            c = timeit(() -> f([0.5, 0.0]), 200) / k * 1e6
            tab(@sprintf("| %d | %-5s | %.2e | %.3f | %.4f | %.0f | %.2f |", k, nm, e1, hist_l1(hist2d(A, xr, yr; nb = 50), Href), λ, hz, c))
            nm == "MLP" && scatter!(p, A[1, :], A[2, :]; ms = 0.6, msw = 0, alpha = 0.5, label = "learned")
        end
        png(p, "ikeda_attractor_k$k.png")
    end
end

# ============================================================================ NLSE (N = 128)
const NN = 128; const NTW = 32.0
const NG = TimeGrid(NN, NTW)
const ND = ComplexF64.(-im .* NG.Ω .^ 2 ./ 2)              # β2 = -1 (anomalous), γ = 1: soliton units
nl_x(A) = [real(A); imag(A)]
nl_A(x) = complex.(x[1:NN], x[NN+1:2NN])
nl_P(x) = sum(abs2, nl_A(x)) * NG.dt
function nl_H(x)
    A = nl_A(x); dA = ifft(-im .* NG.Ω .* fft(A))   # ∂_T with the Agrawal sign convention
    sum(0.5 .* abs2.(dA) .- 0.5 .* abs2.(A) .^ 2) * NG.dt
end
mutable struct NLSEInt
    ss::Any; dz::Float64; t::Float64; nstep::Int
end
NLSEInt(dz; scheme = :rk4ip) = NLSEInt(SplitStep(zeros(ComplexF64, NN), ND, KerrModel(NG, 1.0), dz; dt = NG.dt, scheme = scheme), dz, 0.0, 0)
ForceFree.reset!(I::NLSEInt) = (I.t = 0.0; I)
function ForceFree.advance!(I::NLSEInt, x::AbstractVector, Δz)
    I.ss.A[:, 1] .= nl_A(x); n = max(1, round(Int, Δz / I.dz)); set_dz!(I.ss, Δz / n)
    for _ in 1:n; nlse_step!(I.ss); end
    I.nstep += n; I.t += Δz; x .= nl_x(I.ss.A[:, 1])
end
function nl_ic(rng)
    A = zeros(ComplexF64, NN)
    for _ in 1:rand(rng, 1:2)
        η = 0.6 + 0.9rand(rng); T0 = -10 + 20rand(rng); v = -1 + 2rand(rng)
        @. A += η * sech(η * (NG.t - T0)) * cis(v * NG.t + 2π * rand(rng))
    end
    A .+= 0.02 .* (randn(rng, NN) .+ im .* randn(rng, NN)) .* exp.(-(NG.Ω ./ 4) .^ 2)[sortperm(sortperm(NG.Ω))] # weak noise
    nl_x(A)
end
function phase_aug(rng, X, Y)
    θ = 2π .* rand(rng, Float32, 1, size(X, 2)); c = cos.(θ); s = sin.(θ)
    rot(Z) = vcat(c .* Z[1:NN, :] .- s .* Z[NN+1:end, :], s .* Z[1:NN, :] .+ c .* Z[NN+1:end, :])
    rot(X), rot(Y)
end
const NHC = 0.01; const NTAUS = [16NHC, 64NHC]
nlfile() = joinpath(MODELS, "nlse_data.jld2")
revc(x) = [x[1:NN]; -x[NN+1:end]]                      # A -> conj(A): NLSE time reversal
function sec_nlse_data()
    rng = MersenneTwister(16)
    Iref = NLSEInt(1e-3)
    x0 = nl_ic(rng)
    xa = advance!(NLSEInt(1e-3), copy(x0), 5.0); xb = advance!(NLSEInt(1e-4), copy(x0), 5.0)
    xs = advance!(NLSEInt(NHC; scheme = :ssfm), copy(x0), 5.0)
    say(@sprintf("ground truth check (z=5): RK4IP dz=1e-3 vs 1e-4 rel %.1e; SSFM dz=%.2f vs ref rel %.1e", norm(xa - xb) / norm(xb), NHC,
                 norm(xs - xb) / norm(xb)))
    t = @elapsed P = sample_pairs(Iref, [nl_ic(rng) for _ in 1:400], NTAUS; interval = 1.0, norigins = 20, reverse = revc)
    Pte = sample_pairs(Iref, [nl_ic(rng) for _ in 1:20], NTAUS; interval = 1.0, norigins = 10)
    say(@sprintf("data: 400 random 1-2 soliton-like fields, %d pairs/stride, %.0fs", size(P[NTAUS[1]][1], 2), t))
    JLD2.jldsave(nlfile(); P = P, Pte = Pte)
end
function sec_nlse_train()
    τ = NTAUS[length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 1]
    dev, dn = getdev(length(ARGS) >= 3 ? ARGS[3] : "cpu")
    steps = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 12000
    rng = MersenneTwister(161)
    X, Y = JLD2.load(nlfile(), "P")[τ]
    fm = cnn_flowmap(X, Y, τ; N = NN, channels = 48, depth = 8, k = 5)
    say("-- Δz=$τ: periodic CNN, $(nparams(fm)) parameters, device $dn, $steps steps")
    t = @elapsed m, v, _ = train_flowmap(fm, X, Y; steps = steps, batch = 64, lr = 1e-3, aug = phase_aug, rng = rng, log = LOG,
                                         eval_every = max(1, steps ÷ 20), dev = dev, maxtime = parse(Float64, get(ENV, "FF_MAXTIME", "1150")))
    say(@sprintf("trained in %.0fs, best val %.4f", t, v))
    savemodel("nlse_cnn_$τ", m)
end
function sec_nlse()
    D = JLD2.load(nlfile()); Pte = D["Pte"]
    tab("\n## NLSE (N=128 modes, T∈[-16,16), β2=-1, γ=1): learned periodic-CNN z-stride map vs SSFM / RK4IP")
    tab("| Δz (×dz_SSFM) | method | 1-step rel err | rel L2 err z=5 | z=20 | max|ΔP|/P z=50 | max|ΔH|/|H| z=50 | cost µs/unit z |")
    tests = [nl_ic(MersenneTwister(100 + j)) for j in 1:6]
    for τ in NTAUS
        isfile(joinpath(MODELS, "nlse_cnn_$τ.jld2")) || continue
        Xte, Yte = Pte[τ]
        m = loadmodel("nlse_cnn_$τ")
        ref = (I = NLSEInt(1e-3); x -> advance!(I, copy(x), τ))
        meths = (("RK4IP dz=1e-3", ref), ("CNN map", step_map(m)), ("SSFM dz=.01", (I = NLSEInt(NHC; scheme = :ssfm); x -> advance!(I, copy(x), τ))),
                 ("SSFM dz=Δz", (I = NLSEInt(τ; scheme = :ssfm); x -> advance!(I, copy(x), τ))),
                 ("RK4IP dz=Δz", (I = NLSEInt(τ); x -> advance!(I, copy(x), τ))))
        n = round(Int, 50 / τ); k5 = round(Int, 5 / τ) + 1; k20 = round(Int, 20 / τ) + 1
        refs = [rollout(ref, x, n; τ = τ) for x in tests]
        p = plot(xlabel = "z", ylabel = "rel. L2 error", yscale = :log10, title = "NLSE learned map error growth, Δz=$τ", legend = :bottomright)
        for (nm, f) in meths
            trs = [rollout(f, x, n; τ = τ, maxabs = 50) for x in tests]
            e1 = nm == "RK4IP dz=1e-3" ? 0.0 : onestep_error(f, Xte[:, 1:200], Yte[:, 1:200]).rel_state
            relerr(k) = mean(size(tr, 2) >= k ? norm(tr[:, k] - r[:, k]) / norm(r[:, k]) : NaN for (tr, r) in zip(trs, refs))
            dP = maximum(maximum(abs, [nl_P(c) for c in eachcol(tr)] .- nl_P(tr[:, 1])) / nl_P(tr[:, 1]) for tr in trs)
            dH = maximum(maximum(abs, [nl_H(c) for c in eachcol(tr[:, 1:10:end])] .- nl_H(tr[:, 1])) / abs(nl_H(tr[:, 1])) for tr in trs)
            c = timeit(() -> f(tests[1]), 5) / τ * 1e6
            tab(@sprintf("| %.2f (%d×) | %-13s | %.2e | %.2e | %.2e | %.2e | %.2e | %.0f |", τ, round(Int, τ / NHC), nm, e1, relerr(k5),
                         relerr(k20), dP, dH, c))
            if nm != "RK4IP dz=1e-3"
                tr = trs[1]; kk = min(size(tr, 2), n + 1)
                plot!(p, (1:kk-1) .* τ, [norm(tr[:, k] - refs[1][:, k]) / norm(refs[1][:, k]) for k in 2:kk] .+ 1e-16; label = nm)
            end
        end
        png(p, "nlse_error_dz$(τ).png")
    end
end

# ============================================================================ LENNARD-JONES
const LJN = 256; const LJρ = 0.8442; const LJdt = 0.002
const LJSYS = LJm.System(LJN, LJρ, repeat([1, 2], LJN ÷ 2), [1.0, 4.0])
const LJSTRIDES = [8, 16, 32]
ljfile() = joinpath(MODELS, "lj_data.jld2")
function sec_lj_data2()
    # Per-stride pair lists (x, y) plus reversed (R y, R x); stored as Float32 to keep the file small.
    rng = MersenneTwister(17); sys = LJSYS
    Ts = [0.8, 1.0, 1.2, 1.5]; nrep = 3; neq = 5000; nint = 50; norig = 200
    X0 = Dict(k => Vector{Vector{Float32}}() for k in LJSTRIDES); Y0 = Dict(k => Vector{Vector{Float32}}() for k in LJSTRIDES)
    F = zeros(3, LJN); traj = 0
    t = @elapsed for T in Ts, r in 1:nrep
        traj += 1
        X, P = LJm.init_state(sys, T; rng = rng); LJm.forces!(F, X, sys)
        LJm.vv!(X, P, F, sys, LJdt, neq; γ = 1.0, kT = T, rng = rng)
        e0 = LJm.energy(LJm.pack(X, P, sys), sys)
        for o in 1:norig
            x = LJm.pack(X, P, sys)
            Xc = copy(X); Pc = copy(P); Fc = copy(F); done = 0
            for k in LJSTRIDES
                LJm.vv!(Xc, Pc, Fc, sys, LJdt, k - done); done = k
                y = LJm.pack(Xc, Pc, sys)
                push!(X0[k], Float32.(x)); push!(Y0[k], Float32.(y))
                push!(X0[k], Float32.(revqp(y))); push!(Y0[k], Float32.(revqp(x)))   # revqp flips the p half = (q̃, -p̃)
            end
            LJm.vv!(X, P, F, sys, LJdt, nint)
        end
        e1 = LJm.energy(LJm.pack(X, P, sys), sys)
        say(@sprintf("  traj %2d T=%.2f: NVE drift over %d steps %.2e /atom, T_kin=%.3f", traj, T, norig * nint, e1 - e0, mean(abs2, P)))
    end
    JLD2.jldsave(ljfile(); X = X0, Y = Y0, strides = LJSTRIDES, ntraj = traj)
    say(@sprintf("LJ data: %d trajectories × %d origins × 2 (time-reversed); %.0fs", traj, norig, t))
end
function sec_lj_train()
    k = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 16
    devname = length(ARGS) >= 3 ? ARGS[3] : "cpu"
    steps = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 6000
    dev, devname = getdev(devname)
    rng = MersenneTwister(18 + k); sys = LJSYS; τ = k * LJdt
    D = JLD2.load(ljfile()); xs = [Float64.(x) for x in D["X"][k]]; ys = [Float64.(y) for y in D["Y"][k]]
    M = length(xs); perm = randperm(rng, M); nv = 64
    iv = perm[1:nv]; it = perm[nv+1:end]
    sq, sp, ps = LJm.target_scales(xs[it[1:min(end, 2000)]], ys[it[1:min(end, 2000)]], sys, τ, 2)
    say(@sprintf("stride %d×dt = %.3f: %d train / %d val pairs; per-species RMS: Δq-res %s, Δp %s, p %.3f", k, τ, length(it), nv,
                 string(round.(sq; sigdigits = 3)), string(round.(sp; sigdigits = 3)), ps))
    model = LJm.PairGNN(; ns = 2, τ = τ, sq = sq, sp = sp, ps = ps, rc = 2.2, H = 48, nlayer = 2)
    resume = isfile(joinpath(MODELS, "lj_gnn_$k.jld2")) && get(ENV, "FF_RETRAIN", "0") != "1"
    lr = 1e-3
    if resume                         # continue from the saved best model with a smaller learning rate
        model = loadmodel("lj_gnn_$k"); lr = 3e-4; say("resuming from saved lj_gnn_$k (lr $lr)")
    end
    maxtime = parse(Float64, get(ENV, "FF_MAXTIME", "1150"))
    say("PairGNN parameters: ", nparams(model), "   device: ", devname, "   time budget ", maxtime, " s")
    model = dev(model)
    getb(idx) = LJm.make_batch(model, xs[it[idx]], ys[it[idx]], sys; dev = dev)
    vb = [LJm.make_batch(model, xs[iv[r]], ys[iv[r]], sys; dev = dev) for r in Iterators.partition(1:nv, 8)]
    bs = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 8
    t = @elapsed best, v, hist = fit!(model, LJm.gnn_loss, length(it), getb, vb; steps = steps, batch = bs, lr = lr, rng = rng,
                                      log = LOG, eval_every = max(1, steps ÷ 40), maxtime = maxtime)
    say(@sprintf("trained in %.0fs; best val MAE (normalised) %.4f", t, v))
    savemodel("lj_gnn_$k", best)
end

function lj_observables(traj, sys; dtsave, skip = 0)
    N = sys.N
    Xs = [LJm.unpack(traj[:, j], sys)[1] for j in skip+1:size(traj, 2)]
    Ps = [LJm.unpack(traj[:, j], sys)[2] for j in skip+1:size(traj, 2)]
    TA = mean(mean(abs2, P[:, sys.species.==1]) for P in Ps); TB = mean(mean(abs2, P[:, sys.species.==2]) for P in Ps)
    Txyz = [mean(mean(abs2, P[a, :]) for P in Ps) for a in 1:3]
    r, g = LJm.rdf(Xs[1:max(1, length(Xs) ÷ 20):end], sys; nb = 120, rmax = 3.0)
    DA = LJm.diffusion(Xs, sys, dtsave; species = 1); DB = LJm.diffusion(Xs, sys, dtsave; species = 2)
    E = [LJm.energy(traj[:, j], sys) for j in 1:size(traj, 2)]
    (; TA, TB, Txyz, r, g, DA, DB, E)
end
function sec_lj_eval()
    k = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 16
    dev, dn = getdev(length(ARGS) >= 3 ? ARGS[3] : "cpu")
    rng = MersenneTwister(19); sys = LJSYS; F = zeros(3, LJN)
    Tt = 1.0; Ttot = parse(Float64, get(ENV, "FF_LJ_T", "40.0"))
    X, P = LJm.init_state(sys, Tt; rng = rng); LJm.forces!(F, X, sys)
    LJm.vv!(X, P, F, sys, LJdt, 10000; γ = 1.0, kT = Tt, rng = rng)
    x0 = LJm.pack(X, P, sys)
    say(@sprintf("start state: T_kin=%.3f, E=%.4f /atom; run length %.0f τ_LJ; GNN device %s", mean(abs2, P), LJm.energy(x0, sys), Ttot, dn))
    dts = 0.064                                   # common save interval (= 32 dt)
    vv32 = LJm.vv_stepper(sys, LJdt, 32)
    nref = round(Int, Ttot / dts)
    tvv = @elapsed trv = rollout(vv32, x0, nref; τ = dts)
    ref = lj_observables(trv, sys; dtsave = dts, skip = 10)
    cvv = tvv / Ttot
    γL = 1.0
    Xl, Pl = LJm.unpack(x0, sys); Xl = copy(Xl); Pl = copy(Pl); Fl = zeros(3, LJN); LJm.forces!(Fl, Xl, sys)
    trl = zeros(6LJN, nref + 1); trl[:, 1] = x0
    for j in 1:nref; LJm.vv!(Xl, Pl, Fl, sys, LJdt, 32; γ = γL, kT = Tt, rng = rng); trl[:, j+1] = LJm.pack(Xl, Pl, sys); end
    refL = lj_observables(trl, sys; dtsave = dts, skip = 10)
    gpk(o) = ((v, i) = findmax(o.g); (v, o.r[i]))
    gref, rref = gpk(ref)
    tab(@sprintf("\n## LJ stride %d×dt: reference VV NVE: T_A=%.3f T_B=%.3f, D_A=%.4f D_B=%.4f, g_max=%.3f at r=%.3f, energy drift %.1e /atom over %.0f τ, wall %.1f ms/τ_LJ (%s CPU, %d threads)",
                 k, ref.TA, ref.TB, ref.DA, ref.DB, gref, rref, ref.E[end] - ref.E[1], Ttot, 1e3cvv, gethostname(), Threads.nthreads()))
    tab(@sprintf("reference VV+BAOAB Langevin(γ=%.1f): T_A=%.3f T_B=%.3f, D_A=%.4f D_B=%.4f", γL, refL.TA, refL.TB, refL.DA, refL.DB))
    tab("| stride | ensemble | 1-step err(Δ) | energy drift /atom/τ | T_A | T_B | T_x,T_y,T_z | g_max err | ∫|Δg|dr | D_A (ref) | D_B (ref) | wall ms/τ | speed-up vs VV (wall) | force-equiv. speed-up |")
    plt = plot(ref.r, ref.g; lw = 2, color = :black, label = "VV dt=0.002", xlabel = "r", ylabel = "g(r)", title = "LJ RDF, stride $(k)×dt")
    pT = plot(xlabel = "t (τ_LJ)", ylabel = "T_kin", title = "per-species kinetic T, stride $(k)×dt")
    D = isfile(ljfile()) ? JLD2.load(ljfile()) : nothing
    m = dev(loadmodel("lj_gnn_$k")); τ = k * LJdt
    step = LJm.gnn_step(m, sys; dev = dev)
    e1 = NaN
    if D !== nothing    # one-step error on the last 16 pairs (last trajectory, T=1.5; time-reversed copies included)
        xs = [Float64.(x) for x in D["X"][k][end-15:end]]; ys = [Float64.(y) for y in D["Y"][k][end-15:end]]
        e1 = mean(norm(step(x) - y) / norm(y - x) for (x, y) in zip(xs, ys))
    end
    every = max(1, round(Int, dts / τ)); n = round(Int, Ttot / τ)
    thermos = (("NVE", NoThermostat()), ("Langevin γ=1", Langevin(γL, Tt)), ("Langevin γ=0.1", Langevin(0.1, Tt)),
               ("GLE", peaked_gle(Tt; γ0 = 0.05, peaks = [(15.0, 5.0, 3.0)])))
    for (en, th) in thermos
        t = @elapsed tr = rollout(step, x0, n; τ = τ, thermostat = th, every = every, rng = rng, maxabs = 1e4)
        done = (size(tr, 2) - 1) * every * τ
        if done < Ttot * 0.999
            tab(@sprintf("| %d×dt | %-14s | %.2e | blow-up at t=%.1f | | | | | | | | | | |", k, en, e1, done)); continue
        end
        o = lj_observables(tr, sys; dtsave = every * τ, skip = 10)
        gv, rv = gpk(o)
        ∫dg = sum(abs, o.g .- ref.g) * (o.r[2] - o.r[1])
        drift = drift_stats(o.E, every * τ).slope
        Dr = en == "NVE" ? ref : refL
        tab(@sprintf("| %d×dt | %-14s | %.2e | %.1e | %.3f | %.3f | %.2f,%.2f,%.2f | %+.3f | %.3f | %.4f (%.4f) | %.4f (%.4f) | %.1f | %.2f | %d |",
                     k, en, e1, drift, o.TA, o.TB, o.Txyz..., gv - gref, ∫dg, o.DA, Dr.DA, o.DB, Dr.DB, 1e3t / Ttot, cvv / (t / Ttot), k))
        plot!(plt, o.r, o.g; label = "map $en", ls = :dash)
        Tseries = [(LJm.unpack(tr[:, j], sys)[2]) for j in 1:size(tr, 2)]
        tt = (0:size(tr, 2)-1) .* every .* τ
        if en in ("NVE", "GLE")
            plot!(pT, tt, [mean(abs2, P[:, sys.species.==1]) for P in Tseries]; label = "A (m=1) $en")
            plot!(pT, tt, [mean(abs2, P[:, sys.species.==2]) for P in Tseries]; label = "B (m=4) $en", ls = :dash)
        end
        JLD2.jldsave(joinpath(MODELS, "lj_obs_$(k)_$(replace(en, " " => "_", "=" => "")).jld2"); r = o.r, g = o.g, E = o.E, TA = o.TA, TB = o.TB)
    end
    png(plt, "lj_rdf_$(k).png"); png(pT, "lj_temperature_$(k).png")
end

function sec_summary()
    io = open(joinpath(OUT, "summary.txt"), "w")
    println(io, "# Force-free (learned flow-map) integrators, after FlashMD arXiv:2612.20905 — results/forcefree")
    println(io, "# generated by scripts/70_forcefree.jl summary from the per-section *_table.txt files\n")
    vfile = joinpath(OUT, "verdict.txt")
    for s in ("hh", "kink", "duffing", "xppcmp", "shg", "ikeda", "nlse", "lj_eval_8", "lj_eval_16", "lj_eval_32")
        f = joinpath(OUT, s * "_table.txt"); isfile(f) || continue
        println(io, read(f, String))
    end
    isfile(vfile) && println(io, read(vfile, String))
    close(io)
    say(read(joinpath(OUT, "summary.txt"), String))
end

const SECTIONS = Dict("hh" => sec_hh, "kink" => sec_kink, "duffing" => sec_duffing, "xppgen" => sec_xppgen, "xpprun" => sec_xpprun,
                      "xppcmp" => sec_xppcmp, "shg" => sec_shg, "ikeda" => sec_ikeda, "nlse" => sec_nlse,
                      "nlse_data" => sec_nlse_data, "nlse_train" => sec_nlse_train, "lj_data" => sec_lj_data2,
                      "lj_train" => sec_lj_train, "lj_eval" => sec_lj_eval, "summary" => sec_summary)
haskey(SECTIONS, SECTION) || error("unknown section $SECTION; one of $(sort(collect(keys(SECTIONS))))")
SECTIONS[SECTION]()
close(LOG); close(TAB)
