# Core regression tests: src/forcefree.jl (module ForceFree: FlashMD-style learned flow maps, reference integrators,
# thermostats, diagnostics, LJ + PairGNN).  References: results/forcefree/hh.txt (scripts/70_forcefree.jl hh).
# Training is only exercised in the full tier (Zygote compile time); the fast tier checks the deterministic machinery.
using LinearAlgebra, Random, Statistics, Test
addon("forcefree.jl")
const FF = Main.ForceFree

# Hénon–Heiles, x = [x, y, px, py] (scripts/70_forcefree.jl)
ff_hh_force!(f, q) = (f[1] = -q[1] - 2q[1] * q[2]; f[2] = -q[2] - q[1]^2 + q[2]^2; f)
ff_hh_H(x) = 0.5 * (x[3]^2 + x[4]^2 + x[1]^2 + x[2]^2) + x[1]^2 * x[2] - x[2]^3 / 3
ff_hh_ic(E, y, py) = (r = 2E - py^2 - y^2 + 2y^3 / 3; [0.0, y, sqrt(r), py])
ff_rev(x) = (n = length(x) ÷ 2; [x[1:n]; -x[n+1:end]])

@testset "Yoshida composition weights and observed orders 2/4/6/8 on Hénon–Heiles (hh.txt)" begin
    for w in (FF.VERLET_W, FF.YOSHIDA4_W, FF.YOSHIDA6_W, FF.YOSHIDA8_W)
        @test sum(w) ≈ 1 atol = 1e-13
        @test w ≈ reverse(w)
    end
    @test FF.YOSHIDA6_W ≈ MetaFD.YOSHIDA6
    @test FF.YOSHIDA4_W ≈ MetaFD.YOSHIDA4
    x0 = ff_hh_ic(0.11, 0.1, 0.05)
    ref = FF.advance!(FF.SepIntegrator(ff_hh_force!, 2, 1e-3), copy(x0), 10.0)
    # hh.txt: Verlet 1.05e-02 2.59e-03 6.45e-04 (2.00); Yoshida4 1.25e-03 7.82e-05 4.89e-06 (4.00);
    #         Yoshida6 6.06e-06 9.49e-08 1.48e-09 (6.00)
    tab = Dict("Verlet" => (FF.VERLET_W, [1.05e-2, 2.59e-3, 6.45e-4], 2), "Y4" => (FF.YOSHIDA4_W, [1.25e-3, 7.82e-5, 4.89e-6], 4),
               "Y6" => (FF.YOSHIDA6_W, [6.06e-6, 9.49e-8, 1.48e-9], 6))
    for (nm, (w, want, p)) in tab
        e = [norm(FF.advance!(FF.SepIntegrator(ff_hh_force!, 2, h; ws = w), copy(x0), 10.0) .- ref) for h in (0.2, 0.1, 0.05)]
        @test e ≈ want rtol = 1e-2
        @test log2(e[2] / e[3]) ≈ p atol = 0.05
        golden("forcefree", "hh_err_$(nm)_h0.05" => e[3]; rtol = 1e-6)
    end
    # force-evaluation accounting: one initial + one per sub-step
    I = FF.SepIntegrator(ff_hh_force!, 2, 0.1; ws = FF.YOSHIDA4_W)
    FF.advance!(I, copy(x0), 1.0)
    @test I.nforce == 1 + 10 * 3
    @test I.t ≈ 1.0
end

@testset "symplectic integrator: time reversibility, bounded energy error, agreement with Vern9" begin
    x0 = ff_hh_ic(1 / 12, 0.1, 0.0)
    I = FF.SepIntegrator(ff_hh_force!, 2, 0.05; ws = FF.YOSHIDA4_W)
    x = FF.advance!(I, copy(x0), 20.0)
    xb = ff_rev(FF.advance!(I, ff_rev(x), 20.0))
    @test norm(xb - x0) < 1e-11
    xs = FF.rollout(y -> FF.advance!(I, copy(y), 0.5), x0, 400; τ = 0.5)
    d = FF.drift_stats(FF.energy_series(ff_hh_H, xs), 0.5)
    @test d.maxdev < 1e-6                                        # Y4, h = 0.05, T = 200 (regular orbit)
    @test abs(d.slope) < 1e-9
    # vs adaptive Vern9 (ODEIntegrator) on the same Hamiltonian flow
    hh_rhs!(dx, x, p, t) = (f = ff_hh_force!(zeros(2), x[1:2]); dx[1:2] .= x[3:4]; dx[3:4] .= f; nothing)
    O = FF.ODEIntegrator(hh_rhs!, 4)
    xo = FF.advance!(O, copy(x0), 5.0)
    xy = FF.advance!(FF.SepIntegrator(ff_hh_force!, 2, 0.01), copy(x0), 5.0)
    @test norm(xo - xy) < 1e-10
    @test O.t ≈ 5.0 && O.nrhs > 0
end

@testset "sample_pairs: Y = Φ_τ(X), time-reversal augmentation (R y, R x)" begin
    I = FF.SepIntegrator(ff_hh_force!, 2, 0.01)
    x0s = [ff_hh_ic(E, 0.05, 0.02) for E in (0.05, 0.1)]
    P = FF.sample_pairs(I, x0s, [0.2, 0.4]; interval = 1.0, norigins = 3, reverse = ff_rev)
    X, Y = P[0.4]
    @test size(X) == (4, 2 * 3 * 2)
    for j in 1:2:size(X, 2)
        @test norm(FF.advance!(FF.SepIntegrator(ff_hh_force!, 2, 0.01), copy(X[:, j]), 0.4) - Y[:, j]) < 1e-12
        @test X[:, j+1] == ff_rev(Y[:, j]) && Y[:, j+1] == ff_rev(X[:, j])
        # reversed pair is also a true flow pair (Φ_τ ∘ R ∘ Φ_τ = R)
        @test norm(FF.advance!(FF.SepIntegrator(ff_hh_force!, 2, 0.01), copy(X[:, j+1]), 0.4) - Y[:, j+1]) < 1e-11
    end
end

@testset "G-SympNet is symplectic by construction (JᵀΩJ = Ω), residual MLP is not" begin
    Random.seed!(3)
    X = randn(4, 64); Y = X .+ 0.1 .* randn(4, 64)
    Ω = [zeros(2, 2) I(2); -I(2) zeros(2, 2)]
    function jac(f, x; h = 1e-6)
        J = zeros(length(x), length(x))
        for k in eachindex(x)
            e = zeros(length(x)); e[k] = h
            J[:, k] = (f(x .+ e) .- f(x .- e)) ./ (2h)
        end
        J
    end
    sm = FF.to64(FF.symp_flowmap(X, Y, 0.1; n = 2, width = 16, nlayers = 4))
    for x in eachcol(randn(4, 3))
        J = jac(FF.step_map(sm), collect(x))
        @test norm(J' * Ω * J - Ω) < 1e-8
    end
    mm = FF.mlp_flowmap(X, Y, 0.1; width = 16, depth = 2, T = Float64)
    J = jac(FF.step_map(mm), randn(4))
    @test norm(J' * Ω * J - Ω) > 1e-6
    # predict on a matrix equals per-column predict; residual map = identity + Δ
    Xs = randn(4, 5)
    @test FF.predict(mm, Xs) ≈ reduce(hcat, [FF.predict(mm, Xs[:, j]) for j in 1:5]) rtol = 1e-12
    @test FF.predict(mm, Xs) ≈ Xs .+ FF.delta(mm, Xs) rtol = 1e-12
    @test FF.nparams(mm) == (4 * 16 + 16) + (16 * 16 + 16) + (16 * 4 + 4)
end

@testset "thermostats: Langevin and GLE sample kT (exact OU), peaked_gle satisfies A + Aᵀ ⪰ 0" begin
    # harmonic oscillator q̇ = p, ṗ = -q, exact rotation as the "map"
    τ = 0.3
    step(x) = (q = x[1:50]; p = x[51:100]; vcat(cos(τ) .* q .+ sin(τ) .* p, -sin(τ) .* q .+ cos(τ) .* p))
    kT = 0.7
    for th in (FF.Langevin(1.0, kT), FF.peaked_gle(kT; γ0 = 0.2, peaks = [(1.0, 0.5, 0.8)]))
        rng = MersenneTwister(7)
        tr = FF.rollout(step, zeros(100), 4000; τ = τ, thermostat = th, rng = rng, every = 4)
        P = tr[51:100, 200:end]; Q = tr[1:50, 200:end]
        @test mean(abs2, P) ≈ kT rtol = 0.05
        @test mean(abs2, Q) ≈ kT rtol = 0.08                     # equipartition for ω = 1
        @test FF.kinetic_T(P, fill(1, 50)) ≈ [mean(abs2, P)]
    end
    g = FF.peaked_gle(1.0; γ0 = 0.1, peaks = [(1.0, 0.5, 0.5), (3.0, 0.2, 0.3)])
    @test eigmin(Symmetric(g.A + g.A')) >= -1e-14
    @test size(g.A) == (5, 5)
    # NoThermostat rollout of a symplectic map conserves the oscillator energy exactly
    tr = FF.rollout(step, vcat(ones(50), zeros(50)), 100; τ = τ)
    @test maximum(abs, sum(abs2, tr; dims = 1) .- 50) < 1e-10
    # rollout truncates on blow-up
    @test size(FF.rollout(x -> 2 .* x, ones(2), 100; τ = 1.0, maxabs = 1e3), 2) < 20
end

@testset "diagnostics: Lyapunov of a linear map, Hermite Poincaré section, histograms, horizon" begin
    L = Diagonal([2.0, 0.5])
    # at the fixed point 0 (a growing orbit would swamp the 1e-7 Benettin perturbation in round-off)
    # (Benettin's first steps carry the misalignment of the random start vector: bias O(1/n))
    @test FF.lyapunov_map(x -> L * x, [0.0, 0.0], 5000; τ = 0.5) ≈ log(2) / 0.5 rtol = 2e-3
    R = [cos(0.3) -sin(0.3); sin(0.3) cos(0.3)]
    @test abs(FF.lyapunov_map(x -> R * x, [0.0, 0.0], 50; τ = 0.5)) < 1e-8     # rotation: λ = 0
    # two uncoupled unit oscillators: q1 = sin t (section q1 = 0, p1 > 0 at t = 2πk), q2 = A sin(ω t + φ)
    A, ω, φ = 0.7, 1.3, 0.4; dt = 0.1
    ts = 0:dt:40
    traj = reduce(hcat, [[sin(t), A * sin(ω * t + φ), cos(t), A * ω * cos(ω * t + φ)] for t in ts])
    S = FF.hermite_section(traj, dt)
    tk = [2π * k for k in 1:6]
    @test size(S, 2) == 6
    @test maximum(abs, S[1, :] .- A .* sin.(ω .* tk .+ φ)) < 1e-4  # cubic Hermite crossing, O(dt⁴)
    P = FF.hist2d(randn(MersenneTwister(1), 2, 1000), (-3, 3), (-3, 3); nb = 10)
    @test sum(P) ≈ 1 && FF.hist_l1(P, P) == 0
    @test FF.hist_l1(P, circshift(P, (5, 0))) > 0.5
    ref = zeros(1, 10); tr = reshape(collect(0.0:0.05:0.45), 1, 10)
    @test FF.horizon(tr, ref, 1.0; tol = 0.2) == 5.0
    @test FF.horizon(ref, ref, 1.0) == Inf
end

@testset "LJ: forces = -∇U, Newton's third law, pack/unpack, NVE velocity-Verlet energy, determinism" begin
    LJm = FF.LJ
    sys = LJm.System(108, 0.8, vcat(fill(1, 54), fill(2, 54)), [1.0, 4.0])
    @test sys.rc < sys.L / 2                                     # minimum image valid
    rng = MersenneTwister(5)
    X, P = LJm.init_state(sys, 1.0; rng)
    F = zeros(3, sys.N); U = LJm.forces!(F, X, sys)
    @test norm(sum(F; dims = 2)) < 1e-10
    # finite-difference gradient on a few coordinates
    for (c, i) in ((1, 3), (2, 50), (3, 100))
        Xp = copy(X); Xp[c, i] += 1e-6; Xm = copy(X); Xm[c, i] -= 1e-6
        @test -(LJm.potential(Xp, sys) - LJm.potential(Xm, sys)) / 2e-6 ≈ F[c, i] rtol = 1e-5 atol = 1e-6
    end
    F2 = zeros(3, sys.N)
    @test LJm.forces!(F2, X, sys) == U && F2 == F                # repeat bit-identical (static threads)
    # momentum: init_state removes the centre-of-mass momentum (P are mass-scaled: p_phys = √m P)
    @test norm(sum(P .* sqrt.(sys.m)'; dims = 2)) < 1e-10
    x = LJm.pack(X, P, sys); X2, P2 = LJm.unpack(x, sys)
    @test X2 ≈ X && P2 == P
    E0 = LJm.energy(x, sys)
    stepper = LJm.vv_stepper(sys, 0.002, 10)
    xs = FF.rollout(stepper, x, 20; τ = 0.02)
    Es = [LJm.energy(xs[:, j], sys) for j in 1:size(xs, 2)]
    @test maximum(abs, Es .- E0) < 2e-3                          # dt = 0.002 VV, 200 steps (per atom, reduced units)
    @test xs[:, end] == FF.rollout(stepper, x, 20; τ = 0.02)[:, end]
end

if tier_on(:full)
    @testset "flow-map training (full): MLP learns the HH τ = 0.4 map, beats Verlet@τ one-step error" begin
        Random.seed!(11); rng = MersenneTwister(11)
        I = FF.SepIntegrator(ff_hh_force!, 2, 0.01)
        x0s = [ff_hh_ic(0.02 + 0.08rand(rng), -0.3 + 0.6rand(rng), 0.0) for _ in 1:100]
        P = FF.sample_pairs(I, x0s, [0.4]; interval = 2.0, norigins = 30, reverse = ff_rev)
        X, Y = P[0.4]
        fm = FF.mlp_flowmap(X, Y, 0.4; width = 64, depth = 3)
        m, val, hist = FF.train_flowmap(fm, X, Y; steps = 3000, batch = 256, rng = rng, log = nothing)
        Pt = FF.sample_pairs(I, [ff_hh_ic(0.08, 0.1, 0.05)], [0.4]; interval = 2.0, norigins = 20)
        Xt, Yt = Pt[0.4]
        e = FF.onestep_error(FF.step_map(m), Xt, Yt)
        ev = FF.onestep_error(x -> FF.advance!(FF.SepIntegrator(ff_hh_force!, 2, 0.4; ws = FF.VERLET_W), copy(x), 0.4), Xt, Yt)
        @test val < hist[1][3]                                   # training reduced the validation loss
        @test e.rel_state < ev.rel_state                         # hh.txt: MLP 1.83e-4 vs Verlet@τ 1.04e-2 (longer training)
    end
end
