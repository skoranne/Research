# Optical matrix unit for ternary weights (src/opt_tern.jl). References: the closed form of a balanced switch, exact integer row sums for an ideal unit,
# Poisson and receiver noise by hand, Monte Carlo against the error formula, C V^2 by enumeration of the transitions.
using Random, Statistics
addon("opt_tern.jl")
ot_with(u; k...) = OTUnit(; (f => getfield(u, f) for f in fieldnames(OTUnit))..., k...)
const OT_IDEAL = OTUnit(bits = 8, adc = 24, noise = false, bias = 0.0, gain = 0.0, imb = 0.0, R = 0.0, xt = 0.0, off = 0.0, q0 = 1e15)

@testset "opttern: cell" begin
    for p in (0.2, 0.7, π / 2), w in (-1, 0, 1), d in (0.0, 0.05); @test ot_cell(w, d; phi0 = p) ≈ sin(p * w + d) atol = 1e-14; end
    # against the product of the 2 x 2 matrices
    for (k1, k2) in ((0.5, 0.5), (0.4, 0.55)), w in (-1, 0, 1)
        dc(k) = [sqrt(1 - k) im*sqrt(k); im*sqrt(k) sqrt(1 - k)]; o = dc(k2) * [cis(π / 2 - 0.6w) 0; 0 1] * dc(k1) * [1, 0]
        @test ot_cell(w; phi0 = 0.6, kappa = (k1, k2)) ≈ abs2(o[2]) - abs2(o[1]) atol = 1e-14
    end
    @test ot_phase(OTUnit(V0 = 2.237 / 2, len = 1.0)) ≈ π / 2
    @test ot_isi(OTUnit()) ≈ 50 * (1.274 * 0.5 + 0.15) * 1e-3
end

@testset "opttern: quantiser, windows" begin
    @test [ot_quant(x, 8) for x in -127:127] == -127:127
    for b in 3:6; q = [ot_quant(x, b) for x in -127:127]; s = 2^(8 - b); @test all(iszero, mod.(q, s)); @test maximum(q) == s * (2^(b - 1) - 1); @test maximum(abs, q .+ reverse(q)) <= s
        @test all(abs(q[i] - x) <= s / 2 for (i, x) in enumerate(-127:127) if abs(x) <= maximum(q)); end
    for (N, K) in ((896, 64), (896, 128), (128, 128), (4864, 64), (100, 64)); w = ot_windows(N, K); @test iseven(length(w)) && reduce(vcat, w) == 1:N && maximum(length, w) <= K; end
    @test length(ot_windows(896, 128; chop = false)) == 7                                              # an odd number would leave the offset of one window
end

@testset "opttern: row sums" begin
    rng = Xoshiro(5); T = rand(rng, Int8.(-1:1), 40, 200); x = rand(rng, -127:127, 200)
    for sc in (:fold, :pair), ch in (true, false); @test ot_matvec(T, x, ot_with(OT_IDEAL; scheme = sc, chop = ch); rng) ≈ T * x atol = 0.05; end
    u = ot_with(OT_IDEAL; bits = 4); @test ot_matvec(T, x, u; rng) ≈ ot_digital(T, x, 4) atol = 0.05
    die(d, o) = OTDie(fill(d, 40), zeros(40), zeros(40), fill(o, 40)); a = ot_with(OT_IDEAL; off = 1e4)
    @test ot_matvec(T, x, a; rng, die = die(0.0, 3e4)) ≈ T * x atol = 0.2                               # equal offsets of the windows cancel
    y = ot_matvec(T, x, ot_with(a; chop = false); rng, die = die(0.0, 3e4)); s = sin(ot_phase(a))
    @test y .- T * x ≈ fill(4 * 3e4 * 128 / (a.n0 * s), 40) rtol = 1e-3                                # and add without the inversion: 4 windows
    w = ot_windows(200, 64); q = x ./ 128; sg = [1, -1, 1, -1]
    for (sc, v) in ((:pair, q), (:fold, abs.(q)))                                                      # a bias error multiplies the light of a window, alternating
        u = ot_with(OT_IDEAL; scheme = sc, bias = 0.1); y = ot_matvec(T, x, u; rng, die = die(0.03, 0.0)); s = sin(ot_phase(u))
        z = sin(0.03) * (1 - (1 - cos(ot_phase(u))) * OT_PNZ); want = z / s * 128 * sum(sg[i] * sum(v[w[i]]) for i in 1:4)
        @test y .- cos(0.03) .* (T * x) ≈ fill(want, 40) atol = 0.1
    end
    # settling: a share r of every slot still carries the weight before
    r = 0.1; u = ot_with(OT_IDEAL; R = r / ((1.274 * 0.5 + 0.15) * 1e-3)); Tp = zeros(40, 200); for c in w, j in c; j > first(c) && (Tp[:, j] = T[:, j-1]); end
    @test ot_matvec(T, x, u; rng) ≈ T * x .+ r / (1 - r) .* (Tp * x) atol = 0.05
    # light and receiver noise: variance n0 sum|x| + windows rx^2
    u = ot_with(OT_IDEAL; noise = true, rx = 500.0, n0 = 1e4); Z = zeros(Int8, 4000, 200); y = ot_matvec(Z, x, u; rng); c = 128 / (u.n0 * sin(ot_phase(u)))
    @test var(y) ≈ c^2 * (u.n0 * sum(abs, q) + 4 * 500.0^2) rtol = 0.07
    @test_throws ArgumentError ot_matvec(T, x, ot_with(OT_IDEAL; scheme = :other); rng)
end

@testset "opttern: error formula against Monte Carlo" begin
    b = OTUnit(); @test ot_error(b).total ≈ sqrt(sum(abs2, Base.front(values(ot_error(b)))))
    for u in (b, ot_with(b; bits = 4), ot_with(b; bias = 0.1), ot_with(b; n0 = 2e3), ot_with(b; scheme = :fold), ot_with(b; scheme = :fold, bias = 0.1), ot_with(b; T = 0.25), ot_with(b; xt = 0.1), ot_with(b; chop = false))
        @test ot_error(u).total ≈ ot_error_mc(u) rtol = 0.16
    end
    e(b) = ot_error(ot_with(OT_IDEAL; bits = b)).total; @test e(4) ≈ 2^-3 / sqrt(12) * 3.2 rtol = 1e-6
end

@testset "opttern: energy and design" begin
    u = OTUnit(); c = OTCost(); E = ot_energy(u, c); @test E.total ≈ sum(Base.front(values(E)))
    p = OT_PNZ; pr = Dict(-1 => p / 2, 0 => 1 - p, 1 => p / 2)                                         # C dV^2 / 2 over all transitions
    @test E.weight ≈ 1.3 * (1.274 * 0.5 + 0.15) * sum(pr[a] * pr[b] * (0.9 * (a - b))^2 / 2 for a in -1:1, b in -1:1) / 4
    @test E.laser ≈ 2 * 1e4 * 1.98644586e-25 / 1.55e-6 * 1e12 / 0.9 / 0.1 / 0.327 * 10^((c.loss_dB + 0.8) / 10) rtol = 1e-6
    @test ot_energy(ot_with(u; B = 8), c).weight ≈ E.weight / 2; @test ot_energy(ot_with(u; B = 8), c).reading == E.reading
    @test ot_energy(ot_with(u; scheme = :fold)).weight ≈ 4E.weight; @test ot_energy(ot_with(u; scheme = :fold)).laser ≈ E.laser / 2
    a, b2 = ot_best(0.1; B = 8), ot_best(0.2; B = 8); @test a.error.total <= 0.1 && b2.error.total <= 0.2 && a.energy.total > b2.energy.total
    @test ot_best(0.2; B = 1).energy.total > b2.energy.total; @test ot_best(0.01) === nothing
end

@testset "opttern: checked-in study" begin
    R = joinpath(@__DIR__, "..", "results", "opt_tern"); k(n) = TOML.parsefile(joinpath(R, "keys_$n.toml"))
    if isdir(R)                                                                                                             # absent in a mutation run (results are not copied)
        C = k("cell"); X = k("compare"); e = k("errors")
        @test C["fit_dev"] < 0.01 && abs(C["phase_scale"] - 1) < 0.05; @test C["zero_rms"] < 0.02; @test C["loss_dB"] < 0.2     # the FDTD cell is the cell of the model
        @test e["total"] ≈ e["mc"] rtol = 0.15; @test e["total"] ≈ ot_error(OTUnit(scheme = :pair, B = 8, bits = 5, adc = 7, n0 = 1.0e4, V0 = 0.9, len = 0.5)).total
        L = TOML.parsefile(joinpath(R, "lane_power.toml")); @test issorted([L["ternary_$(b)_pJ"] for b in (3, 4, 5, 6, 8)])
        @test X["fold_parts"]["total"] ≈ sum(v for (q, v) in X["fold_parts"] if q != "total")
    end
end
