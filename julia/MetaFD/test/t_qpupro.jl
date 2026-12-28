# Entanglement tests (src/qpuproof.jl), guarded leaves (src/qpuleaf.jl), tunable tile (src/tiletune.jl), error correction with guarded leaves and sign errors (src/qpuqec.jl, last section).
for f in ("qpu22.jl", "oneway.jl", "pgocs.jl", "ocs_cad.jl", "qpuclock.jl", "qpuproof.jl", "tiletune.jl", "qpuqec.jl"); addon(f); end
using LinearAlgebra, Random
import .QPUProof, .TileTune, .QPUQEC
using .QPUClock
isdefined(Main, :ApiError) || (@eval struct ApiError <: Exception; status::Int; msg::String; end)
isdefined(Main, :qc_parse) || include(joinpath(@__DIR__, "..", "gui", "server", "qc_qasm.jl"))
isdefined(Main, :qasm_plan) || include(joinpath(@__DIR__, "..", "src", "qpuclock_qasm.jl"))
@testset "source state: PPT test" begin
    P = QPUProof; @test P.symplectic_ppt(P.source_state(0.0)) ≈ 1 atol = 1e-12; @test P.symplectic_ppt(P.source_state(0.03)) ≈ (sqrt(1.03) - sqrt(0.03))^2 atol = 1e-12
    @test P.symplectic_ppt(P.source_state(0.2; eta = 0.5)) < 1; @test P.symplectic_ppt(P.source_state(0.2; eta = 0.5, noise = 1.0)) > 1; @test P.log_negativity(P.source_state(0.0)) == 0
    @test P.schmidt_purity([1.0 0; 0 0]) ≈ 1; @test P.schmidt_purity(Matrix(1.0I, 4, 4)) ≈ 0.25
end
@testset "GHZ tile: Mermin and CHSH" begin
    P = QPUProof; S = OneWay.ghz_matrix(); m = P.mermin(S); @test m.M ≈ 4 atol = 1e-9; @test all(x -> isapprox(x, 4; atol = 1e-9), m.each); @test m.p ≈ 1 / 32 atol = 1e-12
    @test P.chsh(S) ≈ 2sqrt(2) atol = 1e-9; @test P.mermin(S; vis = 0.9).M ≈ 3.1591 atol = 1e-3; @test P.mermin(S; vis = 0.0).M ≈ 0 atol = 1e-9; @test P.chsh(S; vis = 0.0) ≈ 0 atol = 1e-9
    @test P.mermin(S; vis = 0.7).M < 2 < P.mermin(S; vis = 0.8).M; @test P.sigma_runs(4.0, 2sqrt(2), 4) <= 3
    r = [1 0 0 1; 0 0 0 0; 0 0 0 0; 1 0 0 1] / 2; @test P.concurrence(r) ≈ 1 atol = 1e-9; @test P.pt_negativity(r) ≈ 0.5 atol = 1e-9; @test P.concurrence(Matrix(I, 4, 4) / 4) == 0
end
@testset "guarded leaves" begin
    t = QPUClock.ideal_tiles(); W = fill(0.25, 2, 2); E0 = [(-1.0)^(a * b) for a in 0:1, b in 0:1]
    for s in 1:200; g = leaf_link(Xoshiro(s), t, W, 6, 3, Noise()); g.status === :short && continue; @test g.status === :ok; B = E0 .* [cis(g.pa * a + g.pb * b) for a in 0:1, b in 0:1]; @test abs(dot(B, g.E)) / 4 ≈ 1 atol = 1e-12; end
    n = 4000; sh(k) = count(s -> leaf_link(Xoshiro(s), t, W, k, 3, Noise()).status === :short, 1:n) / n; @test abs(sh(5) - 0.5^5) < 0.012; @test sh(8) < 0.01
    h(z, m) = count(s -> leaf_link(Xoshiro(s), t, W, 6, m, z).hit[1], 1:n) / n; @test 0.03 < h(Noise(loss = 0.02), 3) < 0.06; @test h(Noise(loss = 0.05), 2) > 0.15
    bad(z) = count(s -> (g = leaf_link(Xoshiro(s), t, W, 6, 3, z); g.hit[1] || g.status === :short), 1:n) / n; @test abs(bad(Noise(loss = 0.02)) - (1 - QPUQEC.guarded_link(0.02; k = 6, m = 3))) < 0.008                 # closed form: (1-eps)^2 final-photon survival (losing either final leaf corrupts both ends)
    @test QPUQEC.guarded_link(0.05; k = 10, m = 4) < (1 - 0.05)^2 + 1e-12
    ok = 0; for s in 1:n; g = leaf_link(Xoshiro(s), t, W, 6, 3, Noise(merge = 0.01)); g.status === :ok || continue; B = E0 .* [cis(g.pa * a + g.pb * b) for a in 0:1, b in 0:1]; ok += abs(dot(B, g.E)) / 4 > 0.99; end
    @test 0.84 < ok / count(s -> leaf_link(Xoshiro(s), t, W, 6, 3, Noise(merge = 0.01)).status === :ok, 1:n) < 0.88                                       # 2 x oddsign(0.01, 8)
end
@testset "guarded controller: rules, replay, loss" begin
    pl = qasm_plan(read(joinpath(@__DIR__, "..", "..", "examples", "pramatra", "shor15.qasm"), String)); c = QPUClock.guarded(spare = 9, leaf = 4); good = 0
    for s in 1:40; r = run_clocked(pl; clock = c, seed = s, trace = true, noise = s > 20 ? Noise(loss = 0.02) : Noise()); r.stats.ok || continue; good += 1; @test isempty(check_events(r.events, c)); p = replay(r.events); @test p.logp ≈ r.logp atol = 1e-7; @test [p.bits[q] for q in sort(collect(keys(p.bits)))] == r.bits[sort(collect(keys(p.bits)))]; end
    @test good > 15; k(c, z) = count(s -> run_clocked(pl; clock = c, noise = z, seed = s).stats.ok, 1:100); @test k(c, Noise(loss = 0.01)) > 5k(Clock(spare = 10), Noise(loss = 0.01))
end
@testset "tunable tile" begin
    for th in (0.6, π / 4, 0.95), psi in (0.0, 0.6); r = TileTune.tune(TileTune.Measured(th, psi)); @test r.fidelity > 1 - 1e-9; end
    @test TileTune.link_fidelity(TileTune.plain_matrix(1.0)) ≈ 1 atol = 1e-12; @test 1 - TileTune.link_fidelity(TileTune.plain_matrix(1.05)) > 0.01
end
@testset "error correction with guarded leaves" begin
    Q = QPUQEC; @test Q.guarded_node(0.0, 4) ≈ 1 - (1 - 0.5^8)^4 atol = 1e-12; @test Q.guarded_node(0.0, 4; k = 12) < 1e-3; @test 0.16 < Q.guarded_node(0.02, 4; k = 10) < 0.20; @test Q.guarded_node(0.02, 4; k = 10) < Q.erased_node(0.02, 4)
    @test Q.sign_error(0.0, 4) == 0; @test Q.sign_error(0.5, 1) ≈ 0.5
    for d in (3, 5); c = Q.surface(d); @test Q.logical_failure_noisy(c, 0.0, 0.0; N = 100) == 0; end
    c = Q.surface(5); @test Q.logical_failure_noisy(c, 0.01, 0.0001; N = 200, k = 10) < 0.03; @test Q.logical_failure_noisy(c, 0.0, 0.0025; N = 200, k = 10) > 0.2
end
@testset "tunable tile: parts and loss" begin
    a, b = TileTune.tile_parts(), TileTune.tile_parts(; tunable = false); @test a.columns == 7 && b.columns == 3; @test a.loss < 2e-3; @test a.loss > b.loss; @test a.heaters == 13
    @test count(!iszero, TileTune.tune(TileTune.Measured(0.7, 0.3)).phases) <= 13
end
@testset "sign errors reach the readout" begin
    pl = qasm_plan(read(joinpath(@__DIR__, "..", "..", "examples", "pramatra", "shor15.qasm"), String)); c = QPUClock.guarded(spare = 9, leaf = 4)
    odd(z) = count(s -> (r = run_clocked(pl; clock = c, noise = z, seed = s); r.stats.ok && r.cbits[1] == 1), 1:150)          # c0 is always 0 without errors (its two H cancel); sign errors between them make it random
    @test odd(Noise()) == 0; @test odd(Noise(merge = 0.3)) > 30
end
@testset "boosted guarded controller and canonical trim_solve" begin
    pl = qasm_plan(read(joinpath(@__DIR__, "..", "..", "examples", "pramatra", "shor15.qasm"), String))
    cb = QPUClock.boosted_guarded(spare = 6, leaf = 3, merges = 1); bt = OneWay.boosted_tiles()
    good_clean = 0; good_loss = 0
    for s in 1:15
        r = run_clocked(pl, bt; clock = cb, seed = s, trace = true)
        r.stats.ok || continue; good_clean += 1
        @test isempty(check_events(r.events, cb))
        p = replay(r.events, bt); @test p.logp ≈ r.logp atol = 1e-7
    end
    for s in 16:30
        r = run_clocked(pl, bt; clock = cb, seed = s, trace = true, noise = Noise(loss = 0.002))
        r.stats.ok || continue; good_loss += 1
        @test isempty(check_events(r.events, cb))
    end
    @test good_clean >= 12
    @test good_loss >= 2
    # Canonical trim_solve picks physical branch in [0, pi) and optimizes all 8 outcomes
    A0 = OneWay.embed(4, [(1, 2), (3, 4)], 0.5) * Diagonal([cis(-0.8), 1, 1, cis(-0.8)]) * OneWay.embed(4, [(2, 3)], 1.0) * Diagonal(ComplexF64[1, 1, 1, im]) * OneWay.embed(4, [(1, 2), (3, 4)], 0.5)
    B0 = OneWay.embed(4, [(1, 2), (3, 4)], 0.5) * Diagonal([cis(1.2), 1, 1, cis(1.2)]) * OneWay.embed(4, [(2, 3)], 1.0) * Diagonal(ComplexF64[1, 1, 1, im]) * OneWay.embed(4, [(1, 2), (3, 4)], 0.5)
    tr = TileTune.trim_solve(A0, B0, 2.0)
    @test tr.trim ≈ 0.8 atol = 1e-4
    @test tr.fidelity > 1 - 1e-10
    @test tr.tile_fidelity > 1 - 1e-10
end
