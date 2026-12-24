# Several models on one server (src/pg_models.jl, add-on module PGMODELS). References: brute force over choices of the engines, counting bounds, the
# birth-death equations behind Erlang's formula, exhaustive search on a small case.
addon("pgocs.jl"); addon("pg_llm.jl"); addon("pg_bcast.jl"); addon("pg_models.jl")
const MO = PGMODELS

@testset "pgmodels: wiring" begin
    P = PGOCS.Plane(9); W = MO.plane_wiring(P, PGLLM.tdma_shifts(P, 7)); G = MO.group_wiring(91, 7)
    @test MO.wiring_check(W) && MO.wiring_check(G)
    @test all(mod(W[k+1, c+1], 7) == c && W[k+1, c+1] in PGOCS.points_on_line(P, k) for k in 0:90, c in 0:6)
    @test maximum(length(intersect(W[i, :], W[j, :])) for i in 1:91 for j in i+1:91) == 1      # two lines share one point
    @test G[8, :] == 7:13 && G[1, :] == G[7, :] == 0:6
    bad = copy(W); bad[1, 1] = bad[2, 1]; @test !MO.wiring_check(bad)                           # 8 listeners on one module
    sw = copy(W); sw[1, 1], sw[1, 2] = sw[1, 2], sw[1, 1]; @test !MO.wiring_check(sw)          # a module asked for two models
    @test_throws ArgumentError MO.group_wiring(90, 7)
    rng = MO.Random.Xoshiro(5)
    for _ in 1:50
        ch = rand(rng, -1:6, 91); heard = Set(W[k, ch[k]+1] for k in 1:91 if ch[k] != -1)
        @test MO.active_modules(W, ch) == length(heard) >= MO.active_bound([count(==(c), ch) for c in 0:6], 7)
    end
    @test MO.active_modules(W, fill(3, 91)) == 13 && MO.active_modules(W, fill(-1, 91)) == 0
end

@testset "pgmodels: engines chosen well" begin
    P = PGOCS.Plane(9); W = MO.plane_wiring(P, PGLLM.tdma_shifts(P, 7)); G = MO.group_wiring(91, 7); d = [35, 17, 12, 9, 7, 6, 5]
    for w in (W, G)
        r = MO.pack(w, d; sweeps = 200)
        @test [count(==(c), r.choice) for c in 0:6] == d && MO.active_modules(w, r.choice) == r.active >= MO.active_bound(d, 7) == 15
    end
    p, g = (minimum(MO.pack(w, d; seed = s).active for s in 1:2) for w in (W, G))
    @test g < p < 30                                                                            # groups pack better; at random 53
    @test MO.pack(W, [91, 0, 0, 0, 0, 0, 0]; sweeps = 1).active == 13
    @test_throws ArgumentError MO.pack(W, fill(14, 7))
    # exhaustive search over a wiring of 6 engines and 3 models
    S = MO.group_wiring(6, 3); opt = minimum(MO.active_modules(S, collect(ch)) for ch in Iterators.product(ntuple(_ -> 0:2, 6)...) if [count(==(c), ch) for c in 0:2] == [3, 2, 1])
    @test MO.pack(S, [3, 2, 1]; sweeps = 300).active == opt == 3
end

@testset "pgmodels: sessions and changes" begin
    for (n, E) in ((1, 0.7), (5, 3.0), (13, 6.6))
        pk = [E^i / factorial(i) for i in 0:n]; @test MO.erlang_b(n, E) ≈ pk[end] / sum(pk) rtol = 1e-12        # state probabilities of n servers
    end
    E = MO.offered_load(91, 0.01); @test MO.erlang_b(91, E) ≈ 0.01 rtol = 1e-6
    @test MO.offered_load(fill(13, 7), fill(1 / 7, 7), 0.01) ≈ 7 * MO.offered_load(13, 0.01) rtol = 1e-9
    z = [1 / i for i in 1:7]; z ./= sum(z); m, o = MO.sized_partition(91, z, 0.01)
    @test sum(m) == 91 && issorted(m; rev = true) && MO.offered_load(fill(13, 7), z, 0.01) < o < E
    for i in 1:7, j in 1:7                                                                       # no exchange of one engine is better
        i == j && continue; q = copy(m); q[i] += 1; q[j] -= 1; @test MO.refused(q, z, o) >= MO.refused(m, z, o) - 1e-12
    end
    @test MO.change_us(19.7, 1971.0) == 1971.0 && MO.change_us(76.4, 62.0) == 124.0
    @test MO.reload_us(151_474_176, 100.0) ≈ 1514.74 rtol = 1e-5
    @test MO.lost_share(100.0, 9, 100.0) ≈ 0.1
end
