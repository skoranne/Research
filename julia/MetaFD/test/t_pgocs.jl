# Projective-plane optical circuit switch (src/pgocs.jl, add-on module PGOCS): plane construction, route compiler,
# conflict-free buckets, crossing counts, loss budget.
# References: incidence axioms of PG(2,q) (every two points on one line, every two lines meet in one point) and
# brute-force O(E^2) crossing counts; goldens from results/pg_ocs/plane.txt (scripts/86_pg_ocs.jl plane).
addon("pgocs.jl")
using Random, Statistics
const PG = PGOCS

"Crossings of every edge of a two-column drawing by the O(E^2) definition."
pg_brute_crossings(l, r) = [count(f -> (l[f] - l[e]) * (r[f] - r[e]) < 0, eachindex(l)) for e in eachindex(l)]

@testset "pgocs: Singer difference sets are perfect; plane axioms" begin
    for q in (2, 3, 4, 5, 7, 8, 9, 11, 13)
        D = PG.singer_difference_set(q); n = q^2 + q + 1
        @test length(D) == q + 1
        @test PG.is_perfect_difference_set(D, n)
    end
    @test PG.is_perfect_difference_set([0, 1, 3], 7)                 # the Fano plane of the paper's example
    @test !PG.is_perfect_difference_set([0, 1, 2], 7)                # negative: difference 1 occurs twice
    @test_throws ArgumentError PG.singer_difference_set(6)           # no construction for non-prime-powers
    @test_throws ArgumentError PG.Plane(2, [0, 1, 2])
    for q in (2, 3, 4, 5)
        P = PG.Plane(q); n = P.n
        L = [PG.points_on_line(P, k) for k in 0:n-1]
        @test all(length(l) == q + 1 for l in L)
        @test all(count(l -> i in l && j in l, L) == 1 for i in 0:n-1 for j in i+1:n-1)      # two points, one line
        @test all(length(intersect(L[a], L[b])) == 1 for a in 1:n for b in a+1:n)            # two lines, one point
        @test all(i in L[k+1] && j in L[k+1] for i in 0:n-1 for j in 0:n-1 if i != j
                  for k in (PG.line_through(P, i, j),))                                     # the O(1) lookup
        @test all(sort(PG.lines_through(P, i)) == [k for k in 0:n-1 if i in L[k+1]] for i in 0:n-1)
    end
    @test_throws ArgumentError PG.line_through(PG.Plane(2), 3, 3)
    # conflict-free connection patterns of Sec. 4.3 for PG(2,2): C_d = {(P_k, M_{k+d})}, d in D, are perfect matchings
    P = PG.Plane(2)
    @test all(sort([mod(k + d, 7) for k in 0:6]) == collect(0:6) for d in P.D)
end

@testset "pgocs: compile / trace / verify, strict-sense non-blocking, negative cases" begin
    rng = MersenneTwister(7)
    for (q, g, hub) in ((2, 1, :sas), (3, 2, :xbar), (4, 3, :sas), (7, 1, :sas))
        F = PG.Fabric(q; g = g, hub = hub); N = PG.nports(F)
        @test N == g * (q^2 + q + 1)
        for _ in 1:10
            perm = randperm(rng, N)
            pr = PG.compile(F, perm)
            @test PG.verify(F, pr, perm)
            @test count(>=(0), pr.hub) == N                           # one hub cross-point per connection
        end
        id = collect(1:N); @test PG.verify(F, PG.compile(F, id), id)  # same-point connections (free choice of line)
        # incremental set-up: adding connections one by one never changes the elements of the earlier ones
        perm = randperm(rng, N); part = zeros(Int, N); prev = PG.compile(F, part)
        ok = true
        for a in randperm(rng, N)
            part[a] = perm[a]; cur = PG.compile(F, part)
            for a2 in 1:N
                (part[a2] != 0 && a2 != a) || continue
                ok &= cur.sel_in[a2] == prev.sel_in[a2] && PG.trace(F, cur, a2) == part[a2]
            end
            prev = cur
        end
        @test ok
        pr = PG.compile(F, part); @test PG.trace(F, PG.compile(F, zeros(Int, N)), 1) == 0
        bad = copy(perm); bad[2] = bad[1]
        @test_throws ArgumentError PG.compile(F, bad)                 # two inputs to one output
        @test_throws ArgumentError PG.compile(F, perm[1:end-1])
        pr2 = PG.compile(F, perm); pr2.sel_out[perm[1]] = -1
        @test !PG.verify(F, pr2, perm)                                # a mis-set output selector is detected
    end
    # failed hub: different-point connections through it are lost, same-point ones are re-routed
    F = PG.Fabric(3)
    k = PG.route(F, 1, 2)[1]
    @test PG.route(F, 1, 2; avoid = (k,)) === nothing
    @test_throws ArgumentError PG.compile(F, [2; 1; zeros(Int, F.N - 2)]; avoid = (k,))
    k1 = PG.route(F, 1, 1)[1]; @test PG.route(F, 1, 1; avoid = (k1,))[1] != k1
end

@testset "pgocs: conflict-free buckets partition a permutation" begin
    rng = MersenneTwister(3)
    F = PG.Fabric(5); perm = randperm(rng, F.N)
    B = PG.buckets(F, perm)
    @test sort(reduce(vcat, values(B))) == collect(1:F.N)
    @test all(d1 in F.P.D && d2 in F.P.D for (d1, d2) in keys(B))
    for ((d1, d2), as) in B                                           # distinct hubs, input points, output points
        hubs = [PG.route(F, a, perm[a])[1] for a in as]
        @test allunique(hubs) && allunique(as) && allunique(perm[as])
        @test all(mod(PG.point_of(F, a) - k, F.P.n) == d1 for (a, k) in zip(as, hubs))
    end
end

@testset "pgocs: crossing counts, path metrics, budget, down-selection" begin
    rng = MersenneTwister(11)
    l = randperm(rng, 60) .- 1; r = randperm(rng, 60) .- 1
    @test PG.bipartite_crossings(l, r) == pg_brute_crossings(l, r)
    @test sum(PG.bipartite_crossings(collect(0:9), collect(9:-1:0))) == 90        # reversal: every pair crosses
    @test all(==(0), PG.bipartite_crossings(collect(0:9), collect(0:9)))
    F = PG.Fabric(3; g = 2, hub = :sas); q1 = 4
    # long-haul table against the brute-force count on the explicit terminal lists
    le = Int[]; re = Int[]
    for a in 1:F.N, b in 0:q1-1
        k = F.branch[PG.point_of(F, a)+1, b+1]
        push!(le, (a - 1) * q1 + b); push!(re, F.lpos[k+1] * F.H + PG.terminal(F, k, a))
    end
    @test allunique(re)
    @test vec(permutedims(F.xlong)) == pg_brute_crossings(le, re)
    # switch-and-select hub mesh: edge (ti, to) joins left terminal ti H + to to right terminal to H + ti
    H = F.H; ml = [ti * H + to for ti in 0:H-1 for to in 0:H-1]; mr = [to * H + ti for ti in 0:H-1 for to in 0:H-1]
    xb = reshape(pg_brute_crossings(ml, mr), H, H)                     # xb[to+1, ti+1]
    for (a, b) in ((1, 5), (3, 3), (7, 20), (26, 2))
        k, ri, ro, ti, to = PG.route(F, a, b)
        m = PG.path_metrics(F, a, b)
        @test m[1] == 2 * 2 + 2 * 3                                    # 1x4 trees + 1x8 trees
        @test m[2] == xb[to+1, ti+1]
        @test m[3] == F.xlong[a, ri+1] + F.xlong[b, ro+1]
    end
    Fx = PG.Fabric(3; g = 2, hub = :xbar)
    k, ri, ro, ti, to = PG.route(Fx, 4, 9)
    @test PG.path_metrics(Fx, 4, 9)[1:2] == (4 + to + (Fx.H - 1 - ti) + 1, 0)
    @test PG.element_counts(F) == (selectors = 2 * 26 * 3, hub_each = 2 * 8 * 7, hubs = 13, total = 156 + 13 * 112,
                                   longhaul = 2 * 26 * 4)
    # budget: additive in each term
    B0 = PG.Budget(il_fiber = 0, il_mzi = 0, il_x_hub = 0, il_x_long = 0, alpha_dev = 0, alpha_long = 0)
    m = PG.path_metrics(F, 7, 20)
    @test PG.path_il(F, B0, 7, 20) == 0
    @test PG.path_il(F, PG.Budget(il_fiber = 0.5, il_mzi = 0.1, il_x_hub = 0.02, il_x_long = 0.003, il_via = 0.05, n_via = 4,
                                  alpha_dev = 0, alpha_long = 0), 7, 20) ≈ 1 + 0.1m[1] + 0.02m[2] + 0.003m[3] + 0.2
    @test PG.path_il(F, PG.Budget(il_fiber = 0, il_mzi = 0, il_x_hub = 0, il_x_long = 0, alpha_dev = 2, alpha_long = 0), 7, 20) ≈
          2 * m[1] * 400e-4                                            # 400 um of Si per stage at 2 dB/cm
    # block floorplan: 1612 elements x 400 um x 25 um at fill 0.5; hub block from its 112 elements
    Bg = PG.Budget(); fp = PG.footprint(F, Bg)
    @test fp.area_mm2 ≈ 1612 * 0.4 * 0.025 / 0.5
    @test fp.side_mm ≈ sqrt(32.24) && fp.hub_side_mm ≈ sqrt(112 * 0.01 / 0.5)
    @test PG.footprint(F, PG.Budget(fill = 0.25)).side_mm ≈ 2 * fp.side_mm / sqrt(2)
    @test F.dmax == maximum(F.dlong)
    ld, ll = PG.path_lengths(F, Bg, m)
    @test ld ≈ m[1] * 400e-4
    @test ll ≈ 0.1 * (fp.side_mm * (1 + m[4] / F.dmax) + fp.hub_side_mm * (0.5 + m[5] / (F.H - 1)^2))
    lens = [PG.path_lengths(F, Bg, PG.path_metrics(F, a, b))[2] for a in 1:F.N, b in 1:F.N]
    @test 0.1 * (fp.side_mm + 0.5fp.hub_side_mm) <= minimum(lens) && maximum(lens) <= 0.1 * (3fp.side_mm + 1.5fp.hub_side_mm)
    @test PG.path_lengths(Fx, Bg, PG.path_metrics(Fx, 4, 9))[2] ≈ 0.1 * PG.footprint(Fx, Bg).side_mm * (1 + PG.path_metrics(Fx, 4, 9)[4] / Fx.dmax)
    IL = PG.il_matrix(F, PG.Budget())
    rows, cols = PG.downselect(IL, 20)
    @test length(rows) == 20 && length(cols) == 20 && allunique(rows) && allunique(cols)
    @test maximum(IL[rows, cols]) <= maximum(IL)
    @test mean(IL[rows, cols]) < mean(IL)
    # monolithic references
    @test PG.monolithic_metrics(136, :sas).x_worst == 135^2
    @test PG.monolithic_metrics(136, :xbar).stages_worst == 271
    @test PG.monolithic_metrics(256, :benes).stages_worst == 15 && !PG.monolithic_metrics(256, :benes).strict
    @test_throws ArgumentError PG.monolithic_metrics(8, :foo)
    # strict-sense Clos (m = 2 n1 - 1): 17 ingress switches 8 x 15, 15 middle switches 17 x 17
    c = PG.clos_metrics(136, 8; kind = :sas)
    @test (c.r, c.m, c.stages_worst, c.x_long_worst, c.longhaul) == (17, 15, 2 * (3 + 4) + 2 * 5, 2 * 16 * 14, 2 * 17 * 15)
    @test c.x_dev_worst == 2 * 7 * 14 + 16 * 16
    @test PG.clos_metrics(136, 8; kind = :xbar).stages_worst == 2 * (8 + 15 - 1) + 33
    @test_throws ArgumentError PG.clos_metrics(136, 8; kind = :benes)
    # propagation lengths of the references on the block floorplan (400 um x 25 um per element, fill 0.5)
    Bg = PG.Budget(); side(n) = sqrt(n * 0.4 * 0.025 / 0.5)
    L = PG.monolithic_lengths(136, :sas, Bg)
    @test L.side_mm ≈ side(2 * 136 * 135) && L.dev_worst ≈ 16 * 0.04 && L.route_worst ≈ 0.15 * L.side_mm && L.route_mean ≈ L.side_mm / 12
    L = PG.monolithic_lengths(136, :xbar, Bg)
    @test (L.route_worst, L.route_mean) == (0.0, 0.0) && L.dev_worst ≈ 271 * 0.04 && L.dev_mean ≈ 136 * 0.04
    L = PG.monolithic_lengths(256, :benes, Bg)                         # 8 recursion levels: S (1 + 1/2 + ... + 1/64)
    @test L.route_worst ≈ 0.1 * L.side_mm * (2 - 1 / 64) && L.route_mean ≈ L.route_worst / 2
    L = PG.clos_lengths(136, 8, Bg; kind = :sas)
    @test L.side_mm ≈ side(c.switches)
    @test L.route_worst ≈ 0.15 * (2 * L.side_mm + 2 * side(8 * 14 + 15 * 7) + side(2 * 17 * 16)) && L.route_mean ≈ L.route_worst * 5 / 9
    @test L.dev_worst ≈ 24 * 0.04
    Lx = PG.clos_lengths(136, 8, Bg; kind = :xbar)
    @test Lx.route_worst ≈ 0.15 * 2 * Lx.side_mm && Lx.dev_worst ≈ 77 * 0.04
    @test_throws ArgumentError PG.Fabric(3; hub = :foo)
    # goldens: PG(2,13) in label order (results/pg_ocs/plane.txt)
    F13 = PG.Fabric(13)
    golden("pgocs", "pg13_xlong_max" => maximum(F13.xlong), "pg13_xlong_sum" => sum(F13.xlong),
           "pg13_elements" => PG.element_counts(F13).total)
end
