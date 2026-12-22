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

"Independent propagation of unit power from input a through explicit element states (recursion over every tree node)."
function pg_propagate(F, perm, E, a)
    P = F.P; q1 = P.q + 1; ds = PG.clog2(q1); dh = PG.clog2(F.H); N = F.N
    st_in = Dict{Tuple{Int,Int,Int},Int}(); st_out = Dict{Tuple{Int,Int,Int},Int}()        # (port, level, prefix) -> state
    st_dm = Dict{NTuple{4,Int},Int}(); st_mx = Dict{NTuple{4,Int},Int}()                    # (hub, terminal, level, prefix)
    setpath!(d, key, depth, code) = for l in depth-1:-1:0; d[(key..., l, code >> (l + 1))] = (code >> l) & 1; end
    for x in 1:N
        y = perm[x]; y == 0 && continue
        k, ri, ro, ti, to = PG.route(F, x, y)
        setpath!(st_in, (x,), ds, ri); setpath!(st_out, (y,), ds, ro); setpath!(st_dm, (k, ti), dh, to); setpath!(st_mx, (k, to), dh, ti)
    end
    "power at every leaf of a 1 x m tree fed with p"
    function split(d, key, depth, p)
        local res = zeros(2^depth)
        function down(l, prefix, pw)
            l < 0 && (res[prefix+1] = pw; return)
            s = get(d, (key..., l, prefix), 0)
            for c in 0:1; down(l - 1, 2prefix + c, pw * (c == s ? E.t[s+1] : E.leak[s+1])); end
        end
        down(depth - 1, 0, p); res
    end
    "power at the trunk of an m x 1 tree given the power at every leaf"
    function merge(d, key, depth, leaves)
        function up(l, prefix)
            l < 0 && return leaves[prefix+1]
            s = get(d, (key..., l, prefix), 0)
            sum(up(l - 1, 2prefix + c) * (c == s ? E.t[s+1] : E.leak[s+1]) for c in 0:1)
        end
        up(depth - 1, 0)
    end
    out = zeros(N); i = PG.point_of(F, a)
    leaf = split(st_in, (a,), ds, 1.0)
    hub_out = Dict{Tuple{Int,Int},Vector{Float64}}()                 # (hub, out terminal) -> power per mux leaf
    for r in 0:P.q
        k = F.branch[i+1, r+1]; u = PG.terminal(F, k, a)
        dm = split(st_dm, (k, u), dh, leaf[r+1])
        for v in 0:F.H-1; get!(hub_out, (k, v), zeros(2^dh))[u+1] += dm[v+1]; end
    end
    arrive = Dict{Int,Vector{Float64}}()                             # output port -> power per selector leaf
    for ((k, v), lv) in hub_out
        pt = PG.points_on_line(P, k)[v÷F.g+1]; b = pt * F.g + v % F.g + 1
        get!(arrive, b, zeros(2^ds))[F.rank[pt+1, k+1]+1] += merge(st_mx, (k, v), dh, lv)
    end
    for (b, lv) in arrive; out[b] = merge(st_out, (b,), ds, lv); end
    out
end

@testset "pgocs: element model, tree gain, transfer matrix against an explicit propagation, crosstalk" begin
    E = PG.ElementModel(0.4; il_dc_dB = 0.05, floor_dB = -30)
    a = 10^(-0.01)
    @test E.leak[2] ≈ a * 0.04 && E.t[2] ≈ a * 0.96 && E.leak[1] ≈ a * 1e-3 && E.t[1] ≈ a * (1 - 1e-3)
    @test all(E.t .+ E.leak .≈ a)                                   # an element passes on the fraction a in either state
    E5 = PG.ElementModel(0.5; floor_dB = -300); @test E5.t == (1.0, 1.0) && all(E5.leak .< 1e-29)
    @test_throws ArgumentError PG.ElementModel(1.0)
    @test PG.tree_gain(E, 0, -1, 0) == 1
    @test PG.tree_gain(E, 3, 5, 5) ≈ E.t[2] * E.t[1] * E.t[2]       # 5 = 101: cross, bar, cross
    @test PG.tree_gain(E, 3, 5, 4) ≈ E.t[2] * E.t[1] * E.leak[2]    # sibling of the selected leaf
    @test PG.tree_gain(E, 3, 5, 1) ≈ E.leak[2] * E.t[1] * E.leak[1] # off the path after the first element: idle elements
    @test PG.tree_gain(E, 3, -1, 0) ≈ E.t[1]^3
    for sel in (-1, 0, 3, 6)                                         # energy: the leaves of a full tree share a^depth
        @test sum(PG.tree_gain(E, 3, sel, l) for l in 0:7) ≈ a^3
    end
    rng = MersenneTwister(21)
    for (q, g) in ((2, 1), (2, 3), (3, 2))
        F = PG.Fabric(q; g = g, hub = :sas); perm = randperm(rng, F.N); perm[1:2] .= 0     # two idle inputs
        X = PG.transfer_matrix(F, perm, E)
        @test all(X[a, :] ≈ pg_propagate(F, perm, E, a) for a in 3:F.N)                    # every waveguide followed
        @test all(iszero, X[1:2, :])
        @test maximum(sum(X; dims = 2)) <= a^(2 * PG.clog2(q + 1) + 2 * PG.clog2(F.H)) + 1e-12
        Xi = PG.transfer_matrix(F, perm, E5)                                               # ideal elements: a permutation matrix
        @test all(isapprox(Xi[x, y], perm[x] == y ? 1.0 : 0.0; atol = 1e-25) for x in 1:F.N, y in 1:F.N)
        r = PG.crosstalk(F, perm, E)
        @test r.outputs == perm[3:end] && length(r.xt_dB) == F.N - 2
        # the signal path alone; ports at one point also receive fourth-order light through the other hubs
        @test all(isapprox(r.il_dB[j], PG.element_il(F, E, j + 2, perm[j+2]); atol = 1e-3) for j in 1:F.N-2)
        @test all(r.coherent_dB .>= r.xt_dB .- 1e-9) && r.worst_dB == maximum(r.xt_dB)
    end
    @test_throws ArgumentError PG.transfer_matrix(PG.Fabric(2; hub = :xbar), collect(1:7), E)
    @test_throws ArgumentError PG.transfer_matrix(PG.Fabric(2), collect(1:6), E)
    # crosstalk is second order in the element leak: 10 dB less leak, about 20 dB less crosstalk
    F = PG.Fabric(5; g = 2); perm = randperm(rng, F.N)
    e1 = PG.ElementModel(0.5 + 0.05; floor_dB = -200); e2 = PG.ElementModel(0.5 + 0.05 / sqrt(10); floor_dB = -200)
    @test 10log10(e1.leak[2] / e2.leak[2]) ≈ 10 atol = 1e-6
    @test PG.crosstalk(F, perm, e1).worst_dB - PG.crosstalk(F, perm, e2).worst_dB ≈ 20 atol = 0.5
    @test PG.crosstalk(F, perm, e1).worst_dB < 2 * 10log10(e1.leak[2]) + 10log10(F.H)      # second order, at most H aggressors
    # the search returns a full permutation of the given ports and its own value
    ins = collect(3:F.N); outs = collect(1:F.N-2)
    pw, xw = PG.worst_crosstalk(F, e1, ins, outs; restarts = 2, sweeps = 1, seed = 4)
    @test sort(pw[ins]) == outs && all(iszero, pw[1:2]) && xw == PG.crosstalk(F, pw, e1).worst_dB
    @test xw >= minimum(PG.crosstalk(F, (p = zeros(Int, F.N); p[ins] .= shuffle(MersenneTwister(s), outs); p), e1).worst_dB for s in 1:5)
    @test (PG.worst_crosstalk(F, e1, ins, outs; restarts = 2, sweeps = 1, seed = 4)[2]) == xw       # deterministic
    @test_throws ArgumentError PG.worst_crosstalk(F, e1, ins, outs[1:3])
    # element loss inside the budget
    B = PG.Budget(); M0 = PG.il_matrix(F, B); M1 = PG.il_matrix(F, B, e1)
    @test M1[3, 7] ≈ M0[3, 7] - PG.path_metrics(F, 3, 7)[1] * B.il_mzi + PG.element_il(F, e1, 3, 7)
    @test PG.il_matrix(F, PG.Budget(il_mzi = 0.0), E5) ≈ PG.il_matrix(F, PG.Budget(il_mzi = 0.0))
end

@testset "pgocs: polarisation diversity and the fabric of whole switches" begin
    p = PG.polarisation_diversity(5.0; il_pbs_te = 0.1, il_pbs_tm = 0.2, leak_te_dB = -15.0, leak_tm_dB = -20.0, il_rot = 0.3)
    @test (p.il_te, p.il_tm) == (5.2, 6.0) && p.pdl ≈ 0.8 && p.il_worst == 6.0 && (p.wrong_path_te_dB, p.wrong_path_tm_dB) == (-30.0, -40.0)
    p2 = PG.polarisation_diversity(5.0; il_pbs_te = 0.1, il_pbs_tm = 0.2, leak_te_dB = -15.0, leak_tm_dB = -20.0, il_rot = 0.3, cascade = 2)
    @test p2.il_te ≈ 5.4 && p2.il_tm ≈ 6.4 && p2.wrong_path_te_dB == -60.0
    @test_throws ArgumentError PG.polarisation_diversity(5.0; il_pbs_te = 0, il_pbs_tm = 0, leak_te_dB = 0, leak_tm_dB = 0, il_rot = 0, cascade = 0)
    p3 = PG.polarisation_diversity(5.0; il_pbs_te = 0.1, il_pbs_tm = 0.2, leak_te_dB = -15.0, leak_tm_dB = -20.0, il_rot = 0.3, cascade = 3, cascade_te = 1)
    @test p3.il_te ≈ 5.2 && p3.il_tm ≈ 5.0 + 6 * 0.2 + 0.6 && p3.wrong_path_te_dB == -90.0 && p3.wrong_path_tm_dB == -40.0   # arms cascade separately
    @test_throws ArgumentError PG.polarisation_diversity(5.0; il_pbs_te = 0, il_pbs_tm = 0, leak_te_dB = 0, leak_tm_dB = 0, il_rot = 0, cascade_te = 0)
    m = PG.modular_metrics(7, 136; il_hub = 2.0, il_selector = 0.5)
    @test (m.g, m.ports, m.hubs, m.hub_ports_used, m.selector_ways, m.selectors, m.hub_hops) == (17, 969, 57, 136, 8, 1938, 1) && m.il == 3.0
    @test PG.modular_metrics(16, 136; il_hub = 2.0, il_selector = 0.0).ports == 273 * 8
    @test_throws ArgumentError PG.modular_metrics(6, 136; il_hub = 2.0, il_selector = 0.0)          # no plane of order 6 is built
    @test_throws ArgumentError PG.modular_metrics(7, 6; il_hub = 2.0, il_selector = 0.0)
    c = PG.clos_of_modules(136; il_hub = 2.0)
    @test (c.ports, c.hubs, c.hub_hops, c.il) == (68 * 136, 2 * 136 + 135, 3, 6.0)
end

@testset "pgocs: the plane on a torus, Baer subplanes, the dual lookup" begin
    @test PG.torus_dims(21) == [3, 7] && PG.torus_dims(273) == [3, 7, 13] && PG.torus_dims(31) == [31] && PG.torus_dims(91) == [7, 13]
    @test all(PG.torus_index(PG.torus_coords(i, (7, 13)), (7, 13)) == i for i in 0:90)                  # Chinese remainder theorem
    @test PG.torus_coords(57, (7, 13)) == (1, 5) && PG.ring_offset(12, 13) == -1 && PG.ring_offset(6, 13) == 6 && PG.ring_offset(-3, 7) == -3
    @test_throws ArgumentError PG.torus_index((1, 2, 3), (7, 13, 2))
    for q in (4, 9, 16)
        P = PG.Plane(q); r = isqrt(q); cs = PG.baer_cosets(P)
        @test length(cs) == q - r + 1 && all(length(c) == q + r + 1 for c in cs) && sort(reduce(vcat, cs)) == collect(0:P.n-1)
        @test all(unique(PG.line_profile(P, c)) == [1, r + 1] for c in cs)                              # every line: 1 or sqrt(q)+1 points
        @test all(PG.is_blocking_set(P, c) && PG.is_subplane(P, c, r) for c in cs)
        @test sort([count(in(Set(c)), PG.points_on_line(P, 0)) for c in cs]) == [ones(Int, q - r); r + 1]
    end
    P = PG.Plane(4)
    @test !PG.is_blocking_set(P, [0, 1]) && !PG.is_subplane(P, collect(0:6), 2) && PG.is_blocking_set(P, PG.points_on_line(P, 5))
    @test_throws ArgumentError PG.baer_cosets(PG.Plane(5))
    for q in (2, 5, 9)
        P = PG.Plane(q); n = P.n
        @test all(PG.point_on(P, a, b) == only(intersect(PG.points_on_line(P, a), PG.points_on_line(P, b))) for a in 0:n-1 for b in 0:n-1 if a != b)
    end
    @test_throws ArgumentError PG.point_on(PG.Plane(2), 3, 3)
end

@testset "pgocs: incidence switch, torus network, torus floorplan" begin
    m = PG.incidence_metrics(9; lanes = 3)
    @test (m.n, m.degree, m.fibres, m.elements, m.stages, m.matchings, m.nodes, m.bipartite_moore) == (91, 10, 2730, 2 * 91 * 9 * 3, 8, 10, 182, 182)
    @test_throws ArgumentError PG.incidence_metrics(6)
    E = PG.ElementModel(0.42; il_dc_dB = 0.01, floor_dB = -30); P = PG.Plane(4); n = P.n; d = PG.clog2(5)
    att = [mod(k + P.D[2], n) for k in 0:n-1]                              # a Singer matching
    X = PG.incidence_transfer(P, att, E)
    @test all((X[k+1, p+1] > 0) == (mod(p - k, n) in P.D) for k in 0:n-1, p in 0:n-1)                   # light only along incidences
    for k in (0, 7, 20)
        pts = PG.points_on_line(P, k); sk = searchsortedfirst(pts, att[k+1]) - 1
        ks = sort(PG.lines_through(P, att[k+1])); sp = searchsortedfirst(ks, k) - 1
        @test X[k+1, att[k+1]+1] ≈ PG.tree_gain(E, d, sk, sk) * PG.tree_gain(E, d, sp, sp)              # the connection: both trees selected
        @test sum(X[k+1, :]) <= (10^(-0.002))^d + 1e-12                                                 # a tree cannot create power
    end
    r = PG.incidence_crosstalk(P, att, E)
    @test r.il_max_dB ≈ maximum(-10log10(X[k+1, att[k+1]+1]) for k in 0:n-1)
    @test r.worst_dB < 2 * 10log10(E.leak[2]) + 10log10(P.q)                                            # second order, q other processors
    e2 = PG.ElementModel(0.5 + 0.08 / sqrt(10); il_dc_dB = 0.01, floor_dB = -200); e1 = PG.ElementModel(0.42; il_dc_dB = 0.01, floor_dB = -200)
    @test PG.incidence_crosstalk(P, att, e1).worst_dB - PG.incidence_crosstalk(P, att, e2).worst_dB ≈ 20 atol = 0.7
    idle = copy(att); idle[1] = -1
    @test all(iszero, PG.incidence_transfer(P, idle, E)[1, :])
    bad = copy(att); bad[1] = mod(first(setdiff(0:n-1, PG.points_on_line(P, 0))), n)
    @test_throws ArgumentError PG.incidence_transfer(P, bad, E)                                         # not incident
    two = copy(att); two[2] = att[1]
    @test_throws ArgumentError PG.incidence_transfer(P, two, E)                                         # one module, two processors
    @test PG.torus_network_metrics(4, 3) == (nodes = 64, degree = 6, diameter = 6) && PG.torus_network_metrics(3, 5).diameter == 5
    @test [PG.fold_position(x, 7) for x in 0:6] == [0, 2, 4, 6, 5, 3, 1] && sort([PG.fold_position(x, 6) for x in 0:5]) == collect(0:5)
    @test all(abs(PG.fold_position(x, 13) - PG.fold_position(mod(x + 1, 13), 13)) <= 2 for x in 0:12)   # ring neighbours stay two apart
    # torus floorplan: totals against a direct count of H/V wire pairs per cell
    F = PG.Fabric(4; g = 2); a, b = 3, 7; w = 2 * F.g
    x, len = PG.torus_layout(F)
    cell(i) = (PG.fold_position(mod(i, a), a) + 1, PG.fold_position(mod(i, b), b) + 1)
    H = zeros(Int, a, b); V = zeros(Int, a, b); segs = Dict()
    for i in 0:20, k in PG.lines_through(F.P, i)
        (x1, y1) = cell(i); (x2, y2) = cell(F.lpos[k+1])
        for cx in min(x1, x2):max(x1, x2); H[cx, y1] += w; end
        for cy in min(y1, y2):max(y1, y2); V[x2, cy] += w; end
        segs[(i, k)] = (x1, y1, x2, y2)
    end
    for (p, r) in ((1, 0), (9, 3), (40, 4))
        i = PG.point_of(F, p); k = F.branch[i+1, r+1]; (x1, y1, x2, y2) = segs[(i, k)]
        @test x[p, r+1] == sum(V[cx, y1] for cx in min(x1, x2):max(x1, x2)) + sum(H[x2, cy] for cy in min(y1, y2):max(y1, y2)) - 2w
        @test len[p, r+1] == abs(x1 - x2) + abs(y1 - y2) + 1
    end
    @test_throws ArgumentError PG.torus_layout(PG.Fabric(5))                                           # n = 31 is prime: a ring, not a torus
    B = PG.Budget(); Es = [PG.ElementModel(0.5; floor_dB = -40)]
    IL = PG.il_matrix_layout(F, B, Es, x, len)
    m = PG.path_metrics(F, 3, 30); _, ri, ro, ti, to = PG.route(F, 3, 30); fp = PG.footprint(F, B)
    @test IL[3, 30] ≈ 2 + PG.element_il(F, Es[1], 3, 30) + m[2] * B.il_x_hub + (x[3, ri+1] + x[30, ro+1]) * B.il_x_long +
                      m[1] * 400e-4 * B.alpha_dev + 0.1 * (len[3, ri+1] + len[30, ro+1] + fp.hub_side_mm * (0.5 + abs(ti - to) / (F.H - 1))) * B.alpha_long
end
