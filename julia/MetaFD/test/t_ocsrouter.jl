# OCSRouter (src/ocs_router.jl, add-on on PGOCS and OCSCAD): cyclic configurations and routes on them, character
# spectrum and expansion bounds, multipliers, group-generated connection patterns, the stage bound, and the
# protocol compiler. References: the incidence axioms checked by brute force, the orthogonality of characters, a
# brute-force crossing count, Hall's multiplier theorem, and the traced state of the switch.
addon("pgocs.jl"); addon("ocs_cad.jl"); addon("ocs_router.jl")
const RT = OCSRouter

@testset "ocsrouter: configurations and routes" begin
    @test RT.is_configuration(7, [0, 1, 3]) && !RT.is_configuration(7, [0, 1, 2]) && !RT.is_configuration(8, [0, 4]) && !RT.is_configuration(7, [0, 7])
    @test_throws ArgumentError RT.cyclic_config(13, [0, 1, 2, 5])                       # 1 - 0 = 2 - 1
    for q in (2, 3, 4, 5)
        C = RT.plane_config(q); p = RT.config_params(C); n = C.n
        @test (p.n, p.k, p.deficiency, p.linear_space, p.flags) == (q^2 + q + 1, q + 1, 0, true, n * (q + 1))
        @test all(C.joint[i+1, j+1] == PGOCS.line_through(PGOCS.Plane(q), i, j) for i in 0:n-1 for j in 0:n-1 if i != j)
        @test RT.config_diameter(C) == 1 && RT.levi_girth(C) == 6
    end
    C = RT.cyclic_config(136, [0, 1, 3, 7, 12, 20]); p = RT.config_params(C)
    @test (p.k, p.collinear_with_a_point, p.deficiency, p.linear_space) == (6, 30, 105, false)
    cnt = [count(j -> C.joint[1, j+1] >= 0, 1:135)]; @test cnt[1] == 30
    for j in (5, 40, 68, 101)                                                           # every hop is a line through both of its points; hops chain
        r = RT.config_route(C, 0, j)
        @test r[1][2] == 0 && r[end][3] == j && all(r[h][3] == r[h+1][2] for h in 1:length(r)-1)
        @test all(mod(u - l, 136) in C.base && mod(v - l, 136) in C.base for (l, u, v) in r)
        @test (length(r) == 1) == (C.joint[1, j+1] >= 0)
    end
    @test RT.config_diameter(C) == 4 && RT.config_route(C, 3, 3) == NTuple{3,Int}[] && RT.levi_girth(C) == 6
    @test RT.levi_girth(RT.cyclic_config(9, [0, 1])) == 18                              # k = 2: the incidence graph is one cycle
    @test_throws ArgumentError RT.config_route(C, 0, 136)
    @test_throws ArgumentError RT.config_route(RT.cyclic_config(8, [0, 2]), 0, 1)      # even and odd points never meet
end

@testset "ocsrouter: characters, expansion, crossings, multipliers" begin
    for q in (2, 3, 4, 5, 7)
        D = PGOCS.singer_difference_set(q); n = q^2 + q + 1
        @test all(x -> isapprox(x, q; atol = 1e-9), RT.character_spectrum(n, D))        # flat: a perfect difference set
        m = first.(RT.multipliers(n, D)); p = PGOCS.prime_power(q)[1]
        @test p in m && 1 in m && all(mod(a * b, n) in m for a in m for b in m)         # Hall's theorem; a group
        @test all(sort(mod.(t .* D, n)) == sort(mod.(D .+ c, n)) for (t, c) in RT.multipliers(n, D))
        b = RT.expansion_bounds(n, D)
        @test b.lambda ≈ sqrt(q) && b.bisection ≈ 2 * (q + 1 - sqrt(q)) * 2n / 9 && b.edges == n * (q + 1)
    end
    @test (2, 6) in RT.multipliers(7, [0, 1, 3]) && (4, 4) in RT.multipliers(7, [0, 1, 3])   # a translate of {1,2,4}: 2 B = B + 6, not B
    @test first.(RT.multipliers(136, [0, 1, 3, 7, 12, 20])) == [1]                         # a generic base block has no multiplier but 1
    sp = RT.character_spectrum(136, [0, 1, 3, 7, 12, 20])
    @test sum(sp) ≈ 136 * 6 - 36 && maximum(sp) > 20 && minimum(sp) < 1                 # Parseval; not flat: not a plane
    b = RT.expansion_bounds(183, PGOCS.singer_difference_set(13))
    @test b.crossings_spectral ≈ ((b.bisection - 2sqrt(366 * 196)) / 10)^2 && b.crossings_lemma ≈ (183 * 14)^3 / (64 * 366^2)
    @test RT.expansion_bounds(7, [0, 1, 3]).crossings_spectral == 0 && RT.expansion_bounds(7, [0, 1, 3]).crossings_lemma == 0
    # the two-column drawing against a brute-force count of crossing pairs of links
    for (q, t, c) in ((2, 1, 0), (3, 1, 0), (3, 2, 5))
        C = RT.plane_config(q); n = C.n; k = q + 1; ends = NTuple{2,Int}[]
        for l in 0:n-1
            ps = sort(RT.line_points(C, l); by = i -> mod(t * i, n))
            for (s, pt) in enumerate(ps)
                ls = sort(RT.point_lines(C, pt); by = x -> mod(x + c, n))
                push!(ends, (mod(l + c, n) * k + s - 1, mod(t * pt, n) * k + findfirst(==(l), ls) - 1))
            end
        end
        brute = count((ends[a][1] - ends[b][1]) * (ends[a][2] - ends[b][2]) < 0 for a in eachindex(ends) for b in a+1:length(ends))
        @test RT.levi_drawing_crossings(C; t = t, c = c) == brute
        @test RT.levi_drawing_crossings(C; t = t, c = c) >= RT.expansion_bounds(n, C.base).crossings_lemma
    end
    @test_throws ArgumentError RT.levi_drawing_crossings(RT.plane_config(4); t = 3)
end

@testset "ocsrouter: group patterns, stage bound" begin
    F = PGOCS.Fabric(3; g = 2); N = F.N; rr = RT.round_robin(F)
    @test length(rr) == N - 1 && allunique(rr)
    seen = zeros(Int, N, N)
    for (d, e) in rr
        pm = RT.group_round(F; d = d, e = e)
        @test sort(pm) == collect(1:N) && all(pm[a] != a for a in 1:N) && PGOCS.verify(F, PGOCS.compile(F, pm), pm)
        for a in 1:N; seen[a, pm[a]] += 1; end
        d != 0 && @test all(==(F.g), RT.hub_load(F, pm))                                # a translation loads every hub alike
    end
    @test all(seen[a, b] == (a == b ? 0 : 1) for a in 1:N, b in 1:N)                    # every ordered pair exactly once
    pm = RT.group_round(F; t = 3, d = 1)                                                # a multiplier of PG(2,3) with a shift
    @test allunique(filter(!=(0), pm)) && all(pm[a] == 0 || PGOCS.point_of(F, pm[a]) == mod(3 * PGOCS.point_of(F, a) + 1, 13) for a in 1:N)
    @test sum(RT.hub_load(F, pm)) == count(!=(0), pm)
    @test_throws ArgumentError RT.group_round(F; t = 13)
    @test RT.stage_lower_bound(136) == 15 && RT.stage_lower_bound(128) == 14 && RT.stage_lower_bound(2) == 2 && RT.stage_lower_bound(182) == 16
    # the bound is on a mean: check it on a small fabric, where every path of PG(2,2) with one port per point has 2 + 2 + 2 + 2 stages
    @test 2 * PGOCS.clog2(3) + 2 * PGOCS.clog2(3) >= 2 * log2(7)
    st, ds = RT.linear_space_stage_minimum(136)
    @test st == 16 && (31, 6, 6, 5) in ds && (136, 136, 1, 1) in ds                     # PG(2,5) x 5 and the single 136 x 136 switch both attain it
    @test all(2 * PGOCS.clog2(r) + 2 * PGOCS.clog2(k * g) == 16 && v * g >= 136 for (v, k, r, g) in ds)
    @test RT.linear_space_stage_minimum(64)[1] == 12 && RT.linear_space_stage_minimum(8)[1] == RT.stage_lower_bound(8)
    @test all(RT.linear_space_stage_minimum(N)[1] >= RT.stage_lower_bound(N) for N in (5, 13, 31, 100, 136, 200))
    s = RT.symmetry_report(F)
    @test OCSCAD.dget(s, "link_classes") == 4 && OCSCAD.dget(s, "multipliers") == [1, 3, 9] && OCSCAD.dget(OCSCAD.dget(s, "instances"), "hubs") == 13
end

@testset "ocsrouter: protocol compiler" begin
    F = PGOCS.Fabric(3; g = 2); N = F.N; IL = [1.0 + 0.01a + 0.001b for a in 1:N, b in 1:N]
    fr(ops...) = Dict{String,Any}("ops" => Any[ops...]); op(k; kw...) = Dict{String,Any}("op" => k, (String(a) => b for (a, b) in kw)...)
    proto = Dict{String,Any}("format" => RT.PROTOCOL_FORMAT, "slot_us" => 400.0, "frames" => Any[
        fr(op("connect"; pairs = Any[Any[1, 9], Any[2, 20], Any[5, 6]])),
        fr(op("release"; inputs = Any[2]), op("connect"; pairs = Any[Any[7, 20]])),
        fr(op("pattern"; kind = "translation", d = 4, e = 1)),
        fr(op("release_all"), op("pattern"; kind = "round_robin", round = 3)),
        fr()])
    tl = OCSCAD.json_parse(OCSCAD.json_string(RT.compile_protocol(F, proto; loss = IL, t_switch_us = 20.0)))
    @test tl["format"] == RT.TIMELINE_FORMAT && length(tl["frames"]) == 5 && tl["summary"]["verified"] && tl["summary"]["rearrangements"] == 0
    f1, f2, f3, f4, f5 = tl["frames"]
    @test [(r["input"], r["output"]) for r in f1["set"]] == [(1, 9), (2, 20), (5, 6)] && f1["circuits_up"] == 3
    @test f1["il_max_dB"] ≈ maximum(IL[a, b] for (a, b) in ((1, 9), (2, 20), (5, 6))) atol = 1e-4
    @test f2["cleared"] == [2] && [(r["input"], r["output"]) for r in f2["set"]] == [(7, 20)] && f2["circuits_untouched"] == 2
    pm = RT.group_round(F; d = 4, e = 1)                                                # the pattern only fills free ports: 1, 5, 7 and outputs 9, 6, 20 stay
    exp3 = [(a, pm[a]) for a in 1:N if !(a in (1, 5, 7)) && !(pm[a] in (9, 6, 20))]
    @test [(r["input"], r["output"]) for r in f3["set"]] == exp3 && f3["circuits_untouched"] == 3 && f3["circuits_up"] == 3 + length(exp3)
    @test f4["circuits_up"] == N && f4["hub_load_max"] == F.g && f5["set"] == [] && f5["guard_us"] == 0.0 && f4["guard_us"] == 20.0
    @test tl["summary"]["guard_fraction"] ≈ 0.05
    @test tl["summary"]["circuits_peak"] == N && tl["summary"]["stages_per_circuit"] == 2 * 2 + 2 * 3
    # each row carries the settings of the documented route: selector bits, hub terminals
    for r in f1["set"]
        k, ri, ro, ti, to = PGOCS.route(F, r["input"], r["output"])
        @test (r["hub"], r["hub_in"], r["hub_out"]) == (k, ti, to) && parse(Int, r["input_tree_bits"]; base = 2) == ri && parse(Int, r["output_tree_bits"]; base = 2) == ro
        @test parse(Int, r["hub_demux_bits"]; base = 2) == to
        @test r["il_dB"] ≈ IL[r["input"], r["output"]] atol = 1e-4
    end
    bad(frames...) = Dict{String,Any}("format" => RT.PROTOCOL_FORMAT, "frames" => Any[frames...])
    @test_throws ArgumentError RT.compile_protocol(F, bad(fr(op("connect"; pairs = Any[Any[1, 9], Any[2, 9]]))))          # output busy
    @test_throws ArgumentError RT.compile_protocol(F, bad(fr(op("connect"; pairs = Any[Any[1, 9]])), fr(op("connect"; pairs = Any[Any[1, 8]]))))   # input busy
    @test_throws ArgumentError RT.compile_protocol(F, bad(fr(op("teleport"))))
    @test_throws ArgumentError RT.compile_protocol(F, bad(fr(op("pattern"; kind = "round_robin", round = N))))
    @test_throws ArgumentError RT.compile_protocol(F, Dict{String,Any}("format" => "x", "frames" => Any[]))
    @test_throws ArgumentError RT.compile_protocol(F, bad(fr(op("connect"; pairs = Any[Any[1, 9]]))); ports_in = 2:N)       # not a port of this switch
    ok = RT.compile_protocol(F, bad(fr(op("connect"; pairs = Any[Any[1, 9]])), fr(op("release"; inputs = Any[1]), op("connect"; pairs = Any[Any[2, 9]]))))
    @test OCSCAD.dget(OCSCAD.dget(ok, "summary"), "verified")                           # a released output is free again
    ex = RT.example_protocol(F); te = RT.compile_protocol(F, OCSCAD.json_parse(OCSCAD.json_string(ex)))
    @test OCSCAD.dget(OCSCAD.dget(te, "summary"), "verified") && OCSCAD.dget(OCSCAD.dget(te, "summary"), "frames") == 6
end

@testset "ocsrouter: protection plane" begin
    for (q, g) in ((2, 1), (3, 2), (5, 5))
        PF = RT.ProtectedFabric(q; g = g); F = PF.work; n = F.P.n; N = F.N
        @test !(PF.t2 in first.(RT.multipliers(n, F.P.D))) && gcd(PF.t2, n) == 1
        @test isempty(intersect(Set(Set(PGOCS.points_on_line(F.P, k)) for k in 0:n-1), Set(Set(PGOCS.points_on_line(PF.prot.P, k)) for k in 0:n-1)))   # no common line
        ok = true; moved = 0
        for a in 1:min(N, 40), b in 1:N
            PGOCS.point_of(F, a) == PGOCS.point_of(F, b) && continue
            r1 = RT.protected_route(PF, a, b); @assert r1[1] == 1
            r2 = RT.protected_route(PF, a, b; failed = [(1, r1[2])])                # the working hub fails
            ok &= r2 !== nothing && r2[1] == 2 && PGOCS.point_of(F, a) in PGOCS.points_on_line(PF.prot.P, r2[2]) && PGOCS.point_of(F, b) in PGOCS.points_on_line(PF.prot.P, r2[2])
            ok &= RT.protected_route(PF, a, b; failed = [(1, r1[2]), (2, r2[2])]) === nothing    # both hubs of the pair: lost
            ok &= RT.protected_route(PF, a, b; failed = [(1, k) for k in 0:n-1])[1] == 2          # the whole working plane down
            moved += 1
        end
        @test ok && moved > 0
        r = RT.protection_report(PF)
        @test r.stages_protected == r.stages_single + 2 * (PGOCS.clog2(2q + 2) - PGOCS.clog2(q + 1)) && r.hubs_protected == 2n && r.lost_single_failure == 0
        @test r.lost_worst_double_failure <= 2 * g^2                                  # a line of each plane share at most two points? at most one pair
    end
    @test_throws ArgumentError RT.ProtectedFabric(2; t2 = 2)                       # 2 is a multiplier of the Fano set
end
