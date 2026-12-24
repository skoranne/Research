# Weights broadcast on the projective plane (src/pg_bcast.jl, add-on module PGBCAST). References: brute force over all (engine, slot) pairs, the
# order and intersection numbers of a Baer subplane, link sums done by hand, and energy conservation in the selector tree.
addon("pgocs.jl"); addon("pg_llm.jl"); addon("pg_bcast.jl")
const BC = PGBCAST

@testset "pgbcast: schedule" begin
    for q in (4, 7, 9, 16), a in PGLLM.shard_moduli(PGOCS.Plane(q))
        P = PGOCS.Plane(q); n = P.n; sh = PGLLM.tdma_shifts(P, a)
        @test BC.broadcast_check(P, sh)
        fixed = [BC.module_listeners(P, sh, p) for p in 0:n-1]
        for t in 0:a-1                                                              # brute force, without the functions of the check
            att = BC.broadcast_attachment(P, sh, t); heard = Dict{Int,Vector{Int}}()
            for k in 0:n-1; push!(get!(heard, att[k+1], Int[]), k); end
            @test length(heard) == n ÷ a && all(length(v) == a for v in values(heard))        # n/a modules speak, a listeners each
            @test all(mod(p, a) == t for p in keys(heard))                          # every engine hears shard t
            @test all(k -> att[k+1] in PGOCS.points_on_line(P, k), 0:n-1)           # along the fibres
            @test all(sort(v) == fixed[p+1] for (p, v) in heard)                    # always the same listeners
        end
        @test all(k -> sort([mod(BC.class_module(P, sh, k, c), a) for c in 0:a-1]) == 0:a-1, 0:n-1)     # every engine reaches every class
    end
    P = PGOCS.Plane(9); sh = PGLLM.tdma_shifts(P, 7)
    @test !BC.broadcast_check(P, [0, 57, 58, 80, 67, 19, 19]) && !BC.broadcast_check(P, [0, 1, 58, 80, 67, 19, 83])
    @test !BC.broadcast_check(P, sh[1:6])                                           # 6 does not divide 91
    for p in 0:90                                                                   # a line meets the Baer subplane in 1 or 4 points
        lost = [k for k in BC.module_listeners(P, sh, p) if count(x -> mod(x, 7) == mod(p, 7), PGOCS.points_on_line(P, k)) == 1]
        @test BC.lost_engines(P, sh, p) == lost && length(lost) == 6
    end
end

@testset "pgbcast: light" begin
    s = BC.SELECTOR(facet_dB = 0.3, element_dB = 0.02, pol_dB = 0.5, settle_us = 1.0)
    b = BC.broadcast_loss(7, s; ports = 8)
    @test b.split ≈ 9.0309 atol = 1e-4
    @test b.selector ≈ 2 * 0.3 + 4 * 0.02 + 0.5                                      # three levels of the 7:1 tree and the gate
    @test b.total ≈ 9.0309 + 1.0 + 1.5 + 1.18 atol = 1e-4
    @test BC.broadcast_loss(7, s; ports = 8, gate = false).selector ≈ b.selector - 0.02
    @test BC.broadcast_loss(7, nothing; connections = 2).total ≈ 10log10(7) + 2.0
    @test_throws ArgumentError BC.broadcast_loss(7, s; ports = 4)
    @test BC.max_fanout(15.0) == 19 && BC.max_fanout(4.0) == 1                       # 10^1.3 = 19.95; 10^0.2 = 1.58
    @test BC.broadcast_loss(19, nothing; connections = 2).total <= 15.0 < BC.broadcast_loss(20, nothing; connections = 2).total
    ideal = PGOCS.ElementModel(0.5; il_dc_dB = 0.0, floor_dB = -200.0)
    @test BC.selector_state(ideal, 8).il_dB ≈ 0 atol = 1e-9
    E = PGOCS.ElementModel(0.51; il_dc_dB = 0.015, floor_dB = -35.0)
    g0, g1 = BC.selector_state(E, 7; gate = false), BC.selector_state(E, 7)
    @test g1.xt_dB < g0.xt_dB - 30 && g1.il_dB > g0.il_dB                             # the gate adds one leak, and one element of loss
    @test -35 - 0.5 < g0.xt_dB < 10log10(3 * 10^(-2.5))                               # at least one element at its floor
    @test BC.OPTICS.ER4_30.launch_max_dBm - 10log10(8) < BC.OPTICS.ER4_30.damage_dBm  # a passive 1 x 8 splitter cannot damage a receiver
    @test BC.OPTICS.ER4_30.min_dB <= 10log10(8)
    golden("pgbcast", "xt_bare" => g0.xt_dB, "xt_gated" => g1.xt_dB, "il_gated" => g1.il_dB; rtol = 1e-9)
end

@testset "pgbcast: memory" begin
    @test BC.stream_shards([110, 60, 5], 100, [100, 50, 0]) == [110, 10, 5]
    @test sum(BC.stream_shards([110, 60, 5], 100, [100, 50, 0])) == 25 + 100          # the stream once, the tables once
    @test_throws ArgumentError BC.stream_shards([110, 40, 5], 100, [100, 50, 0])
    @test BC.preload_us(27648, 7, 77.25) ≈ 2.5053 rtol = 1e-4
    P = PGOCS.Plane(9); u = [100, 30, 30, 30, 30, 30, 10]; s = [100, 10, 10, 10, 10, 10, 10]
    T = BC.server_traffic(P, 7; weight_GBs = 77.0, state_GBs = 3.0, image_bytes = 160, unicast_shards = u, shards = s)
    @test [t.modules for t in T] == [91, 91, 91, 13] && [t.bytes for t in T] == [91 * 160, 13 * 260, 13 * 160, 13 * 160]
    @test [t.weight_read for t in T] == [91 * 77.0, 91 * 77.0, 13 * 77.0, 13 * 77.0]
    @test all(t -> t.total ≈ t.weight_read + 91 * 3.0, T)                              # the state is never shared
    @test T[3].duty ≈ 1 / 7
    @test sum(t.duty * t.modules for t in T[3:4]) ≈ 26                                 # 13 modules' worth of time in both
end
