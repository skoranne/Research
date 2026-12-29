# LEGO scale-out (src/qpulego.jl): identical modules from translation tilings, fixed wiring, OCS seam budget, Wilson intervals.
if @isdefined(addon); addon("qpuqec.jl"); addon("qpulego.jl"); else; include(joinpath(@__DIR__, "..", "src", "qpulego.jl")); end
const LG = QPULEGO; const QEL = QPUQEC
@testset "group and invariance" begin
    G = LG.Group(6, 6); @test all(LG.add(G, a, LG.neg(G, a)) == 0 for a in 0:35); @test LG.add(G, 5, 1) == 0 && LG.add(G, 30, 6) == 0       # (0,5)+(0,1) = 0, (5,0)+(1,0) = 0
    @test LG.translation_invariant(QEL.bicycle(6, 6, 6), G); @test LG.translation_invariant(LG.gb_code(28, (0, 1, 3), (0, 2, 6)), LG.Group(28, 1)); @test !LG.translation_invariant(QEL.surface(3), LG.Group(9, 1))
    @test length(LG.subgroups(G, 9)) == 1 && length(LG.subgroups(LG.Group(12, 6), 18)) == 3; @test all(K -> 0 in K, LG.subgroups(LG.Group(12, 6), 18))
    f = LG.gb_code(28, (0, 1, 3), (0, 2, 6)); HX = copy(f.HX); HX[1, 1] = !HX[1, 1]; bad = QEL.Code("bad", HX, f.HZ, 0); @test !LG.translation_invariant(bad, LG.Group(28, 1))
    @test_throws "not translation invariant" LG.lego_tiling(bad, LG.Group(28, 1))
end
@testset "tiling: identical modules, fewer seams" begin
    c = QEL.bicycle(6, 6, 6); T = LG.lego_tiling(c, LG.Group(6, 6); restarts = 12); p = LG.lego_partition(T)
    @test length(T.K) == 9 && all(k -> count(==(k), p) == 16, 1:9); @test LG.modules_identical(c, T); @test LG.cut_share(c, p) ≈ 0.5
    @test LG.cut_share(c, p) < LG.cut_share(c, QEL.chip_partition(c)); w = LG.wiring(c, T); @test w.ports == 8 && w.fibres == 48 && sum(values(w.translations)) == 24
    f = LG.gb_code(28, (0, 1, 3), (0, 2, 6)); TF = LG.lego_tiling(f, LG.Group(28, 1); restarts = 6); @test length(TF.K) == 7 && LG.modules_identical(f, TF); @test all(d -> d % 4 == 0, keys(LG.wiring(f, TF).translations))
    T2 = LG.LegoTiling(T.G, T.K, copy(T.tile)); T2.tile[1, 1] = LG.add(T.G, T.tile[1, 1], T.K[2]); @test LG.modules_identical(c, T2)    # any representative choice still gives identical modules
end
@testset "OCS seam budget" begin
    o = LG.ocs_link(); @test o.dB ≈ 2 * 0.51 + 0.0004 atol = 1e-9; @test o.loss ≈ 1 - 10^(-o.dB / 10); @test o.sign ≈ 1 - 0.9972; @test o.p_herald ≈ 0.5 * (1 - o.loss)^2
    @test o.storage ≈ 1 - (1 - 1e-5)^20 && o.attempts ≈ 1 / o.p_herald; @test LG.ocs_link(; stages = 10, il_stage_dB = 0.055).dB ≈ o.dB + 0.55
    @test LG.ocs_link(; facets = 0, fibre_m = 0).loss == 0
end
@testset "Wilson interval" begin
    p, lo, hi = LG.wilson(0, 1000); @test p == 0 && lo == 0; @test hi ≈ 3.83e-3 rtol = 0.01; p, lo, hi = LG.wilson(50, 100); @test lo ≈ 0.4038 atol = 1e-3; @test hi ≈ 0.5962 atol = 1e-3
    @test LG.lanes(QEL.bicycle(6, 6, 6)) == 144
end
