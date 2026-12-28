# Codes for the photonic processor (src/qpuqec.jl): parameters against the literature, distances by exhaustive search, and the loss simulation against closed formulas.
using Random
if @isdefined(addon); addon("qpuqec.jl"); else; include(joinpath(@__DIR__, "..", "src", "qpuqec.jl")); end
const QE = QPUQEC
@testset "code parameters" begin
    par(c) = (length(c), QE.k_logical(c)); @test par.(QE.surface.([3, 5, 7])) == [(9, 1), (25, 1), (49, 1)]; @test par(QE.bicycle(6, 6, 6)) == (72, 12); @test par(QE.bicycle(12, 6, 12)) == (144, 12); @test par(QE.projective_even(2)) == (7, 1); @test par(QE.projective_even(4)) == (21, 3)
    for q in (4, 8, 16); s = Int(log2(q)); @test par(QE.projective(q)) == (q^2 + q + 2, q^2 + q - 2 * 3^s); end          # rank of the incidence matrix of PG(2, 2^s) is 3^s + 1
    for q in (2, 4, 8, 16); D = QE.difference_set(q); N = q^2 + q + 1; @test length(D) == q + 1; @test sort([mod(a - b, N) for a in D for b in D if a != b]) == 1:N-1; end
    @test par(QE.hypergraph(2)) == (98, 18); @test all(sum(QE.bicycle(6, 6, 6).HX; dims = 2) .== 6)
    @test QE.distance_upto(QE.surface(3), 3) == 3; @test QE.distance_upto(QE.projective_even(2), 3) == 3; @test QE.distance_upto(QE.projective_even(4), 5) == 5; @test QE.distance_upto(QE.projective(4), 6) == 6; @test QE.distance_upto(QE.surface(3), 2) == 0
end
@testset "lifted Fano planes" begin
    c = QE.fano_bicycle(21, (8, 17), (16, 6)); @test length(c) == 42 && QE.k_logical(c) == 6; for H in (c.HX, c.HZ); @test all(sum(H; dims = 1) .== 3) && all(sum(H; dims = 2) .== 6); end; @test all(iseven, Int.(c.HX) * Int.(c.HZ)')
    @test QE.distance_upto(c, 5) == 0; @test QE.distance_bound(c; tries = 200) == 6; @test QE.distance_bound(QE.projective(4)) == 6; @test QE.distance_bound(QE.surface(5)) == 5          # so the distance of the 42-qubit code is 6
    @test_throws ErrorException QE.fano_bicycle(21, (1, 2), (1, 3)); @test_throws ErrorException QE.fano_bicycle(20, (1, 3), (1, 3)); @test QE.fano_search(21; count = 8).name == QE.fano_search(21; count = 8).name
end
@testset "loss" begin
    p = QE.erased_node; @test p(0, 3; spare = 40) ≈ 0 atol = 1e-10; @test p(0, 1; spare = 3) ≈ 1 / 8; @test p(0.1, 0) ≈ 0.1; rng = Xoshiro(2); e = 0.05; n = 0; for _ in 1:40000; ok = rand(rng) > e; for _ in 1:2; ok &= all(rand(rng) > e for _ in 1:4); t = 0; s = false; while t < 4 && !s; t += 1; ok &= rand(rng) > e; s = rand(rng, Bool); end; ok &= s; end; ok || (n += 1); end; @test n / 40000 ≈ p(e, 2; spare = 4) atol = 0.01
    one_ = QE.Code("one", zeros(Bool, 0, 1), zeros(Bool, 0, 1), 1); f, m = QE.logical_failure(one_, 0.05; T = 3, N = 20000); @test f ≈ 1 - (1 - p(0.05, 2))^3 atol = 0.012; @test m <= 1                       # a bare qubit fails when any of its nodes is erased
    two = QE.Code("pair", Bool[1 1], zeros(Bool, 0, 2), 1); q = p(0.05, 2); @test QE.logical_failure(two, 0.05; T = 1, N = 20000)[1] ≈ q^2 atol = 0.012                                                     # X1 X2 checks a Z-type error: both must be erased
    F(c, e) = QE.logical_failure(c, e; T = 6, N = 400)[1]; @test F(QE.surface(9), 0.003) < F(QE.surface(3), 0.003); @test F(QE.surface(9), 0.02) > F(QE.surface(3), 0.02); @test QE.logical_failure(QE.surface(3), 0.01; N = 50) == QE.logical_failure(QE.surface(3), 0.01; N = 50)
    @test QE.photons_per_round(two; spare = 2) == 2 * (2 + 4 * 2) + 2 * 2 + (1 + 4)
end
