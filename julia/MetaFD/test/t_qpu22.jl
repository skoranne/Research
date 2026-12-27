# The 2 x 2 photonic processor: photon statistics and compiler (exact), the chip geometry and FDTD on a small coupler, and the chi2 pair source.
addon("fdtd2d_te.jl"); addon("pic2d.jl"); addon("chip2d.jl"); addon("chi2pairs.jl"); addon("qpu22.jl")
using .QPU22, LinearAlgebra, Random
module Q22T
using LinearAlgebra
"Independent reference: the state of n photons in m modes as a dictionary, built by multiplying creation operators."
function evolve(S, inp)
    psi = Dict(zeros(Int, size(S, 1)) => 1.0 + 0im)
    for c in inp; new = Dict{Vector{Int},ComplexF64}(); for (o, a) in psi, r in axes(S, 1); p = copy(o); p[r] += 1; new[p] = get(new, p, 0im) + a * S[r, c] * sqrt(p[r]); end; psi = new; end
    psi
end
perm(A) = size(A, 1) == 1 ? A[1, 1] : sum(A[1, j] * perm(A[2:end, setdiff(1:size(A, 1), j)]) for j in 1:size(A, 1))
end
rot(x) = QPU22.BS * QPU22.ps(x[4]) * QPU22.BS * QPU22.ps(x[3]) * QPU22.ps(x[2]) * QPU22.BS * QPU22.ps(x[1]) * QPU22.BS

@testset "photon statistics" begin
    rng = Xoshiro(1); A = randn(rng, ComplexF64, 5, 5)
    @test permanent(A) ≈ Q22T.perm(A) rtol = 1e-12
    @test permanent(ones(4, 4)) ≈ 24
    S = Matrix(qr(randn(rng, ComplexF64, 10, 10)).Q)
    psi = Q22T.evolve(S, QPU22.rails(5, 1:4)); v = logical_state(S, 5)
    for m in 0:15; o = zeros(Int, 10); o[QPU22.rails(m, 1:4)] .= 1; @test v[m+1] ≈ psi[o] atol = 1e-12; end
    @test logical_matrix(S)[:, 6] ≈ v
    @test real.(diag(density(S, ones(4, 4); j = 5))) ≈ abs2.(v) rtol = 1e-10                                   # identical photons
    r0 = density(S, Matrix(1.0I, 4, 4)); c = QPU22.rails(0, 1:4)                                                # classical particles: permanent of the probabilities
    @test real(r0[8, 8]) ≈ permanent(abs2.(S[QPU22.rails(7, 1:4), c])) rtol = 1e-10
    @test fourfold(S, (1, 1, 1, 1)) ≈ abs2.(logical_state(S)) rtol = 1e-10
    inp = [2, 2, 5, 5, 6]; psi = Q22T.evolve(S, inp); W = zeros(16)                                             # five photons, two pairs in one rail
    for (o, a) in psi; all(q -> (o[QPU22.RAILS[q][1]] > 0) != (o[QPU22.RAILS[q][2]] > 0), 1:4) || continue; W[sum((o[QPU22.RAILS[q][2]] > 0) << (4 - q) for q in 1:4)+1] += abs2(a) / 4; end
    @test fourfold(S, (2, 2, 1, 0)) ≈ W rtol = 1e-10
end
@testset "link column and compiler" begin
    keep = zeros(4, 4); keep[1, :] .= π; keep[4, :] .= π; M = logical_matrix(chip_matrix(keep))
    @test 9M ≈ Matrix(link_target()) * (9M[1, 1] / link_target()[1, 1]) atol = 1e-12                          # three controlled signs at once, equal weight 1/81
    @test norm(9M[:, 1]) ≈ 1
    for (n, U) in GATES; @test abs2(tr(U' * rot(compile_gate(U)))) / 4 ≈ 1 atol = 1e-9; end
    v = [0.3, 0.7im + 0.2]; a = compile_state(v); w = rot((a..., 0.0, 0.0))
    @test abs2(dot(normalize(v), QPU22.ps(a[2]) * QPU22.BS * QPU22.ps(a[1]) * QPU22.BS * [1, 0])) ≈ 1
    m = compile_measurement(v); @test abs2((QPU22.BS * QPU22.ps(m[2]) * QPU22.BS * QPU22.ps(m[1]) * normalize(v))[1]) ≈ 1
    # the 1/3 on every rail is needed: with 0.6 the gate is no longer a controlled sign
    @test gate_fidelity(logical_matrix(chip_matrix(keep; kl = 0.6)), Matrix(link_target())) < 0.95
    @test gate_fidelity(M, Matrix(link_target())) ≈ 1
end
@testset "CNOT, cluster, search" begin
    p = zeros(4, 4); p[1, :] .= π; p[4, :] .= π; p[2, 1] = π; p[1, 2] = p[4, 2] = π / 2; ix = [8a + 4b + 2 for a in 0:1 for b in 0:1] .+ 1
    M = logical_matrix(chip_matrix(p))[ix, ix]; @test gate_fidelity(M, [1 0 0 0; 0 1 0 0; 0 0 0 1; 0 0 1 0]) ≈ 1; @test real(tr(M' * M)) / 4 ≈ 1 / 81
    E, V = graph_box(); @test sort(vec([count(e -> q in e, E) for q in 1:4])) == [2, 2, 2, 2]
    @test abs(dot(graph_state(E), kron(V...) * diag(link_target()) / 4)) ≈ 1
    s = compile_state([1, 1]); c = vcat(collect(s), [0, π]); S = chip_matrix(hcat(c, c, c, c))
    W = pair_counts(S, 0.01, 1.0); @test sum(W) ≈ 0.99^2 * 1e-4 / 81 rtol = 0.1                               # double pairs of one source give no fourfold click: the signal stands alone at this order
    @test maximum(fourfold(S, (2, 2, 0, 0))) < 1e-20
    @test sum(pair_counts(S, 0.001, 0.5)) ≈ 0.999^2 * 1e-6 / 81 / 16 rtol = 0.05
end
@testset "chip geometry" begin
    s = ChipSpec(; n = 4, columns = [([(1, 2)], 5.0), ([(2, 3)], 4.0)]); y = chip_starts(s); dir = [[1, -1, 0, 0], [0, 1, -1, 0]]
    m = y[1] + s.Ls + 1; x1, w = chip_guide(s, dir, y, 1, m); x2, _ = chip_guide(s, dir, y, 2, m)
    @test x2 - x1 - 2w ≈ s.gap; @test chip_guide(s, dir, y, 3, m)[1] == chip_x(s, 3)
    @test chip_guide(s, dir, y, 1, y[1] + 2s.Ls + 5.0)[1] ≈ chip_x(s, 1) atol = 1e-12
    @test_throws ArgumentError chip_run(ChipSpec(; n = 2, columns = s.columns[1:1], h = 0.03), [(1, Vector{Float64}[])])
    e = 1e-3; f(n) = pic_slab_mode(n, s.nclad, s.width, 1.31; pol = :H).neff; d = chip_dn(s, 1.0, 1.31)                # the index step gives the phase asked for
    @test 2π / 1.31 * (f(s.ncore + d) - f(s.ncore)) * s.Lp ≈ 1 rtol = 1e-9
    d_big = chip_dn(s, -3π / 4, 1.31); @test 2π / 1.31 * (f(s.ncore + d_big) - f(s.ncore)) * s.Lp ≈ -3π / 4 rtol = 1e-9
    amp = chip_match_bump(s, 2, 1.0, 1.31); @test 0.1 < amp < 1.0
    sb = ChipSpec(; n = 4, columns = s.columns, outer_bumps = [0.0, amp]); y2 = chip_starts(sb)
    @test chip_guide(sb, dir, y2, 1, y2[2] + sb.Ls + 2.0)[1] < chip_x(sb, 1)                                          # outer guide bows outward
    @test chip_guide(sb, dir, y2, 1, y2[2])[1] ≈ chip_x(sb, 1) atol = 1e-12
    ys = [(j - 1) * 0.032 for j in 1:600]; pw = chip_phase_weights(ys, 5.0, 9.0, 0.032); @test sum(pw) * 0.032 ≈ 9.0 atol = 1e-12
end
@testset "chip FDTD: coupler, phase section" begin
    s = ChipSpec(; n = 2, columns = [([(1, 2)], 1.0), ([(1, 2)], 1.0)], h = 0.064, margin = 1.536, npml = 15, Ls = 4.0, Lp = 5.0, lead = 3.5)
    r = chip_run(s, [(1, [[0.0, 0.0]]), (2, [[0.0, 0.0]]), (1, [[0.0, 2.0]])]; field = 1); S = r.S[:, :, 1]
    @test sum(abs2, S[:, 1]) ≈ 1 atol = 0.02; @test S[2, 1] ≈ S[1, 2] atol = 0.01; @test S[1, 1] ≈ S[2, 2] atol = 0.01                       # lossless, reciprocal, symmetric
    @test abs(real(S[1, 1] * conj(S[2, 1]))) < 0.02                                                              # a quarter turn between the outputs
    @test maximum(r.R) < 1e-2; @test maximum(r.field) == 1
    n1, n3 = sum(abs2, S[:, 1]), sum(abs2, S[:, 3]); k = (1 - sqrt(1 - abs2(S[2, 1]) / n1)) / 2; @test abs2(S[1, 3]) / n3 ≈ abs2((1 - k) - k * cis(2.0)) atol = 0.01         # two equal couplers k with 2 rad between them
end
@testset "chi2 pair source" begin
    a = chi2_pairs(; x = 0.006, L = 6.0, ppw = 16); b = chi2_pairs(; x = 0.003, L = 6.0, ppw = 16)
    @test a.fdtd ≈ a.theory rtol = 0.03; @test a.fdtd / b.fdtd ≈ 4 rtol = 0.02
end
