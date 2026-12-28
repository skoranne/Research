# One-way photonic processor (src/oneway.jl): tiles against exact photon counting, compiler against direct matrices, programs against stored MINSPM amplitudes, imperfect tiles against conservation of probability.
addon("qpu22.jl"); addon("oneway.jl"); addon("pgocs.jl"); addon("ocs_cad.jl")
using .OneWay, LinearAlgebra, Random
isdefined(Main, :ApiError) || (@eval struct ApiError <: Exception; status::Int; msg::String; end)
isdefined(Main, :qc_parse) || include(joinpath(@__DIR__, "..", "gui", "server", "qc_qasm.jl"))
const OW = OneWay
module OWT
using LinearAlgebra
"Reference simulator: full matrices by Kronecker products, qubit 1 = lowest bit."
op(n, q, U) = kron(Matrix{ComplexF64}(I, 1 << (n - q), 1 << (n - q)), U, Matrix{ComplexF64}(I, 1 << (q - 1), 1 << (q - 1)))
cz(n, q, r) = Diagonal([((i >> (q - 1)) & (i >> (r - 1)) & 1) == 1 ? -1.0 : 1.0 for i in 0:(1<<n)-1])
end
fid(a, b) = abs2(dot(a, b)) / (sum(abs2, a) * sum(abs2, b))
function gates_of(src)
    c = qc_parse(src); H = qc_matrix("h", Float64[]); out = Any[]
    for g in c.gates, b in qc_lower(g); q = b.qubits .+ 1
        b.name == "cx" ? push!(out, (H, (q[2],)), (:cz, (q[1], q[2])), (H, (q[2],))) : b.name == "cz" ? push!(out, (:cz, (q[1], q[2]))) : push!(out, (qc_matrix(b.name, b.params), (q[1],))); end
    c.n, out
end

@testset "tiles" begin
    g = ghz_analysis(OW.ghz_matrix()); @test g.p ≈ 1 / 32; @test g.fidelity ≈ 1; @test g.leak < 1e-20 && g.flip < 1e-20; @test g.amps ≈ [1, 1] / sqrt(2)
    b = ghz_analysis(OW.ghz_matrix([(p, k + 0.03) for (p, k) in ghz_columns()]); last = coupler(0.53)); @test 0.95 < b.fidelity < 0.9999
    Q = Matrix(qr(randn(Xoshiro(3), ComplexF64, 12, 12)).Q); g = ghz_analysis(Q; last = [1 0; 0 1]); on = [2, 3, 6, 7, 10, 11]                             # any chip: probability of the announcing clicks, counted over ordered outputs (no m! needed)
    @test g.p ≈ sum(abs2(OW.permanent(Q[[h..., o...], collect(OW.GIN)])) for h in Iterators.product(OW.GPAIR...), o in Iterators.product(on, on, on)) / 6
    L = link_outcomes(OW.link_matrix()); @test sum(l.p for l in L) ≈ 1; @test sum(l.p for l in L if l.link) ≈ 1 / 2
    for l in L; @test l.E ≈ l.E[1, 1] * [(-1)^(l.link * a * b) * cis(l.pa * a + l.pb * b) for a in 0:1, b in 0:1] atol = 1e-12; end
    @test all(l -> abs(rem2pi(4l.pa, RoundNearest)) < 1e-9 && abs(rem2pi(4l.pb, RoundNearest)) < 1e-9, L)                # quarter turns only
    M = link_outcomes(OW.link_matrix(0.0)); m = [l for l in M if l.link]                      # phase 0 merges: success leaves only equal (or only unequal) rails
    @test all(l -> min(abs(l.E[1, 1]) + abs(l.E[2, 2]), abs(l.E[1, 2]) + abs(l.E[2, 1])) < 1e-12, m)
    C = [(p, k + 0.04) for (p, k) in link_columns()]; C[2] = (C[2][1], 0.95); F = OW.link_matrix(1.6; C); L = link_outcomes(F)                      # imperfect but lossless: every input ends in some pattern
    bunch(i, j, a, b) = abs2(OW.permanent(F[[i, j], [a, b]])) / (i == j ? 2 : 1); seen = [sum(bunch(i, j, a, b) for i in 1:4 for j in i:4) for a in 1:2, b in 3:4]; @test seen ≈ ones(2, 2)
    odd_ = 1 - sum(sum(abs2, l.E) for l in L) / 4; @test 0 < odd_ < 0.06; @test OW.link_odd(F) ≈ odd_ atol = 1e-12; @test OW.link_odd(OW.link_matrix()) < 1e-20                                                                       # pairs of clicks that the ideal tile never gives
    I0 = link_outcomes(OW.link_matrix()); @test sum(abs2.(l.X) + abs2.(l.Y) for l in I0) ≈ fill(0.75, 2, 2)                                    # photons that do not interfere give such pairs a quarter of the time
    r = OW.reader(coupler(0.5))(0.7); @test abs.(r) ≈ fill(1 / sqrt(2), 2, 2); @test r[1, 2] / r[1, 1] ≈ cis(0.7); @test r[2, 2] / r[2, 1] ≈ -cis(0.7)
end
@testset "phase grid" begin
    @test grid_round(1e-9, 8) ≈ 2π / 8; @test grid_round(-1e-9, 64) ≈ -2π / 64; @test grid_round(0.0, 8) == 0; @test grid_round(0.8, 8) ≈ π / 4; @test grid_round(0.3, 0) == 0.3
    H = ComplexF64[1 1; 1 -1] / sqrt(2); z(x) = Diagonal(ComplexF64[1, cis(x)]); G = Any[(z(1e-3), (1,)), (H, (1,)), (z(1e-3), (1,)), (H, (1,))]; p = compile_grid(1, G, 8); @test length(p.steps) == 3
    for s in 1:8; r = run_oneway(p, ideal_tiles(); rng = Xoshiro(s)); @test abs2(logical_vector(r, p)[2]) ≈ sin(π / 8)^2 atol = 1e-12; end                    # a small phase is kept whatever the record
    @test isempty(compile_grid(1, Any[(H, (1,))], 8).steps); @test_throws ArgumentError compile_grid(1, Any[(ComplexF64[0 -im; im 0], (1,))], 8)
    rng = Xoshiro(9); n = 3; psi = zeros(ComplexF64, 8); psi[1] = 1; G = Any[]                                                                         # phases already on the grid: the program is exact
    for _ in 1:60; k = rand(rng, 1:4); q, r = randperm(rng, n)[1:2]; if k == 1; push!(G, (:cz, (q, r))); psi = OWT.cz(n, q, r) * psi; else; U = k == 2 ? H : k == 3 ? z(2π * rand(rng, 0:15) / 16) : ComplexF64[0 1; 1 0]; push!(G, (U, (q,))); psi = OWT.op(n, q, U) * psi; end; end
    p = compile_grid(n, G, 16; maxcz = 2); r = run_oneway(p, ideal_tiles()); @test fid(psi, logical_vector(r, p)) ≈ 1; @test all(s -> abs(rem2pi(16s[4], RoundNearest)) < 1e-9, p.steps)
end
@testset "compiler" begin
    rng = Xoshiro(5); H = ComplexF64[1 1; 1 -1] / sqrt(2); n = 4
    for k in 1:12
        psi = zeros(ComplexF64, 1 << n); psi[1] = 1; G = Any[]
        for _ in 1:25
            if rand(rng) < 0.45; q, r = randperm(rng, n)[1:2]; push!(G, (:cz, (q, r))); psi = OWT.cz(n, q, r) * psi
            else; q = rand(rng, 1:n); U = rand(rng, (H, ComplexF64[0 1; 1 0], ComplexF64[1 0; 0 im], ComplexF64[0 -im; im 0], Matrix(qr(randn(rng, ComplexF64, 2, 2)).Q))); push!(G, (U, (q,))); psi = OWT.op(n, q, U) * psi; end
        end
        p = OW.compile(n, G; maxcz = 1 + k % 3); r = run_oneway(p, ideal_tiles(); rng = Xoshiro(k)); @test fid(psi, logical_vector(r, p)) ≈ 1 atol = 1e-10; @test r.weight ≈ 1 atol = 1e-9
        m = sum(r.x[q] << (q - 1) for q in 1:n); @test [abs2(r.psi[(i⊻m)+1]) for i in 0:(1<<n)-1] ≈ abs2.(psi) atol = 1e-10                                        # readout uses the flips only
        used = zeros(Int, n); ok = true; for (s, a, b, _) in p.steps; s === :J ? (used[a] = 0) : (used[a] += 1; used[b] += 1; ok &= max(used[a], used[b]) <= 1 + k % 3); end; @test ok
    end
end
@testset "programs against MINSPM" begin
    @test qc_parse("OPENQASM 2.0; qreg q[1]; u3(7/(12*pi),(1+2)*pi,sin(pi/(2+2))) q[0];").gates[1].params ≈ [7 / 12π, 3π, sin(π / 4)]                      # nested parentheses
    for (t, v) in ("1+2" => 3, "1-2-3" => -4, "2*(1+3)-4/(1+1)" => 6, "-2^2" => (-2)^2, "1+2*3^2" => 19, "cos(0)+sqrt(4)*pi" => 1 + 2π); @test qc_eval(t) ≈ v; end
    d = OCSCAD.json_parse(read(joinpath(@__DIR__, "golden", "oneway_minspm.json"), String)); @test length(d["programs"]) == 5
    for (k, q) in enumerate(d["programs"])
        a = complex.(parse.(Float64, q["re"]), parse.(Float64, q["im"])); n, G = gates_of(q["qasm"]); p = OW.compile(n, G); r = run_oneway(p, ideal_tiles(); rng = Xoshiro(k)); v = logical_vector(r, p); c = dot(a, v); @test maximum(abs, v .* conj(c) / abs(c) - a) < 1e-11
        k == 5 && (r = run_oneway(p, ideal_tiles(); rng = Xoshiro(k), T = ComplexF32); @test fid(a, logical_vector(r, p)) ≈ 1 atol = 1e-4)
        if k == 5; psi = copy(r.psi); u = ComplexF64[0.6 0.8im; -0.3 0.5]; E = [1 im; -1 0.5]; w = view(copy(psi), :); OW.apply1!(w, 3, u); OW.applyd!(w, 2, 5, E); z = copy(psi); OW.apply1!(z, 3, u); OW.applyd!(z, 2, 5, E); @test collect(w) ≈ z; end    # GPU kernels = CPU loops
    end
end
@testset "imperfect tiles" begin
    C = [(p, k + 0.05) for (p, k) in link_columns()]; C[2] = (C[2][1], 0.97); t = tiles_from(OW.link_matrix(1.7; C), coupler(0.45)); H = ComplexF64[1 1; 1 -1] / sqrt(2)
    p = OW.compile(2, Any[(H, (1,)), (:cz, (1, 2)), (H, (2,))]); ref = logical_vector(run_oneway(p, ideal_tiles()), p); W = F = 0.0; N = 6000
    for s in 1:N; r = run_oneway(p, t; rng = Xoshiro(s)); W += r.weight; F += r.weight * fid(ref, logical_vector(r, p)); end
    L = link_outcomes(OW.link_matrix(1.7; C)); pr(k) = sum(sum(abs2, l.E) for l in L if l.link == k) / 4; @test W / N ≈ (pr(true) / (1 - pr(false)))^length(p.steps) atol = 0.02;   # runs lost to impossible click pairs
    @test 0.8 < F / W < 0.995
    f(v) = (w = 0.0; g = 0.0; for s in 1:1500; r = run_oneway(p, ideal_tiles(; vis = v); rng = Xoshiro(s)); w += r.weight; g += r.weight * fid(ref, logical_vector(r, p)); end; g / w)
    I0 = link_outcomes(OW.link_matrix()); d(k) = 0.5 * 0.5 + 0.5 * sum(sum(abs2.(l.X) + abs2.(l.Y)) for l in I0 if l.link == k) / 4                       # half of the pairs do not interfere: runs that survive
    @test sum(run_oneway(p, ideal_tiles(; vis = 0.5); rng = Xoshiro(s)).weight for s in 1:N) / N ≈ (d(true) / (1 - d(false)))^length(p.steps) atol = 0.03
    @test f(1.0) ≈ 1; @test 0.9 < f(0.95) < 0.99; @test f(0.7) < f(0.95)
    c = resources(OW.compile(2, Any[(H, (1,)), (:cz, (1, 2)), (H, (2,))]); k = 2, eta = 0.9); @test c.links == length(OW.compile(2, Any[(H, (1,)), (:cz, (1, 2)), (H, (2,))]).steps); @test c.photons == c.nodes + 4c.links; @test resources(OW.compile(2, Any[(H, (1,)), (:cz, (1, 2)), (H, (2,))]); k = 5).photons == c.nodes + 10c.links; @test c.survive ≈ 0.9^c.photons; @test c.short ≈ 1 - 0.75^c.links
end
@testset "tiles from the FDTD runs" begin       # stored amplitudes (results/oneway/tiles.json): success rates alone do not show a wrong phase, so the gate itself is checked
    function link_of(file, f = 2)
        d = OCSCAD.json_parse(read(joinpath(@__DIR__, "..", "results", "oneway", file), String)); t = first(t for t in d["tiles"] if t["tile"] == "link" && t["h_um"] == 0.032); M = zeros(ComplexF64, 4, 4)
        for q in t["runs"][1:4]; M[:, Int(q["guide"])] = complex.(Float64.(q["re"][f]), Float64.(q["im"][f])); end
        G = [l for l in link_outcomes(M) if l.link]; id(l) = [(-1)^(a * b) * cis(l.pa * a + l.pb * b) for a in 0:1, b in 0:1]; sum(sum(abs2, l.E) for l in G) / 4, sum(abs2(dot(id(l), l.E)) / (4 * sum(abs2, l.E)) for l in G) / length(G)
    end
    (p, F) = link_of("tiles.json"); @test p ≈ 0.5 atol = 0.005; @test F > 0.999
    (p, F) = link_of("tiles_untrimmed.json"); @test p ≈ 0.5 atol = 0.005; @test F < 0.35                              # outer guides not corrected: same success rate, wrong gate
end
@testset "boosted 75% Type-II fusion (Grice 2011)" begin
    F8 = boosted_link_matrix(); @test F8' * F8 ≈ Matrix{ComplexF64}(I, 8, 8) atol = 1e-12
    L = boosted_link_outcomes(F8); @test length(L) == 6; @test sum(l.p for l in L) ≈ 1.0 atol = 1e-12
    @test sum(l.p for l in L if l.link) ≈ 0.75 atol = 1e-12; @test sum(l.p for l in L if !l.link) ≈ 0.25 atol = 1e-12
    # Exact 218-pattern PNR boosted outcomes (no coherent averaging across orthogonal detector clicks!)
    Lex = boosted_link_outcomes_exact(F8); @test length(Lex) > 150; @test sum(l.p for l in Lex) ≈ 1.0 atol = 1e-12
    @test sum(l.p for l in Lex if l.link) ≈ 0.75 atol = 1e-12; @test sum(l.p for l in Lex if !l.link) ≈ 0.25 atol = 1e-12
    for l in L; @test l.E ≈ l.E[1, 1] * [(-1)^(l.link * a * b) * cis(l.pa * a + l.pb * b) for a in 0:1, b in 0:1] atol = 1e-12; end
    H = ComplexF64[1 1; 1 -1] / sqrt(2); T = Diagonal(ComplexF64[1, cis(π / 4)])
    G = Any[(H, (1,)), (T, (1,)), (:cz, (1, 2)), (H, (2,)), (:cz, (2, 3)), (H, (3,))]
    p = OW.compile(3, G); r0 = run_oneway(p, ideal_tiles(); rng = Xoshiro(11)); rb = run_oneway(p, boosted_tiles(); rng = Xoshiro(11))
    rbe = run_oneway(p, boosted_tiles_exact(); rng = Xoshiro(11))
    @test fid(logical_vector(r0, p), logical_vector(rb, p)) ≈ 1.0 atol = 1e-10
    @test fid(logical_vector(r0, p), logical_vector(rbe, p)) ≈ 1.0 atol = 1e-10
    @test rb.weight ≈ 1.0 atol = 1e-9
    rb_res = resources_boosted(p; k = 5, m = 3, eta = 0.99)
    @test rb_res.ancilla_photons == 2 * 5 * rb_res.links
    @test rb_res.photons == rb_res.node_photons + rb_res.ancilla_photons && rb_res.short < 0.01
end
