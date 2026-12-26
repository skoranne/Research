# PRAMATRA 4x4 (src/qpu44.jl): routing onto the grid keeps every readout probability and leaves only neighbour links; loss budget; chip partition and seams of codes (src/qpuqec.jl).
for f in ("qpu22.jl", "oneway.jl", "pgocs.jl", "ocs_cad.jl", "qpuclock.jl", "qpuqec.jl"); addon(f); end
using LinearAlgebra, Random
using .QPUClock; import .QPUQEC
isdefined(Main, :ApiError) || (@eval struct ApiError <: Exception; status::Int; msg::String; end)
isdefined(Main, :qc_parse) || include(joinpath(@__DIR__, "..", "gui", "server", "qc_qasm.jl"))
isdefined(Main, :qasm_plan) || include(joinpath(@__DIR__, "..", "src", "qpuclock_qasm.jl"))
addon("qpuopt.jl"); addon("qpu44.jl")
"Probabilities of all classical registers (own branch simulator, as in t_qpuopt.jl)."
function g44_counts(src)
    raw = Any[]; c = qc_parse(src; maxq = 16, ops = raw); n = c.n; v = zeros(ComplexF64, 2^n); v[1] = 1; S = [(zeros(Int, sum(Int[r[2] for r in c.cregs]; init = 0)), v)]
    act(U, q, v) = (w = zeros(ComplexF64, length(v)); m = length(q); for i in 0:length(v)-1; v[i+1] == 0 && continue; a = foldl((x, b) -> 2x + ((i >> b) & 1), q; init = 0); r = i & ~sum(1 << b for b in q); for o in 0:2^m-1; U[o+1, a+1] == 0 && continue; j = r; for (k, b) in enumerate(q); (o >> (m - k)) & 1 == 1 && (j |= 1 << b); end; w[j+1] += U[o+1, a+1] * v[i+1]; end; end; w)
    for o in raw; T = empty(S)
        for (b, v) in S
            if o[1] == "gate"; g = c.gates[o[2]]; push!(T, (b, act(qc_matrix(g.name, g.params), g.qubits, v))); continue; end
            for x in 0:1; w = [((i - 1) >> o[2]) & 1 == x ? v[i] : 0.0im for i in eachindex(v)]; sum(abs2, w) < 1e-13 && continue; d = copy(b); o[1] == "measure" ? (d[o[3]+1] = x) : x == 1 && (w = act([0 1; 1 0], [o[2]], w)); push!(T, (d, w)); end
        end; S = T; end
    d = Dict{Vector{Int},Float64}(); for (b, v) in S; d[b] = get(d, b, 0.0) + sum(abs2, v); end; d
end
g44_gap(a, b) = (p = g44_counts(a); q = g44_counts(b); maximum(abs(get(p, k, 0.0) - get(q, k, 0.0)) for k in union(keys(p), keys(q))))
const G44 = Grid(4, 4)
@testset "grid" begin
    @test length(edges(G44)) == 24; @test count(s -> inner(G44, s), 0:15) == 4; @test adjacent(G44, 0, 1) && adjacent(G44, 0, 4) && !adjacent(G44, 3, 4) && !adjacent(G44, 0, 5)
    for a in 0:15, b in 0:15; a == b && continue; s = step_to(G44, a, b); @test adjacent(G44, a, s); end
end
@testset "routing keeps the readout" begin
    rng = Xoshiro(7)
    for t in 1:25
        n = rand(rng, 5:9); io = IOBuffer(); print(io, "OPENQASM 2.0;\ninclude \"qelib1.inc\";\nqreg q[$n];\ncreg c[$n];\n")
        for _ in 1:14; a, b = randperm(rng, n)[1:2] .- 1; x = rand(rng); print(io, x < 0.35 ? "cx q[$a],q[$b];\n" : x < 0.5 ? "cu1(0.7) q[$a],q[$b];\n" : x < 0.75 ? "h q[$a];\n" : "t q[$a];\n"); end
        for i in 0:n-1; print(io, "measure q[$i] -> c[$i];\n"); end; src = String(take!(io)); r = route_qasm(src, G44)
        @test g44_gap(src, r.qasm) < 1e-10; @test isempty(grid_violations(qasm_plan(r.qasm), G44))
    end
    src = read(joinpath(@__DIR__, "..", "..", "examples", "pramatra", "ladder", "qpe_third.qasm"), String); r = route_qasm(src, G44); @test g44_gap(src, r.qasm) < 1e-10; @test isempty(grid_violations(qasm_plan(r.qasm), G44))
    @test_throws ApiError route_qasm("OPENQASM 2.0;\ninclude \"qelib1.inc\";\nqreg q[17];\n", G44)
end
@testset "loss budget" begin
    b = loss_budget(); @test 0.12 < b.total < 0.16; @test loss_budget(; delays = 3).total > b.total; @test loss_budget(; inner_site = true).total > b.total; @test loss_budget(; fast = false).total < b.total
    @test loss_budget(; fibre_mdB = 0, detector = 1, eo_mdB = 0, coupler_mdB = 0, guide_dB_m = 0, crossing_mdB = 0, delay_ns = 0).total < 1e-12
end
@testset "chips and seams" begin
    Q = QPUQEC
    for c in (Q.surface(5), Q.bicycle(6, 6, 6), Q.projective(4)); p = Q.chip_partition(c); @test all(k -> count(==(k), p) <= 16, 1:maximum(p)); @test all(>(0), p)
        s0 = Q.seam_links(c, ones(Int, length(p))); @test all(iszero, s0.data) && all(iszero, s0.xcheck); s = Q.seam_links(c, p); @test sum(s.data) > 0; end
    c = Q.surface(5); p = Q.chip_partition(c); f(; kw...) = Q.logical_failure_noisy(c, 0.01, 1e-4; N = 400, k = 10, kw...)
    @test f(; part = p) == f(); @test f(; part = p, seam_loss = 0.2, seam_sign = 0.02) > f() + 0.05
    @test Q.logical_failure_noisy(c, 0.01, 0.0025; N = 400, k = 10, flag = 0.9) < Q.logical_failure_noisy(c, 0.01, 0.0025; N = 400, k = 10)
end
