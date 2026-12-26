# Transpiler (src/qpuopt.jl): optimised programs against the originals with an exact simulator of this file that shares no code with it: state up to a phase, or probabilities of all classical registers with mid-program measurement, reset and if.
for f in ("qpu22.jl", "oneway.jl", "pgocs.jl", "ocs_cad.jl", "qpuclock.jl"); addon(f); end
using LinearAlgebra, Random
isdefined(Main, :ApiError) || (@eval struct ApiError <: Exception; status::Int; msg::String; end)
isdefined(Main, :qc_parse) || include(joinpath(@__DIR__, "..", "gui", "server", "qc_qasm.jl"))
isdefined(Main, :qasm_plan) || include(joinpath(@__DIR__, "..", "src", "qpuclock_qasm.jl"))
addon("qpuopt.jl")
const OPT_HDR = "OPENQASM 2.0;\ninclude \"qelib1.inc\";\n"; const OPT_EX = joinpath(@__DIR__, "..", "..", "examples", "pramatra")
"All branches of a program: list of (classical bits, state with its weight)."
function opt_branches(src)
    raw = Any[]; c = qc_parse(src; maxq = 14, ops = raw); n = c.n; v = zeros(ComplexF64, 2^n); v[1] = 1; S = [(zeros(Int, sum(Int[r[2] for r in c.cregs]; init = 0)), v)]
    act(U, q, v) = (w = zeros(ComplexF64, length(v)); m = length(q); for i in 0:length(v)-1; v[i+1] == 0 && continue; a = foldl((x, b) -> 2x + ((i >> b) & 1), q; init = 0); r = i & ~sum(1 << b for b in q); for o in 0:2^m-1; U[o+1, a+1] == 0 && continue; j = r; for (k, b) in enumerate(q); (o >> (m - k)) & 1 == 1 && (j |= 1 << b); end; w[j+1] += U[o+1, a+1] * v[i+1]; end; end; w)
    for o in raw
        cond, val = o[end-1], o[end]; T = empty(S)
        for (b, v) in S
            if cond !== nothing && sum(b[cond[1]+k] << (k - 1) for k in 1:cond[2]) != val; push!(T, (b, v)); continue; end
            if o[1] == "gate"; g = c.gates[o[2]]; push!(T, (b, act(qc_matrix(g.name, g.params), g.qubits, v))); continue; end
            for x in 0:1; w = [((i - 1) >> o[2]) & 1 == x ? v[i] : 0.0im for i in eachindex(v)]; sum(abs2, w) < 1e-13 && continue; d = copy(b); if o[1] == "measure"; d[o[3]+1] = x; elseif x == 1; w = act([0 1; 1 0], [o[2]], w); end; push!(T, (d, w)); end
        end
        S = T
    end
    S
end
opt_counts(src) = (d = Dict{Vector{Int},Float64}(); for (b, v) in opt_branches(src); d[b] = get(d, b, 0.0) + sum(abs2, v); end; d)
function opt_gap(a, b); p, q = opt_counts(a), opt_counts(b); maximum(abs(get(p, k, 0.0) - get(q, k, 0.0)) for k in union(keys(p), keys(q))); end
opt_state(src) = only(opt_branches(src))[2]
function opt_random(rng, n, len; dynamic = false)
    io = IOBuffer(); print(io, OPT_HDR, "qreg a[2];qreg b[$(n - 2)];creg c[2];creg d[$n];\n"); nm(q) = q < 2 ? "a[$q]" : "b[$(q - 2)]"; h = 0
    for _ in 1:len
        q = randperm(rng, n)[1:3] .- 1; x = rand(rng)
        pre = dynamic && rand(rng) < 0.2 ? "if(c==$(rand(rng, 0:3))) " : ""
        if dynamic && x < 0.08; print(io, "measure ", nm(q[1]), " -> c[$(rand(rng, 0:1))];\n"); elseif dynamic && x < 0.13; print(io, "reset ", nm(q[1]), ";\n")
        elseif x < 0.4; g = rand(rng, ("ccx", "cswap", "cx", "cx")); print(io, pre, g, " ", join(nm.(q[1:(g == "cx" ? 2 : 3)]), ","), ";\n")
        elseif x < 0.55; print(io, pre, rand(rng, ("swap", "cz", "cu1(0.3)", "cp(-pi/4)", "crz(0.7)", "rzz(0.2)", "ch")), " ", nm(q[1]), ",", nm(q[2]), ";\n")
        elseif x < 0.75; print(io, pre, rand(rng, ("x", "x", "t", "s", "z", "u1(0.4)", "y", "tdg", "rz(1.1)")), " ", nm(q[1]), ";\n")
        else; print(io, pre, rand(rng, ("h", "ry(0.3)", "h", "x")), " ", nm(q[1]), ";\n"); end
    end
    String(take!(io))
end
@testset "optimiser keeps the state" begin
    fewer = 0; for s in 1:120; src = opt_random(Xoshiro(s), 5, 24); o = qasm_optimize(src; most_states = s % 3 == 0 ? 4 : 4096); a, b = opt_state(src), opt_state(o.qasm); abs(dot(a, b)) > 1 - 1e-10 || println(s, "\n", src, o.qasm); @test abs(dot(a, b)) ≈ 1 atol = 1e-10; @test o.info.two_qubit_after <= o.info.two_qubit_before; fewer += o.info.two_qubit_after < o.info.two_qubit_before; end
    @test fewer > 100
end
@testset "optimiser with measurements, resets and if" begin
    for s in 1:120; src = opt_random(Xoshiro(500 + s), 4, 22; dynamic = true) * "measure a -> c;\nmeasure b[0] -> d[2];\n"; o = qasm_optimize(src); g = opt_gap(src, o.qasm); g < 1e-10 || println(s, " ", g, "\n", src, o.qasm); @test g < 1e-10; end
end
@testset "optimiser: what each pass finds" begin
    n2(s) = qasm_optimize(OPT_HDR * s).info.two_qubit_after
    @test n2("qreg q[3];h q[0];ccx q[0],q[1],q[2];") == 0; @test n2("qreg q[3];x q[1];h q[0];ccx q[0],q[1],q[2];") == 1                     # a control that is always 0 or 1
    @test n2("qreg q[3];h q[0];h q[1];ccx q[0],q[1],q[2];") == 3; @test n2("qreg q[3];h q[0];h q[1];h q[2];t q[2];h q[2];ccx q[0],q[1],q[2];") == 6      # target 0 or not
    @test n2("qreg q[3];h q[0];cx q[0],q[1];ccx q[0],q[1],q[2];") == 2                                                                     # equal controls
    @test n2("qreg q[3];h q[0];h q[1];h q[2];t q[0];t q[1];t q[2];cx q[0],q[1];cx q[1],q[2];cx q[0],q[1];") == 2                              # shortest run
    @test n2("qreg q[3];creg c[1];h q[0];cx q[0],q[1];cx q[1],q[2];h q[0];measure q[0] -> c[0];") == 1; @test n2("qreg q[3];h q[0];cx q[0],q[1];cx q[1],q[2];h q[0];") == 2      # only without a reader
    @test_throws ApiError qasm_optimize(OPT_HDR * "opaque g a;qreg q[1];g q[0];")
end
@testset "optimiser: Shor's circuit" begin
    src = read(joinpath(OPT_EX, "shor15.qasm"), String); o = qasm_optimize(src); @test opt_gap(src, o.qasm) < 1e-12; @test o.info.two_qubit_before == 44; @test o.info.two_qubit_after <= 5
    links(s) = QPUClock.run_clocked(qasm_plan(s); seed = 1).stats.links; @test links(src) == 125; @test links(o.qasm) <= 14
end
