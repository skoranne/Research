# Codes from projective planes, their circuits, decoder, error statistics and the state-vector simulator (src/pgcode.jl). References: brute force over all words, exact gate matrices, the Steane code, and the
# state vector against the Pauli-frame tables for the same errors.
addon("pgocs.jl"); addon("pgcode.jl")
using LinearAlgebra, Random
import KernelAbstractions
const PGC = Main.PGCode
const PCPU = KernelAbstractions.CPU()

@testset "pgcode: codes" begin
    c = PGC.pg_code(4); @test (c.n, c.k, length(c.H)) == (22, 2, 10)
    @test all(count_ones(h) == 6 for h in c.H) && all(h >> 21 & 1 == 1 for h in c.H) && all(iseven(count_ones(a & b)) for a in c.H, b in c.H)
    s, l = PGC.weight_enumerator(c); @test sum(values(s)) == 2^10 && s[6] == 21 && s[22] == 1; @test sum(values(l)) == 3 * 2^10 && minimum(keys(l)) == 6 && l[6] == 168 && l[8] == 360
    @test [isodd(count_ones(a & b)) for a in c.LX, b in c.LZ] == I(2) && all(iseven(count_ones(a & h)) for a in vcat(c.LX, c.LZ), h in c.H)
    c = PGC.pg_code(2); @test (c.n, c.k, PGC.code_distance(c)) == (7, 1, 3); @test PGC.weight_enumerator(c)[1] == Dict(0 => 1, 4 => 7); @test_throws ArgumentError PGC.pg_code(3)
end

@testset "pgcode: circuit and faults" begin
    for q in (2, 4)
        c = PGC.pg_code(q); L = PGC.best_schedule(c); @test sort(reduce(vcat, L)) == sort([(j, d) for j in eachindex(c.H) for d in PGC.support(c.H[j])])
        @test all(allunique(first.(l)) && allunique(last.(l)) for l in L); q == 4 && @test length(L) == 10
        n = PGC.uniform_noise(1e-3)
        for R in 1:(q == 2 ? 2 : 1); C = PGC.memory_circuit(c, R); T = PGC.fault_table(C); for b in (:x, :z); @test PGC.min_faults(PGC.mechanisms(C, T, n, b); wmax = 6) == (q == 2 ? 2 : 4); end; end     # below the code distances 3 and 6: errors of the ancillas spread
        C = PGC.memory_circuit(c, 1); @test count(o -> o.kind === :C, C.ops) == 2sum(count_ones, c.H) && count(o -> o.kind === :I, C.ops) == 2length(L) * (c.n + length(c.H))
    end
    # distance finder on sets with known answers: a chain of detectors with a logical bit at one end needs all of its links
    for w in 1:6; D = Dict((UInt128(1) << i ⊻ (i > 0 ? UInt128(1) << (i - 1) : UInt128(0))) & ((UInt128(1) << (w - 1)) - 1) => 0 for i in 0:w-1)
        M = Dict((k, UInt128(i == 1)) => 0.1 for (i, k) in enumerate(sort!(collect(keys(D))))); length(D) == w && @test PGC.min_faults(M) == w; end
    # decoder: every single fault of the 22-qubit circuit is corrected; the table prefers the likelier class
    c = PGC.pg_code(4); C = PGC.memory_circuit(c, 1); T = PGC.fault_table(C); n = PGC.uniform_noise(1e-3); dx, dz = (PGC.TableDecoder(PGC.mechanisms(C, T, n, b)) for b in (:x, :z))
    @test all(PGC.decode(dx, e[1]) == e[2] && PGC.decode(dz, e[3]) == e[4] for t in T for e in t)
    d = PGC.TableDecoder(Dict((UInt128(1), UInt128(0)) => 0.01, (UInt128(1), UInt128(1)) => 0.02, (UInt128(2), UInt128(1)) => 0.01, (UInt128(4), UInt128(1)) => 0.01, (UInt128(8), UInt128(0)) => 0.01, (UInt128(16), UInt128(1)) => 0.01); order = 2)
    @test PGC.decode(d, UInt128(1)) == 1 && PGC.decode(d, UInt128(3)) == 0 && PGC.decode(d, UInt128(14)) == 0 && PGC.decode(d, UInt128(30)) == 1 && PGC.decode(d, UInt128(32)) === missing
end

@testset "pgcode: error rates" begin
    c = PGC.pg_code(4); C = PGC.memory_circuit(c, 1); T = PGC.fault_table(C)
    r(p, shots) = (n = PGC.uniform_noise(p); D = [PGC.mechanisms(C, T, n, b) for b in (:x, :z)]; (PGC.sample_memory(C, T, n, PGC.TableDecoder.(D; order = 3)...; shots, seed = 3), sum(PGC.failure_pairs.(D))))
    a, m = r(3e-4, 2_000_000); lo, hi = PGC.wilson(a.failures, a.shots); @test lo < 1.12m && hi > 0.95m                       # pairs of faults explain the rate at small p
    b, _ = r(3e-3, 100_000); s = log(b.failures / b.shots / (a.failures / a.shots)) / log(10); @test 1.7 < s < 2.8              # every single fault is corrected, so the slope is at least 2
    # sampling against the exact probability of one known circuit: one fault location class, Steane, decoder that never corrects
    c2 = PGC.pg_code(2); C2 = PGC.memory_circuit(c2, 1); T2 = PGC.fault_table(C2); n = PGC.Noise(pm = 0.01); e = PGC.TableDecoder(Dict{Tuple{UInt128,UInt128},Float64}(); order = 1)
    z = PGC.sample_memory(C2, T2, n, e, e; shots = 200_000); @test z.failures / z.shots ≈ 1 - 0.99^6 rtol = 0.03; @test z.unmatched == z.failures
    @test all(isapprox.(PGC.wilson(10, 100), (0.0552, 0.1744); atol = 1e-3)); @test PGC.wilson(0, 1000)[1] == 0
end

@testset "pgcode: state vector" begin
    n = 5; rng = Xoshiro(2); s = PGC.State(PCPU, n; T = ComplexF64); v = zeros(ComplexF64, 2^n); v[1] = 1; bit(k, q) = (k >> q) & 1
    full1(U, q) = [((i ⊻ j) & ~(1 << q)) == 0 ? U[bit(i, q)+1, bit(j, q)+1] : 0im for i in 0:2^n-1, j in 0:2^n-1]
    for _ in 1:25
        q, p = randperm(rng, n)[1:2] .- 1; U = Matrix(qr(randn(rng, ComplexF64, 2, 2)).Q); PGC.gate1!(s, U, q); v = full1(U, q) * v
        PGC.cnot!(s, q, p); v = v[[(bit(k, q) == 1 ? k ⊻ (1 << p) : k) + 1 for k in 0:2^n-1]]; PGC.cz!(s, p, (p + 1) % n); v .*= [bit(k, p) * bit(k, (p + 1) % n) == 1 ? -1 : 1 for k in 0:2^n-1]
    end
    KernelAbstractions.synchronize(PCPU); @test s.v ≈ v; @test PGC.norm2(s) ≈ 1; @test PGC.prob1(s, 3) ≈ sum(abs2(v[k+1]) for k in 0:2^n-1 if bit(k, 3) == 1)
    X = full1(PGC.XG, 0) * full1(PGC.YG, 2) * full1(PGC.ZG, 4); @test PGC.pauli_expect(s, 0b00101, 0b10100) ≈ real(dot(v, X * v)) atol = 1e-12
    p = PGC.prob1(s, 1); b = PGC.measure!(s, 1, rng); w = [bit(k, 1) == b ? v[k+1] : 0im for k in 0:2^n-1]; KernelAbstractions.synchronize(PCPU); @test s.v ≈ w / norm(w)
    # encoder: code space of the checks, logical operators as set by the Bloch angles
    c = PGC.pg_code(2); s = PGC.State(PCPU, 7; T = ComplexF64); PGC.encode!(s, c, [(1.1, 0.4)])
    @test all(PGC.pauli_expect(s, h, 0) ≈ 1 && PGC.pauli_expect(s, 0, h) ≈ 1 for h in Int.(c.H)); @test PGC.pauli_expect(s, 0, Int(c.LZ[1])) ≈ cos(1.1); @test PGC.pauli_expect(s, Int(c.LX[1]), 0) ≈ sin(1.1) * cos(0.4)
    a = PGC.unencode!(s, c); @test abs2(dot(PGC.logical_target(c, [(1.1, 0.4)]), a)) ≈ 1
end

@testset "pgcode: protocol, state vector against Pauli frames" begin
    c = PGC.pg_code(2); C = PGC.memory_circuit(c, 1; na = 2); T = PGC.fault_table(C); n = PGC.uniform_noise(0.02); dx, dz = (PGC.TableDecoder(PGC.mechanisms(C, T, n, b)) for b in (:x, :z)); s = PGC.State(PCPU, 9); bad = 0
    for seed in 1:25
        r = PGC.run_protocol(s, C, T, n, dx, dz; ang = [(1.1, 0.4)], rng = Xoshiro(seed)); @test r.matches && (r.fidelity > 0.99999) == r.success_frame; bad += !r.success_frame
    end
    @test 0 < bad < 25                                                                                  # both outcomes were compared
    r = PGC.run_protocol(s, C, T, n, dx, dz; ang = [(1.1, 0.4)], faults = [(findfirst(o -> o.kind === :M, C.ops), 1)]); @test r.fidelity > 0.99999 && r.detectors[1] != 0
    # the 22-qubit code with one ancilla used in turn (23 qubits), a state that is not a stabiliser state on both logical qubits, two faults
    c = PGC.pg_code(4); C = PGC.memory_circuit(c, 1; na = 1); T = PGC.fault_table(C); dx, dz = (PGC.TableDecoder(PGC.mechanisms(C, T, n, b); order = 1) for b in (:x, :z)); s = PGC.State(PCPU, 23)
    cn = findall(o -> o.kind === :C, C.ops); r = PGC.run_protocol(s, C, T, n, dx, dz; ang = [(1.1, 0.4), (2.0, -0.9)], chi = 0.7, faults = [(cn[8], 7)]); @test r.fidelity > 0.9999 && r.matches && r.success_frame
end
