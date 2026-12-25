# Clocked controller of the one-way processor (src/qpuclock.jl): probabilities of its readouts against full matrices, stored MINSPM amplitudes and closed formulas; mid-program measurement; control signals checked by rules and by replay; file formats.
for f in ("qpu22.jl", "oneway.jl", "pgocs.jl", "ocs_cad.jl", "qpuclock.jl"); addon(f); end
using LinearAlgebra, Random
using .OneWay: ideal_tiles, tiles_from, coupler
using .QPUClock: run_clocked, live_width, replay, check_events, write_events, read_events, write_tsv, read_tsv, Clock, Event
isdefined(Main, :ApiError) || (@eval struct ApiError <: Exception; status::Int; msg::String; end)
isdefined(Main, :qc_parse) || include(joinpath(@__DIR__, "..", "gui", "server", "qc_qasm.jl"))
isdefined(Main, :qasm_plan) || include(joinpath(@__DIR__, "..", "src", "qpuclock_qasm.jl"))
isdefined(Main, :QPUPrograms) || include(joinpath(@__DIR__, "..", "src", "qpuprograms.jl"))
const QC_ = QPUClock; const QPR = QPUPrograms; const HDR = "OPENQASM 2.0;\ninclude \"qelib1.inc\";\n"
idx(b) = sum(x << (i - 1) for (i, x) in enumerate(b)) + 1
"Probabilities of all readouts of an unmeasured program, by full matrices."
function direct(src)
    c = qc_parse(src); n = c.n; psi = zeros(ComplexF64, 2^n); psi[1] = 1; N = 2^n
    for g in c.gates, b in qc_lower(g)
        q = b.qubits .+ 1; one_(U, k) = (psi = kron(Matrix(I, 2^(n - k), 2^(n - k)), U, Matrix(I, 2^(k - 1), 2^(k - 1))) * psi); H = [1 1; 1 -1] / sqrt(2); cz() = for i in 0:N-1; (i >> (q[1] - 1)) & (i >> (q[2] - 1)) & 1 == 1 && (psi[i+1] *= -1); end
        b.name == "cx" ? (one_(H, q[2]); cz(); one_(H, q[2])) : b.name == "cz" ? cz() : one_(qc_matrix(b.name, b.params), q[1])
    end
    abs2.(psi)
end
function random_program(rng, n, m; angles = true)
    io = IOBuffer(); print(io, HDR, "qreg q[$n];\n"); for _ in 1:m
        a, b = randperm(rng, n)[1:2] .- 1; k = rand(rng, 1:(angles ? 8 : 6)); println(io, k == 1 ? "h q[$a];" : k == 2 ? "t q[$a];" : k == 3 ? "x q[$a];" : k == 4 ? "cx q[$a],q[$b];" : k == 5 ? "cz q[$a],q[$b];" : k == 6 ? "sdg q[$a];" : k == 7 ? "u3($(3rand(rng)),$(randn(rng)),$(randn(rng))) q[$a];" : "rz($(randn(rng))) q[$a];"); end
    String(take!(io))
end

@testset "readout probabilities" begin
    rng = Xoshiro(5)
    for k in 1:12
        n = 3 + k % 3; src = random_program(rng, n, 25; angles = isodd(k)); p = direct(src); @test sum(p) ≈ 1; S = zeros(2^n)
        for M in (isodd(k) ? (0,) : (0, 8)), re in (true, false); pl = qasm_plan(src; reorder = re); for s in 1:6; r = run_clocked(pl; M, seed = s); @test exp(r.logp) ≈ p[idx(r.bits)] rtol = 1e-9; @test r.stats.weight ≈ 1; end; end
    end
    src = random_program(Xoshiro(9), 3, 20); p = direct(src); pl = qasm_plan(src); c = zeros(8); N = 2000; for s in 1:N; c[idx(run_clocked(pl; seed = s).bits)] += 1; end      # and they are drawn with these probabilities
    @test sum((c[i] - N * p[i])^2 / (N * p[i]) for i in 1:8 if p[i] * N > 5) < 30; @test all(c[p .< 1e-12] .== 0)
    for q in OCSCAD.json_parse(read(joinpath(@__DIR__, "golden", "oneway_minspm.json"), String))["programs"]                                                              # amplitudes from MINSPM
        a = abs2.(complex.(parse.(Float64, q["re"]), parse.(Float64, q["im"]))); pl = qasm_plan(q["qasm"]); for s in 1:5; r = run_clocked(pl; seed = s); @test exp(r.logp) ≈ a[idx(r.bits)] rtol = 1e-8; end
    end
end
@testset "live lanes: list and vector" begin
    rng = Xoshiro(2); n = 5; for K in (n, 70, 200)
        s = QC_.Live(K); t = QC_.Live(K); psi = ComplexF64[1]; @test eltype(s.keys) == (K <= 64 ? UInt64 : K <= 128 ? UInt128 : QC_.Key{4})
        L = K == n ? (1:n) : [1, 3, K - 1, K, 2]; for q in L; v = normalize(randn(rng, ComplexF64, 2)); QC_.add!(s, q, v...); QC_.add!(t, q, v...); psi = kron(v, psi); end
        s.psi === nothing || QC_.to_list!(s); t.psi === nothing && QC_.to_plain!(t)
        for _ in 1:12; i, j = randperm(rng, n)[1:2]; U = Matrix(qr(randn(rng, ComplexF64, 2, 2)).Q); E = cis.(randn(rng, 2, 2)); for z in (s, t); QC_.one!(z, L[i], U); QC_.two!(z, L[i], L[j], E); end
            psi = kron(Matrix(I, 2^(n - i), 2^(n - i)), U, Matrix(I, 2^(i - 1), 2^(i - 1))) * psi; for k in 0:2^n-1; psi[k+1] *= E[((k>>(i-1))&1)+1, ((k>>(j-1))&1)+1]; end; end
        @test QC_.rho(s, L[2]) ≈ QC_.rho(t, L[2]) ≈ (A = reshape(psi, 2, 2, :); [sum(A[:, a, :] .* conj(A[:, b, :])) for a in 1:2, b in 1:2]); @test QC_.joint(s, L[2], L[4]) ≈ QC_.joint(t, L[2], L[4])
        p = 1.0; o = [1, 0, 1, 1, 0]; for (i, q) in enumerate(L); a = QC_.take!(s, q, _ -> o[i]); b = QC_.take!(t, q, _ -> o[i]); @test a[2] ≈ b[2]; p *= a[2]; end; @test p ≈ abs2(psi[idx(o)]); @test s.L == t.L == 0
    end
    for T in (UInt64, UInt128, QC_.Key{4}), i in (0, 5, 63, 64, 70, 130, 199); i < 8sizeof(T) || continue; k = QC_.flip(QC_.kzero(T), i); @test all(QC_.bit(k, j) == (j == i) for j in 0:8sizeof(T)-1); @test QC_.flip(k, i) == QC_.kzero(T); end
    s = QC_.Live(3; cut = 1e-3); QC_.add!(s, 1, sqrt(1 - 1e-4), 1e-2); QC_.one!(s, 1, ComplexF64[1 0.01; -0.01 1]); @test s.dropped > 0 && s.dropped < 1e-3
    s = QC_.Live(60); f = 1 / sqrt(2); @test_throws QC_.TooEntangled for q in 1:60; QC_.add!(s, q, f, f); end
end
@testset "order" begin
    @test live_width(qasm_plan(QPR.bv(100, big(7)))) == 2; @test live_width(qasm_plan(QPR.adder(3, 1, 2))) <= 8
    rng = Xoshiro(3); n = 5; ops = [sort(randperm(rng, n)[1:rand(rng, 1:2)]) for _ in 1:60]; cs = [rand(rng) < 0.2 ? [rand(rng, 1:2)] : Int[] for _ in 1:60]; h = QC_.exec_order(n, 2, ops, cs); at = invperm(h.order)
    @test all(at[i] < at[j] for i in 1:60 for j in i+1:60 if !isdisjoint(ops[i], ops[j]) || !isdisjoint(cs[i], cs[j])); @test all(at[findlast(o -> q in o, ops)] == findfirst(e -> q in e, h.ends) for q in 1:n); @test sum(length, h.ends) == n
end
@testset "measurement in mid-program" begin
    P(m, f, t) = abs2(sum(cis(2π * k * (f - m / 2^t)) for k in 0:2^t-1) / 2^t); a = qasm_plan(QPR.qpe(4, 0.3)); b = qasm_plan(QPR.qpe_iterative(4, 0.3)); @test !a.dynamic && b.dynamic
    for s in 1:15, pl in (a, b), M in (0, 65536); r = run_clocked(pl; seed = s, M); @test exp(r.logp) ≈ P(Int(QPR.cbits_to_int(r.cbits)), 0.3, 4) atol = 2e-4 rtol = M == 0 ? 1e-9 : 2e-3; end
    tele = HDR * "qreg q[3];creg a[1];creg b[1];creg o[1];\nu3(1.1,0.4,0.2) q[0];h q[1];cx q[1],q[2];cx q[0],q[1];h q[0];measure q[0] -> a[0];measure q[1] -> b[0];if(b==1) x q[2];if(a==1) z q[2];u3(-1.1,-0.2,-0.4) q[2];measure q[2] -> o[0];"      # sent state is undone: always 0
    seen = Set{Any}(); for s in 1:30; r = run_clocked(qasm_plan(tele); seed = s); @test r.cbits[3] == 0; push!(seen, r.cbits[1:2]); end; @test length(seen) == 4
    r = run_clocked(qasm_plan(HDR * "qreg q[2];creg c[2];x q[0];measure q[0] -> c[1];reset q[0];x q[1];if(c==2) x q[0];if(c==1) x q[1];")); @test r.bits == [1, 1] && r.cbits == [0, 1]                       # classical register, lowest bit first
    r = run_clocked(qasm_plan(HDR * "qreg q[1];creg c[2];h q[0];measure q[0] -> c[0];h q[0];h q[0];measure q[0] -> c[1];"); seed = 3); @test r.cbits[1] == r.cbits[2]
    pl = qasm_plan(HDR * "qreg q[2];creg c[1];h q[0];cx q[0],q[1];measure q[0] -> c[0];"); f = run_clocked(pl; force = (bits = [1, 1], ids = Dict(1 => 1))); @test f.bits == [1, 1] && f.logp ≈ log(1 / 2)          # wanted outcomes
    @test run_clocked(qasm_plan(HDR * "qreg q[2];x q[1];")).bits == [0, 1]; @test_throws ApiError qc_parse(HDR * "qreg q[1];creg c[1];if(c==1) x q[0];")
end
@testset "known answers" begin
    for (name, _, src, good) in QPR.programs(); r = [run_clocked(qasm_plan(src); seed = s, M = 65536) for s in 1:12]; k = count(x -> good(QPR.cbits_to_int(x.cbits)), r); @test (name in ("bv100", "adder32") ? k == 12 : name == "grover5" ? k >= 11 : 1 <= k); end
    @test QPR.decode_shor(4) == (3, 5) && QPR.decode_shor(12) == (3, 5) && QPR.decode_shor(0) === nothing && QPR.decode_shor(8) === nothing
end
@testset "imperfect tiles" begin
    F = OneWay.link_matrix(1.5; C = [(p, k - 0.02) for (p, k) in OneWay.link_columns()]); src = QPR.adder(3, 5, 6); pl = qasm_plan(src); ok(t; c...) = count(QPR.cbits_to_int(run_clocked(pl, t; seed = s, c...).cbits) == 11 for s in 1:200) / 200
    @test ok(ideal_tiles()) == 1; a = ok(tiles_from(F, coupler(0.48))); @test 0.05 < a < 0.98; @test 0.05 < ok(ideal_tiles(vis = 0.99)) < 0.98; @test ok(ideal_tiles(vis = 0.999)) > ok(ideal_tiles(vis = 0.97)); r = run_clocked(pl, ideal_tiles(vis = 0.5); seed = 2); @test 0 < r.stats.weight < 0.9            # photons that do not interfere give patterns that should be impossible
    one_ = qasm_plan(HDR * "qreg q[1];rx(1.0) q[0];"); B = coupler(0.4); T = tiles_from(OneWay.link_matrix(), B); N = 2000                          # two steps by hand: outcome probabilities of the real tile
    @test abs(sum(run_clocked(one_, ideal_tiles(); seed = s).bits[1] for s in 1:N) / N - sin(0.5)^2) < 0.035
    w = zeros(2); for s in 1:N; r = run_clocked(qasm_plan(HDR * "qreg q[1];h q[0];z q[0];h q[0];"), T; seed = s); w[r.bits[1]+1] += 1; end; @test 0.9 < w[2] / N < 0.999
end

const SRC_ = QPR.shor15()
@testset "control signals" begin
    pl = qasm_plan(SRC_); for (c, M) in ((Clock(), 65536), (Clock(links = 1, reads = 1), 0), (Clock(detect = 9, settle = 0, route = 0, links = 3, reads = 2), 256))
        r = run_clocked(pl; clock = c, M, seed = 4, trace = true); e = r.events; @test isempty(check_events(e, c)); p = replay(e); @test [p.bits[q] for q in 1:pl.n] == r.bits; @test p.logp ≈ r.logp atol = 1e-8
        @test e[end].cycle == r.stats.cycles; @test count(x -> x.type == QC_.LINK, e) == r.stats.tries; @test count(x -> x.type == QC_.HERALD && x.result >= 128, e) == r.stats.links; @test count(x -> x.type == QC_.NODE, e) == r.stats.nodes == count(x -> x.type in (QC_.READ, QC_.READZ), e)
        M > 0 && @test all(abs(x.phase / 2π * M - round(x.phase / 2π * M)) < 1e-6 for x in e if x.type == QC_.PHASE); M == 65536 && @test all(x -> mod(2π * x.dac / 65536 - x.phase + (x.type in (QC_.PHASE, QC_.READ) ? π / 2 : 0.0) + π, 2π) - π |> abs < 1e-9, e)      # the coupler of the read tile adds -pi/2
    end
    @test run_clocked(pl; seed = 4).bits == run_clocked(pl; seed = 4, trace = true).bits; t(c) = sum(run_clocked(pl; clock = c, seed = s).stats.cycles for s in 1:5); @test t(Clock(links = 1, reads = 1)) > t(Clock()); @test t(Clock(detect = 40)) > 5t(Clock())
    r = run_clocked(qasm_plan(HDR * "qreg q[1];rz(1e-7) q[0];h q[0];rx(1e-7) q[0];h q[0];rz(-1e-7) q[0];h q[0];"); M = 256, trace = true); @test any(x -> x.type == QC_.PHASE && x.dac % 256 == 0 && mod(x.dac, 16384) != 0, r.events)          # a tiny phase stays one step
    d = run_clocked(qasm_plan(QPR.qpe_iterative(4, 0.3)); seed = 2, trace = true); @test isempty(check_events(d.events, Clock())); @test replay(d.events).bits[2] == 1                                                    # with `if` and reset
    c = Clock(); r = run_clocked(pl; seed = 4, trace = true); e = r.events; edit(k; kw...) = (v = copy(e); f = [get(kw, n, getfield(e[k], n)) for n in fieldnames(Event)]; v[k] = Event(f...); sort!(v; by = x -> x.cycle, alg = MergeSort)); F(T, i = 5) = findall(x -> x.type == T, e)[i]
    later(k, d) = edit(k; cycle = e[k].cycle + d); for (i_, v) in enumerate((later(F(QC_.PHASE), -1), later(F(QC_.READ), -1), later(F(QC_.CLICK), 1), later(F(QC_.HERALD), -1), later(F(QC_.READZ), -1), later(F(QC_.NODE, 20), 5000), edit(F(QC_.LINK); tile = 99), edit(F(QC_.PHASE); tile = 77), edit(F(QC_.PHASE); dac = e[F(QC_.PHASE)].dac + 1), e[setdiff(1:end, F(QC_.READ))], e[setdiff(1:end, F(QC_.CLICK, 9))])); isempty(check_events(v, c)) && println("rule not checked: change ", i_); @test !isempty(check_events(v, c)); end
    @test any(occursin("never read", x) for x in check_events(e[setdiff(1:end, F(QC_.READ))], c)); @test any(occursin("never read", x) for x in check_events(e[setdiff(1:end, F(QC_.READZ))], c))
    x_ = [k for k in eachindex(e) if e[k].type == QC_.PHASE]; @test all(!isempty(check_events(later(k, -1), c)) for k in x_)                  # no phase could have been set one cycle earlier
    k = findfirst(i -> e[i].type == QC_.LINK && e[i].try_ == 2, eachindex(e)); @test !isempty(check_events(later(k, -1), c)); l = F(QC_.LINK, 1); m = findfirst(i -> i > l && e[i].type == QC_.LINK, eachindex(e)); @test !isempty(check_events(edit(m; cycle = e[l].cycle, tile = e[l].tile), c))
    @test_throws ErrorException replay(edit(F(QC_.BIT, 1); result = 1 - e[F(QC_.BIT, 1)].result)); wrong = 0; for i in 1:20; j = F(QC_.CLICK, i); v = try replay(edit(j; result = 1 - e[j].result)) catch; nothing end; (v === nothing || abs(v.logp - r.logp) > 1e-6) && (wrong += 1); end; @test wrong >= 10      # a changed click gives another readout or another probability (some only lead to another allowed run)
    j = F(QC_.PHASE, 12); v = try replay(edit(j; phase = e[j].phase + 0.8)) catch; nothing end; @test v === nothing || abs(v.logp - r.logp) > 1e-6
end
@testset "spare photons" begin
    pl = qasm_plan(SRC_); c = Clock(); r = run_clocked(pl; seed = 4, trace = true); e = r.events; S = [x for x in e if x.type == QC_.SPARE]; @test length(S) == r.stats.nodes; sz = Dict(x.node => Int(x.try_) for x in e if x.type == QC_.NODE)
    used = Dict(k => 0 for k in keys(sz)); for x in e; x.type == QC_.LINK && (used[x.node] += 1; used[x.node2] += 1); x.type == QC_.SPARE && (used[x.node] += x.try_); x.type in (QC_.CLICK, QC_.CLICKZ) && (used[x.node] += 1); end; @test used == sz; @test r.stats.photons == sum(values(sz)) == r.stats.nodes + 20 * r.stats.links
    @test Set(x.result for x in S) == Set((0x00, 0x01)); @test !isempty(check_events(filter(x -> x !== S[7], e), c)); k = findfirst(==(S[7]), e); f(; kw...) = (x = e[k]; v = copy(e); v[k] = Event((get(kw, n, getfield(x, n)) for n in fieldnames(Event))...); v); @test !isempty(check_events(f(; try_ = S[7].try_ - 1), c))
    j = [i for i in eachindex(e) if e[i].type == QC_.SPARE && any(x -> x.type == QC_.CLICK && x.node == e[i].node, e)]; bad = 0; for i in j[1:20]; k = i; q = try replay(f(; result = 1 - e[i].result)) catch; nothing end; (q === nothing || q.bits != replay(e).bits || abs(q.logp - r.logp) > 1e-6) && (bad += 1); end; @test bad >= 5                             # the parity matters
    # one photon left alone spoils the phase: (|000> + |111>)/sqrt2 with one photon read at phase 0 and one lost leaves a mixture; read in the same basis it is only a known sign
    g = zeros(8); g[1] = g[8] = 1 / sqrt(2); m = reshape(g, 2, 2, 2); H2 = [1 1; 1 -1] / sqrt(2); keep(a, b) = [sum(H2[a, i] * H2[b, j] * m[i, j, k] for i in 1:2, j in 1:2) for k in 1:2]; lost = sum(keep(1, b) * keep(1, b)' for b in 1:2) / sum(sum(abs2, keep(1, b)) for b in 1:2); @test tr(lost^2) ≈ 0.5; @test all(abs(abs(normalize(keep(a, b))' * [1, (-1)^(a + b)] / sqrt(2)) - 1) < 1e-12 for a in 1:2, b in 1:2)
    b = Clock(spare = 1); q = run_clocked(pl; clock = b, seed = 4, trace = true); @test !q.stats.ok && q.stats.short > 0; @test any(occursin("spare photons", x) for x in check_events(q.events, b)); @test r.stats.ok
end
@testset "files" begin
    pl = qasm_plan(QPR.qpe(3, 0.2)); c = Clock(MHz = 500); r = run_clocked(pl; M = 1024, trace = true, seed = 7); io = IOBuffer(); write_events(io, r.events, pl.n, c; meta = "{\"name\":\"q\"}"); b = take!(io)
    d = read_events(IOBuffer(b)); @test d.events == r.events && d.lanes == 4 && d.MHz == 500 && d.meta == "{\"name\":\"q\"}"; @test length(b) == 32 + 16 + 40 * length(r.events); @test sizeof(Event) == 40
    u(T, o) = ltoh(reinterpret(T, b[o+1:o+sizeof(T)])[1]); k = findfirst(x -> x.type == QC_.PHASE, r.events); o = 48 + 40 * (k - 1); e = r.events[k]; @test String(b[1:8]) == "QPUEVT01" && u(UInt32, 8) == 40 && u(UInt64, 16) == length(r.events)          # the layout that other readers rely on
    @test u(UInt64, o) == e.cycle && u(Float64, o + 8) == e.phase && u(UInt32, o + 16) == e.node && u(UInt16, o + 28) == e.lane && u(UInt16, o + 32) == e.tile && u(UInt16, o + 36) == e.dac && b[o+39] == 4 && b[o+40] == e.result
    write_tsv(io, r.events, pl.n, c; meta = "{\"name\":\"q\"}"); s = String(take!(io)); d = read_tsv(IOBuffer(s)); @test d.events == r.events && d.lanes == 4 && d.MHz == 500 && d.meta == "{\"name\":\"q\"}"; f = split(split(s, '\n')[3+k], '\t'); @test f[3] == "PHASE" && parse(Float64, f[2]) ≈ 2 * e.cycle
    @test_throws Exception read_events(IOBuffer(b[1:end-1])); @test_throws ErrorException read_events(IOBuffer([b; 0x00])); @test_throws ErrorException read_events(IOBuffer([0x00; b[2:end]])); @test_throws ErrorException read_tsv(IOBuffer("x\ny\nz\n"))
end
