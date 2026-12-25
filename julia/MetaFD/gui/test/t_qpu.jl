# QPU timeline page: run, control files, independent check (server/qpu_api.jl).
using Base64
@testset "qpu examples and MINSPM histograms" begin
    E = GET("/api/qpu/examples")["examples"]; @test Set(e["name"] for e in E) == Set(["adder32", "bv100", "grover5", "qpe5", "qpe5_iterative", "shor15"])
    for e in E, k in (e["minspm"] === nothing ? () : (1,))
        c = e["minspm"]["counts"]; n = e["minspm"]["shots"]; @test sum(values(c)) == n == 1000; r = POST("/api/qpu/run", Dict("qasm" => e["qasm"], "name" => e["name"], "shots" => 400)); N = r["shots"]; @test 0 < N <= 400 && r["register"] == "classical bits"
        q = Dict(x["bits"] => x["n"] for x in r["counts"]); @test all(b -> length(b) == length(first(keys(c))), keys(q)); @test sum(abs(get(q, b, 0) / N - get(c, b, 0) / 1000) for b in union(keys(q), keys(c))) / 2 < 0.05 + 1.4 / sqrt(N)          # same distribution within the noise of the samples
    end
    @test count(e -> e["minspm"] !== nothing, E) == 4
end
@testset "qpu control file" begin
    src = only(e["qasm"] for e in GET("/api/qpu/examples")["examples"] if e["name"] == "qpe5_iterative"); go(; kw...) = POST("/api/qpu/run", merge(Dict{String,Any}("qasm" => src, "name" => "it", "shots" => 0), Dict(string(k) => v for (k, v) in kw)))
    r = go(); b = POST("/api/qpu/check", Dict("file" => r["file"])); t = POST("/api/qpu/check", Dict("tsv" => r["tsv"])); @test b == t; @test b["timing_ok"] && b["replay_ok"] && isempty(b["broken_rules"]); @test b["events"] == r["stats"]["events"] == length(split(strip(r["tsv"]), '\n')) - 3
    @test b["prob"] ≈ r["prob"] rtol = 1e-6; @test b["meta"]["cbits"] == r["word"]; @test b["meta"]["readout"] == b["replayed"]; @test go(; seed = 1)["file"] == r["file"]; @test r["counts"] == []
    c = go(; clock = Dict("MHz" => 250, "detect" => 9, "settle" => 5, "route" => 2, "links" => 1, "reads" => 1)); k = POST("/api/qpu/check", Dict("file" => c["file"])); @test k["timing_ok"] && k["replay_ok"] && k["MHz"] == 250; @test c["stats"]["cycles"] > 1.5 * r["stats"]["cycles"]; @test c["stats"]["us"] ≈ c["stats"]["cycles"] / 250
    raw = base64decode(r["file"]); m = Int(reinterpret(UInt32, raw[29:32])[1]); bit = findlast(i -> raw[32+m+40i-1] == 9, 1:b["events"]); bad = copy(raw); bad[32+m+40bit] ⊻= 1; k = POST("/api/qpu/check", Dict("file" => base64encode(bad))); @test k["timing_ok"] && !k["replay_ok"]          # a changed readout bit
    ph = findfirst(i -> raw[32+m+40i-1] == 4, 1:b["events"]); bad = copy(raw); bad[32+m+40(ph-1)+1] = 0x00; k = POST("/api/qpu/check", Dict("file" => base64encode(bad))); @test !k["timing_ok"]                                                                      # a phase set in cycle 0
    ev = QPUClock.read_events(IOBuffer(raw)); w = [e.type in (QPUClock.PHASE, QPUClock.READ) ? QPUClock.Event(e.cycle, e.phase + 0.8, e.node, e.node2, e.step, e.lane, e.lane2, e.tile, e.try_, QPUClock.dac16(e.phase + 0.8 - π / 2), e.type, e.result) : e for e in ev.events]; io = IOBuffer(); QPUClock.write_events(io, w, ev.lanes, QPUClock.Clock(); meta = ev.meta)
    k = POST("/api/qpu/check", Dict("file" => base64encode(take!(io)))); @test k["timing_ok"] && !k["replay_ok"] && occursin("probability", k["replay_error"]); @test r["stats"]["ok"] && r["stats"]["photons"] > 20 * r["stats"]["links"]      # wrong settings, same clicks
    js = read(joinpath(GUI_ROOT, "static", "views", "qpu.js"), String); @test occursin("QPUEVT01", js); @test occursin(join(("'" * n * "'" for n in QPUClock.EVENT_NAMES), ", "), js)                                                         # the page reads the same format
end
@testset "qpu repeats a failed run" begin
    src = only(e["qasm"] for e in GET("/api/qpu/examples")["examples"] if e["name"] == "shor15"); r = POST("/api/qpu/run", Dict("qasm" => src, "shots" => 0, "seed" => 1)); pl = qasm_plan(src); @test !QPUClock.run_clocked(pl; M = 65536, seed = 1).stats.ok      # seed 1 runs out of spare photons
    k = POST("/api/qpu/check", Dict("file" => r["file"])); @test r["stats"]["ok"] && k["timing_ok"] && k["replay_ok"] && k["meta"]["seed"] > 1
end
@testset "qpu refuses" begin
    st(b) = status_of(() -> POST("/api/qpu/run", b)); H = "OPENQASM 2.0;include \"qelib1.inc\";"
    @test st(Dict("qasm" => "")) == 400; @test st(Dict("qasm" => H * "qreg q[2];cx q[0],q[0];")) == 400; @test st(Dict("qasm" => H * "qreg q[1];h q[0];", "M" => 6)) == 400; @test st(Dict("qasm" => H * "qreg q[1];h q[0];", "clock" => "x")) == 400; @test st(Dict("qasm" => H * "qreg q[1];h q[0];", "clock" => Dict("detect" => 0))) == 400
    @test st(Dict("qasm" => H * "qreg q[40];h q;" * join("cz q[$i],q[$j];" for i in 0:38 for j in i+1:39))) == 400          # too entangled, said so
    ck(b) = status_of(() -> POST("/api/qpu/check", b)); @test ck(Dict("file" => "AAAA")) == 400; @test ck(Dict("file" => "%%%")) == 400; @test ck(Dict("tsv" => "a\nb")) == 400; r = POST("/api/qpu/run", Dict("qasm" => H * "qreg q[1];h q[0];", "shots" => 0)); raw = base64decode(r["file"])
    m = Int(reinterpret(UInt32, raw[29:32])[1]); b = copy(raw); b[32+m+8] = 0xff; @test ck(Dict("file" => base64encode(b))) == 400                                                             # cycle beyond 2^63
    rng = Xoshiro(1); for _ in 1:60; b = copy(raw); for _ in 1:3; b[rand(rng, 1:length(b))] = rand(rng, UInt8); end; @test ck(Dict("file" => base64encode(b))) in (200, 400); end                                                                 # damaged files never crash the server
end
