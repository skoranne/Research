# Quantum computer page (server/qc_qasm.jl, qc_photonic.jl, qc_api.jl): parser, simulator, compiler, peephole, Clements,
# permanents, linear-optics CZ gadgets, Fock-space simulation vs statevector, support-preserving rounding, the agreed
# MINSPM hand-off formats (metafd-photonic/1, metafd-photonic-noise/1) and 4xx on garbage.
using Random, LinearAlgebra

const QHDR = "OPENQASM 2.0;\ninclude \"qelib1.inc\";\n"
qprog(n, body) = QHDR * "qreg q[$(n)];\n" * body
apierr(f) = try f(); nothing catch e; e isa ApiError ? e : rethrow() end
updist(U, V) = qc_phase_dist(vec(U), vec(V))[1]               # max |U − e^{iφ} V|

"Random program text over the qelib1 subset (fixed rng)."
function qrandprog(rng, n, len; gates = ["h", "x", "y", "z", "s", "sdg", "t", "tdg", "sx", "rx", "ry", "rz", "u1", "u2", "u3", "cx", "cz", "cy", "ch", "swap", "crz", "cu1", "cu3", "rzz", "ccx", "cswap"])
    io = IOBuffer()
    for _ in 1:len
        g = rand(rng, gates); a, p = QC_ARITY[g]
        a > n && continue
        qs = randperm(rng, n)[1:a] .- 1
        ps = [rand(rng, (string(round(2π * rand(rng) - π, digits = 6)), "pi/4", "-pi/2", "3*pi/4", "0.001")) for _ in 1:p]
        print(io, g, isempty(ps) ? "" : "(" * join(ps, ",") * ")", " ", join(["q[$(q)]" for q in qs], ","), ";\n")
    end
    qprog(n, String(take!(io)))
end

@testset "parser" begin
    @testset "qelib1 coverage: every gate parses and lowers to the basis with the same unitary" begin
        for (g, (a, p)) in sort(collect(QC_ARITY))
            ps = p == 0 ? "" : "(" * join(["0.3*$(k)+0.1" for k in 1:p], ",") * ")"
            c = qc_parse(qprog(3, "$(g)$(ps) " * join(["q[$(k)]" for k in 0:a-1], ",") * ";"))
            @test length(c.gates) == 1
            b = qc_compile_basis(c)
            @test all(x -> x.name in QC_BASIS, b.gates)
            @test updist(qc_unitary(c), qc_unitary(b)) < 1e-10
        end
    end
    @testset "comments, gate definitions, broadcast, measure" begin
        src = QHDR * "/* block\n comment */ qreg q[2]; // line comment\ncreg c[2];\n" *
              "gate bell a, b { h a; cx a, b; }\ngate rot(t) a { rz(t/2) a; rz(t/2) a; }\nbell q[0], q[1];\nrot(pi) q;\nbarrier q;\nmeasure q -> c;"
        c = qc_parse(src)
        @test c.n == 2 && length(c.gates) == 2 + 4
        @test length(c.measures) == 2
        ref = qc_parse(qprog(2, "h q[0]; cx q[0],q[1]; z q[0]; z q[1];"))
        @test updist(qc_unitary(c), qc_unitary(ref)) < 1e-12
    end
    @testset "round trip: parse ∘ qc_to_qasm = identity" begin
        rng = MersenneTwister(7)
        for _ in 1:10
            c = qc_compile_basis(qc_parse(qrandprog(rng, 4, 25)))
            c2 = qc_parse(qc_to_qasm(c))
            @test [g.name for g in c2.gates] == [g.name for g in c.gates]
            @test [g.qubits for g in c2.gates] == [g.qubits for g in c.gates]
            @test all(isapprox.(reduce(vcat, [g.params for g in c2.gates]; init = Float64[]), reduce(vcat, [g.params for g in c.gates]; init = Float64[]); atol = 1e-12))
        end
    end
    @testset "malformed QASM: ApiError 400 with the line number" begin
        bad = [(qprog(2, "h q[0];\ncx q[0],q[5];"), "line 5"),
               (qprog(2, "h q[0];\n\nfoo q[1];"), "line 6"),
               (qprog(2, "rx(pi/) q[0];"), "line 4"),
               (qprog(2, "cx q[0];"), "line 4"),
               (qprog(2, "h q[0];\ngate g a { h a;\n"), "line 5"),
               (QHDR * "qreg q[99999999999999999999999];", "line 3"),
               (qprog(2, "if (c==1) x q[0];"), "line 4"),
               (qprog(2, "cx q[0],q[0];"), "line 4")]
        for (src, ln) in bad
            e = apierr(() -> qc_parse(src))
            @test e !== nothing && e.status == 400
            e === nothing || @test occursin(ln, e.msg)
        end
        @test apierr(() -> qc_parse("h q[0];")) !== nothing          # no qreg
        @test apierr(() -> qc_parse(qprog(15, ""))) !== nothing        # beyond the 14-qubit simulator
    end
end

@testset "statevector: Bell, GHZ, QFT-3 closed forms" begin
    ψ = qc_statevector(qc_parse(qprog(2, "h q[0]; cx q[0],q[1];")))
    @test isapprox(ψ, [1, 0, 0, 1] ./ sqrt(2); atol = 1e-14)
    ψ = qc_statevector(qc_parse(qprog(3, "h q[0]; cx q[0],q[1]; cx q[1],q[2];")))
    g = zeros(ComplexF64, 8); g[1] = g[8] = 1 / sqrt(2)
    @test isapprox(ψ, g; atol = 1e-14)
    # QFT on |x⟩ (qubit k = bit k): amplitude of |y⟩ = e^{2πi x y / 8}/√8
    src = read(joinpath(GUI_ROOT, "static", "qasm", "qft3.qasm"), String)
    ψ = qc_statevector(qc_parse(src))
    @test isapprox(ψ, [cis(2π * 1 * y / 8) / sqrt(8) for y in 0:7]; atol = 1e-13)
    for x in 0:7
        prep = join(["x q[$(k)];" for k in 0:2 if (x >> k) & 1 == 1], " ")
        c = qc_parse(replace(src, "x q[0];" => prep))
        @test isapprox(qc_statevector(c), [cis(2π * x * y / 8) / sqrt(8) for y in 0:7]; atol = 1e-13)
    end
end

@testset "random circuits are unitary; compile and peephole preserve the unitary (seed 11)" begin
    rng = MersenneTwister(11)
    for k in 1:25
        n = rand(rng, 1:4)
        c = qc_parse(qrandprog(rng, n, 30))
        U = qc_unitary(c)
        @test norm(U' * U - I) < 1e-12
        b = qc_compile_basis(c)
        @test updist(qc_unitary(b), U) < 1e-10
        a, _ = qc_peephole(b)
        @test length(a.gates) <= length(b.gates)
        @test updist(qc_unitary(a), U) < 1e-10
    end
    # cancellation actually happens
    a, log = qc_peephole(qc_compile_basis(qc_parse(qprog(2, "h q[0]; h q[0]; t q[1]; tdg q[1]; s q[0]; s q[0]; cz q[0],q[1]; cz q[0],q[1];"))))
    @test length(a.gates) == 1 && a.gates[1].name == "z" && !isempty(log)
end

@testset "compiled QASM: basis, named π/4 multiples, qubit order" begin
    rng = MersenneTwister(3)
    for _ in 1:10
        c = qc_parse(qrandprog(rng, 3, 30))
        r = POST("/api/qc/compile", Dict("qasm" => qc_to_qasm(c), "name" => "t"))
        for key in ("qasm_before", "qasm_after")
            q = r[key]
            @test occursin("qubit order kept", q) && !occursin("metafd-perm", q)
            @test occursin("qreg q[$(c.n)];", q)
            cc = qc_parse(q)
            @test all(g -> g.name in ("h", "x", "z", "s", "sdg", "t", "tdg", "cz", "cx", "rz"), cc.gates)
            for g in cc.gates
                g.name == "rz" || continue
                k = g.params[1] / (π / 4)
                @test abs(k - round(k)) > 1e-9                     # π/4 multiples are emitted as z/s/sdg/t/tdg
            end
            @test updist(qc_unitary(cc), qc_unitary(c)) < 1e-9     # input order kept: same unitary, no permutation
        end
        @test r["equivalence"]["equivalent"]
    end
    b = qc_compile_basis(qc_parse(qprog(1, "rz(pi/4) q[0]; rz(-pi/2) q[0]; rz(pi) q[0]; u1(3*pi/4) q[0]; rz(0.3) q[0];")))
    @test [g.name for g in b.gates] == ["t", "sdg", "z", "s", "t", "rz"]
end

@testset "Clements: random U(N) reconstructed to 1e-12 (N = 2..8)" begin
    rng = MersenneTwister(5)
    for N in 2:8, _ in 1:5
        U = qc_haar(N, rng)
        mz, D = qc_clements(U)
        @test length(mz) == N * (N - 1) ÷ 2
        @test maximum(abs.(qc_clements_reconstruct(mz, D, N) .- U)) < 1e-12
    end
    r = GET("/api/qc/clements"; N = 8, trials = 5)
    @test r["pass"]
end

@testset "permanent: Ryser (Gray code) = Glynn = brute force" begin
    brute(M) = (n = size(M, 1); sum(prod(M[i, p[i]] for i in 1:n) for p in qc_permutations(n)))
    function glynn(M)
        n = size(M, 1); tot = zero(ComplexF64)
        for k in 0:(1 << (n - 1))-1
            δ = [1; [((k >> (j - 1)) & 1) == 1 ? -1 : 1 for j in 1:n-1]]
            tot += prod(δ) * prod(sum(δ[i] * M[i, j] for i in 1:n) for j in 1:n)
        end
        tot / 2^(n - 1)
    end
    rng = MersenneTwister(9)
    for n in 1:7
        M = randn(rng, ComplexF64, n, n)
        @test isapprox(qc_perm(M), brute(M); rtol = 1e-12)
        @test isapprox(qc_perm(M), glynn(M); rtol = 1e-12)
    end
    @test qc_perm(ones(5, 5)) ≈ factorial(5)
end

"(p, F) of the exact Fock-space simulation of the compiled netlist vs the ideal statevector."
function fock_pf(src; cz_kind = "ralph", M = 0)
    after, _ = qc_peephole(qc_compile_basis(qc_parse(src)))
    net = qc_photonic_compile(after; cz_kind, M)
    ψp = qc_logical_out(net, qc_transfer(net))
    p, F = qc_pf(ψp, qc_statevector(after))
    p, F, net, after
end

@testset "linear-optics CZ gadgets in Fock space" begin
    src = qprog(2, "h q[0]; h q[1]; cz q[0],q[1];")
    p, F, net, _ = fock_pf(src; cz_kind = "ralph")
    @test abs(p - 1 / 9) < 1e-12 && abs(F - 1) < 1e-12               # Ralph / Hofmann–Takeuchi, post-selected
    @test net["photons"] == 2
    p, F, net, _ = fock_pf(src; cz_kind = "knill")
    @test abs(p - 2 / 27) < 1e-12 && abs(F - 1) < 1e-12              # Knill, heralded on [1,1]
    @test net["photons"] == 4
    # all four computational inputs see the same CZ phase pattern
    for x in 0:3
        prep = join(["x q[$(k)];" for k in 0:1 if (x >> k) & 1 == 1], " ")
        for kind in ("ralph", "knill")
            p, F, _, _ = fock_pf(qprog(2, prep * " cz q[0],q[1]; h q[0]; h q[1];"); cz_kind = kind)
            @test abs(p - (kind == "ralph" ? 1 / 9 : 2 / 27)) < 1e-12 && abs(F - 1) < 1e-12
        end
    end
    @test norm(QC_KNILL' * QC_KNILL - I) < 1e-14
end

@testset "full photonic simulation of Bell / GHZ equals the statevector, p = p_gate^nCZ" begin
    for (src, ncz) in ((read(joinpath(GUI_ROOT, "static", "qasm", "bell.qasm"), String), 1),
                       (read(joinpath(GUI_ROOT, "static", "qasm", "ghz3.qasm"), String), 2))
        for (kind, pg) in (("ralph", 1 / 9), ("knill", 2 / 27))
            p, F, net, after = fock_pf(src; cz_kind = kind)
            @test qc_czcount(after) == ncz
            @test abs(p - pg^ncz) < 1e-12
            @test abs(F - 1) < 1e-12
            @test isapprox(net["p_success_ideal"], pg^ncz; rtol = 1e-12)
        end
    end
end

@testset "support-preserving rounding on 2π/M grids" begin
    rng = MersenneTwister(13)
    φs = vcat([1e-9, -1e-9, 1e-4, -1e-4, π, -π, π / 8, -π / 8, π / 9], [s * 10.0^rand(rng, -8:0.1:0.5) for s in rand(rng, (-1, 1), 300)])
    for M in (8, 16, 32, 64, 128, 1024), φ in φs
        r, k = qc_round_phase(φ, M)
        st = 2π / M
        @test r != 0 && k != 0                                     # a nonzero phase never rounds to 0
        @test isapprox(r, k * st; atol = 1e-15)
        x = qc_wrapp(φ)
        if abs(x) < st / 2
            @test r == sign(x) * st                                # clamp to ±2π/M, sign kept (not ±2π/8 unless M = 8)
        else
            @test abs(qc_wrapp(r - x)) <= st / 2 + 1e-12           # ordinary nearest-grid rounding
        end
    end
    @test qc_round_phase(0.0, 16) == (0.0, 0)                      # exact zero stays zero
    @test_throws ArgumentError qc_round_phase(0.1, 4)              # grids start at 2π/8
    @test status_of(() -> POST("/api/qc/compile", Dict("qasm" => qprog(1, "h q[0];"), "M" => 4))) == 400
    # in a compiled netlist: a tiny rotation stays a nonzero phase on the M = 8 grid (= ±1 step of 45°)
    after, _ = qc_peephole(qc_compile_basis(qc_parse(qprog(1, "h q[0]; rz(0.01) q[0]; h q[0];"))))
    net = qc_photonic_compile(after; M = 8)
    ph = [(c["phi_exact"], c["phi_k"]) for c in net["components"] if haskey(c, "phi_k") && abs(c["phi_exact"]) > 1e-12]
    @test !isempty(ph) && all(((e, k),) -> k != 0 && sign(k) == sign(e), ph)
    # π/4 circuits are exact on the M = 8 grid (ℤ[ζ8])
    r = POST("/api/qc/compile", Dict("qasm" => read(joinpath(GUI_ROOT, "static", "qasm", "clifford_t2.qasm"), String)))
    g8 = only(filter(x -> x["M"] == 8, r["grid"]))
    @test g8["exact_Z8"] && g8["infidelity"] < 1e-12
end

@testset "netlist metafd-photonic/1 and noise sidecar metafd-photonic-noise/1" begin
    r = POST("/api/qc/compile", Dict("qasm" => read(joinpath(GUI_ROOT, "static", "qasm", "ghz3.qasm"), String), "name" => "ghz3", "M" => 16))
    net = r["netlist"]
    @test net["schema"] == "metafd-photonic/1"
    for k in ("name", "n_qubits", "modes", "cz_kind", "grid", "conventions", "logical", "components", "gadgets", "p_success_ideal", "photons")
        @test haskey(net, k)
    end
    @test [l["qubit"] for l in net["logical"]] == 0:net["n_qubits"]-1
    @test all(l -> length(l["rails"]) == 2, net["logical"])
    @test net["grid"]["M"] == 16
    ngates = length(r["after"])
    for c in net["components"]
        @test haskey(c, "index") && haskey(c, "type") && haskey(c, "modes")
        @test c["type"] in ("source", "mzi", "ps", "bs", "detector")
        @test all(m -> 0 <= m < net["modes"], c["modes"])
        if c["type"] in ("mzi", "ps", "bs")
            @test 0 <= c["gadget_of"] < ngates
        end
        c["type"] == "mzi" && @test haskey(c, "theta") && haskey(c, "phi") && haskey(c, "theta_k") && haskey(c, "phi_k")
        c["type"] == "detector" && @test c["role"] in ("readout", "herald", "dump")
    end
    @test [c["index"] for c in net["components"]] == 0:length(net["components"])-1
    side = r["noise_sidecar"]
    @test side["schema"] == "metafd-photonic-noise/1" && side["name"] == "ghz3"
    @test Set(keys(side["globals"])) == Set(["eta_det", "eta_herald", "mu", "V", "dark", "coupler_db"])
    opt = [string(c["index"]) for c in net["components"] if c["type"] in ("mzi", "ps", "bs")]
    @test Set(keys(side["components"])) == Set(opt)
    @test all(v -> Set(keys(v)) == Set(["loss_db", "sigma_phase", "sigma_refl"]), values(side["components"]))
end

@testset "MINSPM hand-off writes exactly the four agreed files" begin
    old = get(ENV, "MS_MINSPM_DIR", nothing)
    dir = mktempdir(); ENV["MS_MINSPM_DIR"] = dir
    try
        r = POST("/api/qc/minspm/send", Dict("qasm" => read(joinpath(GUI_ROOT, "static", "qasm", "bell.qasm"), String), "name" => "bell"))
        @test r["dir"] == joinpath(dir, "in")
        @test sort(readdir(joinpath(dir, "in"))) == sort(["bell.before.qasm", "bell.after.qasm", "bell.photonic.json", "bell.noise.json"])
        @test qc_parse(read(joinpath(dir, "in", "bell.after.qasm"), String)).n == 2
        @test JSON.parsefile(joinpath(dir, "in", "bell.photonic.json"))["schema"] == "metafd-photonic/1"
        @test JSON.parsefile(joinpath(dir, "in", "bell.noise.json"))["schema"] == "metafd-photonic-noise/1"
        r = POST("/api/qc/minspm/send", Dict("qasm" => qprog(1, "h q[0];"), "name" => "../../evil"))
        @test !isfile(joinpath(dir, "evil.before.qasm")) && all(f -> !occursin("/", f), readdir(joinpath(dir, "in")))
        write(joinpath(dir, "out", "bell.result.json"), "{\"fidelity\": 0.99}")
        res = GET("/api/qc/minspm/results"; name = "bell")
        @test length(res["results"]) == 1 && res["results"][1]["data"]["fidelity"] == 0.99
    finally
        old === nothing ? delete!(ENV, "MS_MINSPM_DIR") : (ENV["MS_MINSPM_DIR"] = old)
    end
end

@testset "garbage QASM is a 4xx, never a 500" begin
    rng = MersenneTwister(17)
    junk = ["", "garbage", "OPENQASM 2.0; qreg q[2]; h q[0", "qreg q[-1];", "qreg q[2]; rx(pi pi) q[0];", "qreg q[2]; rx(1e999) q[0];",
            "qreg q[2]; gate g a { g a; } g q[0];", "qreg q[2]; u3(1,2) q[0];", "qreg q[2]; measure q[0] -> ;", "}}}{{{",
            String(rand(rng, UInt8.(32:126), 200)), String(rand(rng, UInt8.(32:126), 500))]
    for src in junk, route in ("/api/qc/compile", "/api/qc/simulate", "/api/qc/minspm/send")
        st = status_of(() -> POST(route, Dict("qasm" => src)))
        @test 400 <= st < 500 || (st == 200 && route != "/api/qc/minspm/send")
    end
    @test status_of(() -> POST("/api/qc/compile", Dict("qasm" => qprog(1, "h q[0];"), "cz_kind" => "magic"))) == 400
    @test status_of(() -> POST("/api/qc/simulate", Dict("qasm" => qprog(5, "h q[0]; cx q[0],q[1]; cx q[1],q[2]; cx q[2],q[3]; cx q[3],q[4];")))) == 400  # beyond the Fock limit
end

if tier_on(:full)
    @testset "noise Monte Carlo: ideal budget reproduces F = 1, noisy budget lowers it" begin
        src = read(joinpath(GUI_ROOT, "static", "qasm", "bell.qasm"), String)
        z = Dict("loss_db_mzi" => 0, "loss_db_ps" => 0, "loss_db_bs" => 0, "wg_db_per_cm" => 0, "coupler_db" => 0, "sigma_phase" => 0, "sigma_refl" => 0,
                 "eta_det" => 1, "eta_herald" => 1, "mu" => 0, "V" => 1, "dark" => 0, "n_traj" => 20)
        r = POST("/api/qc/simulate", Dict("qasm" => src, "budget" => z))
        @test isapprox(r["noise"]["fidelity_mean"], 1; atol = 1e-9)
        r2 = POST("/api/qc/simulate", Dict("qasm" => src, "budget" => merge(z, Dict("sigma_phase" => 0.1, "n_traj" => 200))))
        @test r2["noise"]["fidelity_mean"] < 1 - 1e-4
    end
end

# ---------------------------------------------------------------- post-selected gadgets that do not compose (MINSPM bridge Q5)
@testset "post-selected CZ return paths: detection, warning, auto = heralded Knill there" begin
    grover = read(joinpath(GUI_ROOT, "static", "qasm", "grover2.qasm"), String)
    # Ralph only: each gadget is exact, the whole netlist is not (leakage and return); exact values 16/25 and 25/81
    p, F, net, after = fock_pf(grover; cz_kind = "ralph")
    @test qc_return_paths(after) == [length(g.qubits) == 2 && k == findfirst(x -> length(x.qubits) == 2, after.gates) for (k, g) in enumerate(after.gates)]
    @test !net["postselection_composes"] && length(net["warnings"]) == 1 && occursin("0.31", net["warnings"][1])
    @test isapprox(F, 16 / 25; atol = 1e-12) && isapprox(p, 25 / 81; atol = 1e-12)
    # auto: the first CZ (reconnected by the second) becomes Knill, the last stays Ralph: exact again
    p, F, net, _ = fock_pf(grover; cz_kind = "auto")
    @test [g["kind"] for g in net["gadgets"] if length(g["qubits"]) == 2] == ["knill", "ralph"]
    @test isempty(net["warnings"]) && net["postselection_composes"]
    @test abs(F - 1) < 1e-12 && abs(p - 2 / 27 * 1 / 9) < 1e-12
    # the compile route defaults to auto and reports the warning for ralph-only
    r = POST("/api/qc/compile", Dict("qasm" => grover))
    @test r["cz_kind"] == "auto" && r["gadget_kinds"] == Dict("knill" => 1, "ralph" => 1) && isempty(r["netlist_warnings"])
    r = POST("/api/qc/compile", Dict("qasm" => grover, "cz_kind" => "ralph"))
    @test !r["postselection_composes"] && !isempty(r["netlist_warnings"])
    @test status_of(() -> POST("/api/qc/compile", Dict("qasm" => grover, "cz_kind" => "post"))) == 400
    # circuits with no return path keep all-Ralph gadgets under auto (MINSPM: whole-netlist F = 1 for bell, ghz3, clifford_t2)
    for f in ("bell", "ghz3", "clifford_t2", "deutsch_jozsa")
        p, F, net, after = fock_pf(read(joinpath(GUI_ROOT, "static", "qasm", "$(f).qasm"), String); cz_kind = "auto")
        @test all(g -> length(g["qubits"]) == 1 || g["kind"] == "ralph", net["gadgets"])
        @test abs(F - 1) < 1e-12 && abs(p - (1 / 9)^qc_czcount(after)) < 1e-12
    end
    # every example: auto gives the exact state with p = Π p_gadget
    for f in ("qft3", "custom_gate")
        p, F, net, _ = fock_pf(read(joinpath(GUI_ROOT, "static", "qasm", "$(f).qasm"), String); cz_kind = "auto")
        @test abs(F - 1) < 1e-10 && isapprox(p, net["p_success_ideal"]; rtol = 1e-9)
    end
end

@testset "MINSPM synthetic H⊗H·CZ·CZ·H⊗H: our whole-netlist Fock simulation reproduces F ≈ 0.308, p ≈ 0.160" begin
    src = qprog(2, "h q[0]; h q[1]; cz q[0],q[1]; cz q[0],q[1]; h q[0]; h q[1];")
    b = qc_compile_basis(qc_parse(src))                       # no peephole (it would cancel CZ·CZ)
    net = qc_photonic_compile(b; cz_kind = "ralph")
    p, F = qc_pf(qc_logical_out(net, qc_transfer(net)), qc_statevector(b))
    @test isapprox(F, 4 / 13; atol = 1e-12)                    # MINSPM BRIDGE.md: 0.308
    @test isapprox(p, 13 / 81; atol = 1e-12)                   # MINSPM: 0.160 (instead of 1/81)
    @test !net["postselection_composes"]
    net = qc_photonic_compile(b; cz_kind = "auto")
    p, F = qc_pf(qc_logical_out(net, qc_transfer(net)), qc_statevector(b))
    @test abs(F - 1) < 1e-12 && abs(p - 2 / 243) < 1e-12
end

@testset "hand-off conventions are explicit (MINSPM questions 1–12)" begin
    net = qc_photonic_compile(qc_peephole(qc_compile_basis(qc_parse(read(joinpath(GUI_ROOT, "static", "qasm", "grover2.qasm"), String))))[1]; cz_kind = "auto", name = "g")
    for k in ("order", "gadget_qubits", "ralph", "knill", "herald", "return_path", "metafd_perm", "detectors")
        @test haskey(net["conventions"], k)
    end
    @test all(c -> c["order"] == c["index"], net["components"])
    @test all(c -> c["kind"] == "threshold", filter(c -> c["type"] == "detector", net["components"]))
    kn = only(filter(g -> g["kind"] == "knill", net["gadgets"]))
    @test Set(keys(kn["herald"])) == Set(["modes", "pattern"]) && kn["herald"]["pattern"] == [1, 1]
    @test count(c -> c["type"] == "source" && get(c, "role", "") == "ancilla" && c["gadget_of"] == kn["gate_index"], net["components"]) == 2
    @test count(c -> c["type"] == "detector" && c["role"] == "herald", net["components"]) == 2
    side = qc_noise_sidecar(net, copy(QC_NOISE_DEFAULTS))
    @test Set(keys(side["model"])) ⊇ Set(["loss_db", "sigma_phase", "sigma_refl", "coupler_db", "eta_det", "eta_herald", "mu", "V", "dark", "detectors"])
    @test occursin("2 facets", side["model"]["coupler_db"]) && occursin("INDEPENDENT", side["model"]["sigma_refl"])
    # cx gadgets list [control, target]
    c = qc_parse(qprog(3, "cx q[2],q[0];"))
    net = qc_photonic_compile(qc_compile_basis(c))
    @test only(filter(g -> g["gate"] == "cx", net["gadgets"]))["qubits"] == [2, 0]
end

@testset "MINSPM results (fixtures = their bell, grover2_ralph, bell_knill output) parse into the keys the MINSPM tab shows" begin
    old = get(ENV, "MS_MINSPM_DIR", nothing)
    dir = mktempdir(); ENV["MS_MINSPM_DIR"] = dir
    try
        mkpath(joinpath(dir, "out"))
        for f in readdir(joinpath(TEST_ROOT, "fixtures", "minspm", "out")); cp(joinpath(TEST_ROOT, "fixtures", "minspm", "out", f), joinpath(dir, "out", f)); end
        res = GET("/api/qc/minspm/results")
        all_res = Dict(r["file"] => r["data"] for r in res["results"])
        @test length(all_res) == 12
        byk = Dict(replace(f, r"^bell\." => "") => d for (f, d) in all_res if startswith(f, "bell."))
        @test Set(keys(byk)) == Set(["equiv.json", "gadgets.json", "noise_result.json", "resources.json"])
        e = byk["equiv.json"]; g = byk["gadgets.json"]; n = byk["noise_result.json"]; r = byk["resources.json"]
        for k in ("equivalent", "arith", "exact", "global_phase_over_pi", "gates_before", "gates_after", "T_count", "cz_count", "depth", "netlist_logical_same_as_after"); @test haskey(e, k); end
        for k in ("all_ok", "all_exact_ok", "gadgets", "whole_netlist"); @test haskey(g, k); end
        for k in ("gadget", "gate", "qubits", "kind", "p_found", "p_expected_exact", "max_dev", "ok", "exact_ok"); @test all(x -> haskey(x, k), g["gadgets"]); end
        for k in ("state_fidelity", "p_success_postselected", "p_success_expected", "gadget_composed_fidelity", "tv_distance"); @test haskey(g["whole_netlist"], k); end
        for k in ("fidelity_mean", "fidelity_ci", "p_success", "p_success_circuit_only", "p_success_global_factor", "fidelity_mean_no_multipair", "budget_one_factor_at_a_time", "model_notes", "n_traj"); @test haskey(n, k); end
        for k in ("qubits", "modes", "photons", "sources", "mzi", "phase_shifters", "beam_splitters", "detectors", "detectors_by_role", "cz_gadgets_by_scheme", "insertion_loss_db_total", "coupler_db", "p_success_ideal", "p_success_with_noise_model"); @test haskey(r, k); end
        # their numbers agree with ours: p = 1/9 for the Ralph gadget, whole-netlist F = 1
        @test isapprox(only(filter(x -> x["kind"] == "ralph", g["gadgets"]))["p_found"], 1 / 9; atol = 1e-12)
        @test e["equivalent"] && g["whole_netlist"]["state_fidelity"] ≈ 1
        # newer keys (QUEST a0eec8e): whole-netlist noisy F in the MetaFD convention, per-gadget validity, exact rationals
        @test n["per_gadget_model_valid"] === true && g["whole_netlist"]["postselection_composes"] === true
        @test isapprox(n["whole_netlist_metafd_convention"]["fidelity_mean"], 0.937; atol = 0.005)
        # grover2_ralph: post-selection does not compose; true acceptance 25/81 with F = 16/25 (not the per-gadget 1/81)
        gr = all_res["grover2_ralph.gadgets.json"]["whole_netlist"]; nr = all_res["grover2_ralph.noise_result.json"]
        @test gr["postselection_composes"] === false && gr["agrees_with_netlist_flag"] === true
        @test gr["exact"]["p"] == "25/81" && gr["exact"]["fidelity"] == "16/25"
        @test isapprox(gr["p_success_postselected"], 25 / 81; atol = 1e-12) && isapprox(gr["state_fidelity"], 16 / 25; atol = 1e-12)
        @test nr["per_gadget_model_valid"] === false && occursin("NOT meaningful", nr["warning"])
        @test isapprox(nr["whole_netlist_metafd_convention"]["fidelity_mean"], 0.627; atol = 0.01)
        # ours agrees: compile grover2 with cz_kind = ralph flags it, and the Fock sim gives the same p and F
        c = qc_compile_basis(qc_parse(read(joinpath(GUI_ROOT, "static", "qasm", "grover2.qasm"), String)))
        @test qc_photonic_compile(c; cz_kind = "ralph")["postselection_composes"] === false
        # bell_knill: float-only gadget check -> all_exact_ok is null and must be tolerated
        bk = all_res["bell_knill.gadgets.json"]
        @test bk["all_exact_ok"] === nothing && bk["all_ok"] === true && bk["whole_netlist"]["exact"] === nothing
        @test isapprox(only(filter(x -> x["kind"] == "knill", bk["gadgets"]))["p_found"], 2 / 27; atol = 1e-9)
        @test isapprox(all_res["bell_knill.noise_result.json"]["whole_netlist_metafd_convention"]["fidelity_mean"], 0.878; atol = 0.005)
    finally
        old === nothing ? delete!(ENV, "MS_MINSPM_DIR") : (ENV["MS_MINSPM_DIR"] = old)
    end
end

@testset "grid rounds logical (DAC) phases only; Knill-mesh phases stay exact unless round_gadgets" begin
    src = read(joinpath(GUI_ROOT, "static", "qasm", "qaoa2.qasm"), String)     # QAOA-2, all angles on the 2π/8 grid
    sim(M, rg) = POST("/api/qc/simulate", Dict("qasm" => src, "M" => M, "round_gadgets" => rg, "budget" => Dict("n_traj" => 20)))
    comp(M, rg) = POST("/api/qc/compile", Dict("qasm" => src, "M" => M, "round_gadgets" => rg))
    isknill(c) = get(c, "gate", "") == "cz:knill-mesh"
    # default (round_gadgets = false) at M = 8: heralded CZ intact, whole-netlist F = 1, post-selection composes
    r = comp(8, false); net = r["netlist"]
    @test r["round_gadgets"] === false && r["gadget_kinds"] == Dict("knill" => 1, "ralph" => 1)
    @test r["postselection_composes"] && isempty(r["netlist_warnings"])
    @test net["grid"]["round_gadgets"] === false && occursin("logical", net["grid"]["applies_to"]) && haskey(net["grid"], "marker")
    @test occursin("never rounded to 0", net["grid"]["rule"])
    kn = filter(isknill, net["components"]); lg = filter(c -> c["type"] in ("mzi", "ps") && !isknill(c), net["components"])
    @test length(kn) >= 6 && !isempty(lg)
    @test all(c -> !haskey(c, "rounded") && !haskey(c, "theta_k") && !haskey(c, "phi_k") && !haskey(c, "M"), kn)
    # the logical phases are on the grid (support preserving: a nonzero exact phase never has k = 0)
    for c in lg, k in ("theta", "phi")
        haskey(c, k) || continue
        @test c["rounded"] === true && c["M"] == 8 && haskey(c, k * "_exact")
        @test isapprox(c[k], c[k*"_k"] * 2π / 8; atol = 1e-12)
        abs(qc_wrapp(c[k*"_exact"])) > 1e-12 && @test c[k*"_k"] != 0
    end
    s = sim(8, false)
    @test isapprox(s["fidelity"], 1; atol = 1e-9) && isapprox(s["p_ratio"], 1; atol = 1e-9) && s["round_gadgets"] === false
    # round_gadgets = true: the old behaviour (mesh rounded, heralded CZ broken, the warning fires)
    r = comp(8, true); net = r["netlist"]
    @test r["round_gadgets"] === true && net["grid"]["round_gadgets"] === true
    @test all(c -> c["rounded"] === true && c["M"] == 8, filter(isknill, net["components"]))
    @test any(w -> occursin("Knill mesh phases", w), r["netlist_warnings"])
    s = sim(8, true)
    @test s["fidelity"] < 0.9 && abs(s["p_ratio"] - 1) > 1e-3
    @test any(w -> occursin("Knill mesh phases", w), s["netlist_warnings"])
    # library default and explicit option
    n0 = qc_photonic_compile(qc_compile_basis(qc_parse(src)); M = 8)
    @test !any(c -> isknill(c) && haskey(c, "rounded"), n0["components"])
    # M = 0: nothing rounded, no grid block
    r = comp(0, false)
    @test r["netlist"]["grid"] === nothing && !any(c -> haskey(c, "rounded"), r["netlist"]["components"])
    # bad values -> 400
    @test status_of(() -> POST("/api/qc/compile", Dict("qasm" => src, "round_gadgets" => "yes"))) == 400
    @test status_of(() -> POST("/api/qc/simulate", Dict("qasm" => src, "round_gadgets" => 1))) == 400
end
