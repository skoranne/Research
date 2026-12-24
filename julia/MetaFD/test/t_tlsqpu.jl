# Erbium-ion processor (src/tlsqpu.jl) and its cavity (src/nanobeam.jl). References: closed limits, Monte Carlo of emission times, a metal box with known mode, the measured Purcell factor.
for f in ("pgocs", "ocs_cad", "pgcode", "tlsqpu", "fdtd3d", "nanobeam"); addon(f * ".jl"); end
using Random
import KernelAbstractions
const TQ = Main.TLSQPU

@testset "tlsqpu: cavity" begin
    em = TQ.emitter(); c = TQ.cavity(em; Q_rad = Inf, V = 0.55, Q_fab = 1e5, kappa_ratio = 0.0); @test c.P ≈ 177 rtol = 0.01              # the measurement that fixed the efficiency
    @test c.ideal_purcell ≈ Main.purcell(1.532, 2.211, 1e5, 0.55); @test 4c.g^2 / c.kappa ≈ c.P * c.gamma0
    c = TQ.cavity(em; Q_rad = 2e5, V = 0.5, Q_fab = 2e5, kappa_ratio = 3.0); @test c.Q ≈ 2.5e4 && c.escape ≈ 0.75 && c.beta ≈ c.P / (1 + c.P); @test c.kappa ≈ 2π * 299792458 / 1.532e-6 / 2.5e4
    @test all(!isempty(v.source) for v in values(em)) && em["memory_coherence"].assumed && !em["lifetime"].assumed
    # 3D FDTD of a metal box filled with eps = 4: wavelength, and mode volume by both routes, are known exactly
    box(x, y, z) = abs(x) < 0.5 && abs(y) < 0.275 && abs(z) < 0.4 ? 4.0 : Inf
    r = Main.cavity_mode(KernelAbstractions.CPU(), Float64, box, (0.5, 0.275, 0.4), 0.05; f0 = 0.39, bw = 0.05, periods = 5, settle = 3, metal = true, scheme = :yee2)
    @test r.lambda ≈ 4 / sqrt(1 + 1 / 0.64) rtol = 2e-3; @test r.V ≈ 0.11 rtol = 1e-3; @test r.V_ldos ≈ 0.11 rtol = 1e-3; @test r.V0 ≈ 0.11 rtol = 1e-3; @test abs(1 / r.Q) < 1e-9
    e, L = Main.nanobeam(; a = 0.5, w = 0.8, t = 0.3, f0 = 0.2, f1 = 0.1, ntaper = 5, nmirror = 3, nright = 1); @test L == 4.0
    fr(j) = count(e(x, y, 0.0) == 1.0 for x in ((j - 1) .+ (0.0025:0.005:0.9975)) .* 0.5, y in -0.3975:0.005:0.3975) / 200 / 160
    @test fr(1) ≈ 0.2 atol = 2e-3; @test fr(3) ≈ 0.175 atol = 2e-3; @test fr(6) ≈ 0.1 atol = 2e-3; @test fr(7) == 0; @test e(-3.25, 0.0, 0.0) == 1.0 && e(0.0, 0.0, 0.0) > 4 && e(0.0, 0.0, 0.2) == 1.0
end

@testset "tlsqpu: link" begin
    @test all(TQ.visibility(1e5, 0.0, 0.0, Inf) .≈ (1.0, 1.0)); V, k = TQ.visibility(1e5, 2e4, 0.0, 1e-3); @test V ≈ 1 / 1.4 rtol = 1e-6
    for a in ((7e4, 6e3, 2e4, 1e-5), (7e4, 1e3, 1e5, 3e-6)); v, k = TQ.visibility(a...); w, q = TQ.visibility_mc(a...; shots = 400_000); @test v ≈ w atol = 6e-3; @test k ≈ q atol = 4e-3; end
    em = TQ.emitter(); c = TQ.cavity(em; Q_rad = 1e6, V = 0.45); l(x; kw...) = TQ.link(em, c, x; window = 1e-6, dark = 0.0, kw...)
    @test l(10.0).p ≈ l(0.0).p / 100; @test l(10.0).fidelity ≈ l(0.0).fidelity                                 # loss costs rate, not fidelity
    @test l(3.0).eta ≈ 0.99 * c.beta * c.escape * (1 - exp(-4)) * 10^-0.4 * 0.9; @test l(3.0).fidelity ≈ (1 + l(3.0).visibility) / 2; @test l(3.0; dark = 100.0).fidelity < l(3.0).fidelity
    d = TQ.device_noise(em, l(3.0); links = 3); @test d.t_layer ≈ l(3.0).time * 11 / 6; @test d.noise.pi ≈ (1 - exp(-d.t_layer / 1.3)) / 2; @test d.noise.p2 ≈ 1 - l(3.0).fidelity + 2 * 2e-4 + 2 * 1e-3
end

@testset "tlsqpu: design flow" begin
    code = Main.PGCode.pg_code(4); C = Main.PGCode.memory_circuit(code, 1); T = Main.PGCode.fault_table(C); m = TQ.NoiseModel(C, T); n = Main.PGCode.Noise(1e-3, 2e-4, 3e-4, 4e-4, 1e-4)
    @test m(n) ≈ sum(Main.PGCode.failure_pairs(Main.PGCode.mechanisms(C, T, n, b)) for b in (:x, :z)) rtol = 0.05
    J(x) = Main.OCSCAD.json_parse(Main.OCSCAD.json_string(x)); good = Dict{String,Any}("spectral_diffusion" => 3e3, "memory_coherence" => 60.0, "emission_efficiency" => 0.2, "homogeneous_linewidth" => 50.0, "readout_error" => 2e-4, "local_gate_error" => 1e-4)
    a = J(TQ.tls_design(Dict{String,Any}("rounds" => 1, "shots" => 1000))); b = J(TQ.tls_design(Dict{String,Any}("rounds" => 1, "shots" => 100_000, "emitter" => good, "target_logical_error" => 0.01, "detector" => Dict{String,Any}("dark_per_s" => 1.0))))
    @test startswith(a["verdict"], "fails") && startswith(b["verdict"], "meets the target; the code beats"); @test a["code"]["qubits"] == 32 && a["code"]["circuit_distance"] == 4
    @test b["switch"]["settings_verified"] && b["switch"]["settings_per_round"] == 20 && b["switch"]["beam_splitters"] == 10; @test b["emitter"]["memory_coherence"]["assumed"] && b["emitter"]["spectral_diffusion"]["assumed"]
    @test b["logical"]["error_per_round"] < b["logical"]["bare_memories_same_time"]; @test b["logical"]["low"] <= b["logical"]["error_per_round"] <= b["logical"]["high"]
    em = TQ.emitter(); for (k, v) in good; em[k] = TQ.Value(v, "", "test", true); end; f(; kw...) = TQ.best_link(em, 7.0, m; Q_rad = 1e6, V = 0.45, dark = 1.0, chip_loss_dB = 0.0, kw...); o = f()
    for (r, w) in ((0.93, 1.0), (1.08, 1.0), (1.0, 0.93), (1.0, 1.08)); c = TQ.cavity(em; Q_rad = 1e6, V = 0.45, kappa_ratio = r * o.cavity.escape / (1 - o.cavity.escape)); l = TQ.link(em, c, 7.0; window = w * o.link.window, dark = 1.0, chip_loss_dB = 0.0); @test m(TQ.device_noise(em, l).noise) >= o.score; end
    tgt = o.score / 1.5; v = TQ.required(em, 7.0, m, tgt; key = "memory_coherence", better = 1, Q_rad = 1e6, V = 0.45, dark = 1.0, chip_loss_dB = 0.0); @test v === missing || v > 60
    v = TQ.required(em, 7.0, m, 2o.score; key = "memory_coherence", better = 1, Q_rad = 1e6, V = 0.45, dark = 1.0, chip_loss_dB = 0.0); @test v == 60.0; @test TQ.required(TQ.emitter(), 5.0, m, 1e-3; key = "emission_efficiency", better = 1, Q_rad = 1e6, V = 0.45) === missing
    @test TQ.holes([[0, 6e4], [2, 1.8e5]], 1e5) == 1 && TQ.holes([[0, 6e4], [2, 1.8e5]], 1e4) == 0 && TQ.holes(Any[], 1e5) === nothing
    B = Main.PGOCS.Budget(il_fiber = 1.0, il_mzi = 0.1, il_x_hub = 0.0, il_x_long = 0.0, alpha_dev = 0.0, alpha_long = 0.0); x = TQ.crossbar(C, B); @test x.ok && x.loss ≈ 2 + 0.1 * 41 && x.cells == 640                             # ten pairs: ancilla in row 33 - k, column 2k - 1, and a path of row + column - 1 cells
    p = TQ.network(C, Main.PGOCS.Fabric(3; g = 3), B); @test p.ok && p.loss ≈ 2 + 0.1 * 12 && length(p.layers) == 20; @test TQ.switches(C, B)[1].loss <= min(x.loss, p.loss); @test sort(reduce(vcat, p.layers[1:10])) == sort([(o.a, o.b) for o in C.ops if o.kind === :C][1:60])
    @test_throws ArgumentError TQ.tls_design(Dict{String,Any}("codee" => 1)); @test_throws ArgumentError TQ.tls_design(Dict{String,Any}("emitter" => Dict{String,Any}("x" => 1)))
end
