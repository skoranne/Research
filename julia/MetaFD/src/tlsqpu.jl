# TLSQPU: two-level systems (erbium ions in lithium niobate cavities) linked by photons through the projective-plane optical switch, with the error-correcting code of PGCode. JSON in, JSON out.
# Add-on file: include pgocs.jl, ocs_cad.jl, pgcode.jl (nanobeam.jl for new cavity runs), then this file;  using .TLSQPU
#
# Machine. One ion per cavity, one cavity per qubit. The electron spin (optical, 1.53 um) is the link qubit, the nuclear spin the memory. A CNOT between two nodes: both ions emit, the switch brings the two photons to one
# beam splitter, two clicks (one in each of two rounds, with a spin flip in between) leave the electrons in a Bell pair, which one local gate and one electron readout per node turn into a CNOT of the memories.
# Loss lowers the rate of links, not their fidelity; it hurts through the time that the memories have to wait.
module TLSQPU
using LinearAlgebra, Printf, Random
using ..PGOCS, ..PGCode
using ..OCSCAD: obj
import ..PGCode: best_schedule, memory_circuit, fault_table, failure_pairs, mechanisms, Noise, TableDecoder, sample_memory, wilson
export Value, emitter, cavity, visibility, visibility_mc, link, device_noise, NoiseModel, best_link, network, required, tls_design, default_tls_spec

# ------------------------------------------------------------------ numbers and where they come from
"A number with its unit, its source, and whether it is an assumption (no source found, or taken from another crystal or experiment)."
struct Value
    v::Float64; unit::String; source::String; assumed::Bool
end
const YANG = "Yang et al. 2023, arXiv:2211.12449"
const WANG = "arXiv:2206.12645"
const OUR = "arXiv:2304.14685"
"Erbium in thin-film lithium niobate: the numbers of the prototype, each with its source."
emitter() = Dict{String,Value}(
    "wavelength" => Value(1.532, "um", "$YANG", false),
    "index" => Value(2.211, "", "ordinary index of LiNbO3 at 1.53 um", false),
    "lifetime" => Value(2.5e-3, "s", "$YANG: decay in the waveguide", false),
    "emission_efficiency" => Value(0.0385, "", "fitted: the Purcell factor of 177 measured by $YANG over the ideal 3/(4 pi^2) (lambda/n)^3 Q/V for its Q = 1e5, V = 0.55 um^3; contains the branching ratio (0.22, $OUR), position and direction of the dipole", false),
    "homogeneous_linewidth" => Value(1.8e3, "Hz", "$WANG: optical coherence 180 us at 20 mK and about 0.5 T, ensemble", false),
    "spectral_diffusion" => Value(122e3, "Hz", "$OUR: hole width at 1 T, taken as the FWHM of the slow frequency wandering of one ion; single ions at zero field show 20 to 40 MHz ($YANG)", true),
    "memory_coherence" => Value(1.3, "s", "hyperfine states of 167Er in Y2SiO5 at 7 T (Rancic et al. 2018, from memory, not looked up); nothing found for LiNbO3, where the Nb and Li nuclear spins make it shorter", true),
    "local_gate_error" => Value(2e-4, "", "electron-nuclear gate; no source for this crystal", true),
    "readout_error" => Value(1e-3, "", "electron readout by cycling through the cavity; no source for this crystal", true),
    "reset_time" => Value(10e-6, "s", "spin preparation before each try; no source for this crystal", true),
    "pulse_fidelity" => Value(0.99, "", "optical excitation probability; no source for this crystal", true))
const FAB_Q = Value(1.58e5, "", "$YANG: intrinsic quality factor of a fabricated cavity", false)

# ------------------------------------------------------------------ cavity
"""cavity(em; Q_rad, V, Q_fab, kappa_ratio) -> NamedTuple: V in um^3 at em's wavelength, kappa_ratio = loss into the guide over all other loss. Purcell factor P (enhancement of the total decay),
rates in rad/s, g from the cavity-assisted decay 4 g^2/kappa, cooperativity C = 4 g^2/(kappa gamma0), beta = share of the light that enters the cavity line, escape = share that then enters the guide."""
function cavity(em; Q_rad, V, Q_fab = FAB_Q.v, kappa_ratio = 1.0)
    lam, n = em["wavelength"].v, em["index"].v; Qi = 1 / (1 / Q_rad + 1 / Q_fab); Q = Qi / (1 + kappa_ratio); ideal = 3 / (4π^2) * (lam / n)^3 * Q / V
    g0 = 1 / em["lifetime"].v; P = em["emission_efficiency"].v * ideal; kap = 2π * 299_792_458.0 / (lam * 1e-6) / Q
    (Q = Q, Q_int = Qi, V = V, ideal_purcell = ideal, P = P, gamma0 = g0, gamma = g0 * (1 + P), kappa = kap, g = sqrt(P * g0 * kap) / 2, C = P, beta = P / (1 + P), escape = kappa_ratio / (1 + kappa_ratio))
end

# ------------------------------------------------------------------ link
"""visibility(gamma, dephasing, fwhm, W) -> (V, kept): interference visibility of photons from two ions with decay rate gamma (1/s), pure dephasing rate `dephasing` each (1/s), slow Gaussian frequency
wandering of width fwhm (Hz) each, when clicks more than W apart are thrown away. V = Int_0^W gamma exp(-(gamma + 2 dephasing) t - sigma^2 t^2/2) dt/kept, sigma = the spread of the frequency difference."""
function visibility(gamma, dephasing, fwhm, W)
    sg = 2π * fwhm / 2.3548200450309493 * sqrt(2); kept = -expm1(-gamma * W); a = gamma + 2dephasing; T = min(W, 40 / a, sg > 0 ? 9 / sg : Inf); N = 100; s = 0.0; u0 = exp(-a * T)
    for i in 0:N; t = -log(max(u0, 1 - (1 - u0) * i / N)) / a; s += (i == 0 || i == N ? 1 : isodd(i) ? 4 : 2) * exp(-(sg * t)^2 / 2); end       # Simpson in exp(-a t): exact without the Gaussian
    gamma / a * s * (1 - u0) / 3N / kept, kept
end
"The same by drawing emission times and detunings."
function visibility_mc(gamma, dephasing, fwhm, W; shots = 200_000, rng = Xoshiro(1))
    s = 0.0; k = 0; sd = 2π * fwhm / 2.3548200450309493
    for _ in 1:shots
        t = randexp(rng) / gamma - randexp(rng) / gamma; abs(t) > W && continue
        k += 1; s += cos((randn(rng) - randn(rng)) * sd * t) * exp(-2dephasing * abs(t))
    end
    s / k, k / shots
end
"""link(em, cav, loss_dB; window, detector, dark, chip_loss_dB) -> NamedTuple: heralded Bell pair between two nodes; one try is two rounds of excitation, each as long as four lifetimes, and a reset. A pair needs one click in each
round, success eta^2/2 for a click probability eta per photon. The interference visibility V gives a Bell fidelity (1 + V)/2; dark clicks add white noise."""
function link(em, cav, loss_dB; window, detector = 0.9, dark = 10.0, chip_loss_dB = 1.0)
    tw = 4 / cav.gamma; eta = em["pulse_fidelity"].v * cav.beta * cav.escape * -expm1(-4.0) * 10^(-(loss_dB + chip_loss_dB) / 10) * detector
    V, kept = visibility(cav.gamma, π * em["homogeneous_linewidth"].v, em["spectral_diffusion"].v, window); p = eta^2 / 2 * kept; ttry = 2tw + em["reset_time"].v
    pd = 2dark * tw; fd = min(1.0, 2pd / (eta + 2pd)); F = (1 - fd) * (1 + V) / 2 + fd / 4
    (eta = eta, visibility = V, kept = kept, p = p, t_try = ttry, rate = p / ttry, time = ttry / p, fidelity = F, window = window)
end

# ------------------------------------------------------------------ noise of the circuit
"Rates for PGCode.Noise: a CNOT layer lasts until the slowest of its `links` pairs has arrived (mean of the maximum of geometric waits: harmonic number); memories lose phase meanwhile."
function device_noise(em, lk; links = 10)
    e, r = em["local_gate_error"].v, em["readout_error"].v; t = lk.time * sum(1 / j for j in 1:links)
    (noise = Noise(p2 = min(1.0, (1 - lk.fidelity) + 2e + 2r), p1 = e, pp = r, pm = r, pi = -expm1(-t / em["memory_coherence"].v) / 2), t_layer = t)
end
"Second-order logical error per round as a quadratic form in the rates, from the fault table of one round."
struct NoiseModel
    A::Matrix{Float64}                                              # f = x' A x, x = (p2, p1, pp, pm, pi)
end
const FIELDS = (:p2, :p1, :pp, :pm, :pi)
function NoiseModel(circ, T)
    f(x) = (n = Noise(x...); failure_pairs(mechanisms(circ, T, n, :x)) + failure_pairs(mechanisms(circ, T, n, :z))); e(i) = ntuple(j -> j == i ? 1e-6 : 0.0, 5)
    d = [f(e(i)) / 1e-12 for i in 1:5]; NoiseModel([i == j ? d[i] : (f(e(i) .+ e(j)) / 1e-12 - d[i] - d[j]) / 2 for i in 1:5, j in 1:5])
end
(m::NoiseModel)(n::Noise) = (x = [getfield(n, k) for k in FIELDS]; dot(x, m.A, x))

"""best_link(em, loss_dB, model; Q_rad, V, ...) -> NamedTuple: guide coupling and time window with the least logical error of the second-order model (search over logarithmic grids, then refined)."""
function best_link(em, loss_dB, model; Q_rad, V, Q_fab = FAB_Q.v, links = 10, kw...)
    function f(x); c = cavity(em; Q_rad, V, Q_fab, kappa_ratio = exp(x[1])); l = link(em, c, loss_dB; window = exp(x[2]) / c.gamma, kw...); d = device_noise(em, l; links); n = d.noise; w = d.t_layer / em["memory_coherence"].v / 2; (model(Noise(n.p2, n.p1, n.pp, n.pm, w)), c, l, d); end      # waiting error not capped at 1/2: hopeless designs keep an order
    best = (Inf, [0.0, 0.0])
    for a in range(log(0.05), log(50), 10), b in range(log(1e-6), log(8), 24); v = f([a, b])[1]; v < best[1] && (best = (v, [a, b])); end
    s = 0.2; while s > 1e-3; moved = false
        for d in ([s, 0.0], [-s, 0.0], [0.0, s], [0.0, -s]); x = best[2] + d; x[2] > log(8) && continue; v = f(x)[1]; v < best[1] && (best = (v, x); moved = true); end
        moved || (s /= 2)
    end
    v, c, l, d = f(best[2]); (score = v, cavity = c, link = l, noise = d.noise, t_layer = d.t_layer)
end

# ------------------------------------------------------------------ routing
"The CNOT layers of one round as lists of node pairs (0-based)."
function pair_layers(circ)
    layers = Vector{Tuple{Int,Int}}[]; cur = Tuple{Int,Int}[]
    for o in circ.ops; o.kind === :C ? push!(cur, (o.a, o.b)) : isempty(cur) || (push!(layers, cur); cur = Tuple{Int,Int}[]); end
    layers
end
"""network(circ, F, B) -> NamedTuple: the settings of a projective-plane switch F (losses B) for every CNOT layer. Node i is input i; pair k of a layer is brought to outputs 2k - 1 and 2k, the two sides of
beam splitter k. Every setting is compiled and checked light path by light path (PGOCS.verify); `loss` is the worst path used."""
function network(circ, F::PGOCS.Fabric, B)
    n = circ.code.n + circ.na; n <= F.N || throw(ArgumentError("switch has $(F.N) ports, $n needed")); IL = il_matrix(F, B); w = 0.0; layers = pair_layers(circ); ok = true
    for L in layers
        p = zeros(Int, F.N); for (k, (a, b)) in enumerate(L); p[a+1] = 2k - 1; p[b+1] = 2k; end
        for i in 1:F.N; p[i] > 0 && (w = max(w, IL[i, p[i]])); end
        free = setdiff(1:F.N, p); j = 0; for i in 1:F.N; p[i] == 0 && (p[i] = free[j+=1]); end
        ok &= verify(F, compile(F, p), p)
    end
    (layers = layers, loss = w, ok = ok, splitters = maximum(length, layers), ports = F.N, name = "plane of order $(F.P.q), $(F.g) ports per point, $(F.hub) hubs", cells = PGOCS.element_counts(F).total)
end
"""crossbar(circ, B) -> NamedTuple: the same with one rectangular crossbar, nodes on the rows and beam-splitter inputs on the columns: no crossings, any pairing, but a path passes (row from the exit) + (column) - 1 cells. In
every layer the pair with the farthest node gets the nearest columns."""
function crossbar(circ, B)
    n = circ.code.n + circ.na; layers = pair_layers(circ); m = maximum(length, layers); worst = 0; ok = true
    for L in layers
        S = sort(L; by = x -> -max(x...)); out = zeros(Int, n)
        for (k, (a, b)) in enumerate(S); f, c = minmax(a, b); out[c+1] = 2k - 1; out[f+1] = 2k; worst = max(worst, c + 2k - 1, f + 2k); end
        used = filter(>(0), out); ok &= allunique(used) && length(used) == 2length(L) && maximum(used) <= 2m
    end
    (layers = layers, loss = 2B.il_fiber + worst * (B.il_mzi + B.alpha_dev * B.l_stage * 1e-4), ok = ok, splitters = m, ports = n, name = "crossbar $n x $(2m)", cells = n * 2m)
end
"Candidates for the switch, best first: planes of order 2, 3, 4 with every kind of hub and the wiring order of `optimise_layout`, and a plain crossbar. layout = plane, crossbar or auto."
function switches(circ, B; layout = "auto")
    layout in ("auto", "plane", "crossbar") || throw(ArgumentError("switch layout must be auto, plane or crossbar")); n = circ.code.n + circ.na; c = Any[]
    layout == "plane" || push!(c, crossbar(circ, B))
    layout == "crossbar" || for q in (2, 3, 4), hub in (:sas, :xbar, :benes); push!(c, network(circ, optimise_layout(q; g = cld(n, q^2 + q + 1), hub), B)); end
    sort!(c; by = x -> x.loss)
end

# ------------------------------------------------------------------ requirements
"""required(em, loss_dB, model, target; Q_rad, V, key) -> value of emitter number `key` at which the best link reaches the logical error `target` by the second-order model, which is a lower bound at these rates, all else fixed; `missing` when no value does. `better` = 1: larger is better."""
function required(em, loss_dB, model, target; key, better, kw...)
    f(x) = (e = copy(em); o = e[key]; e[key] = Value(x, o.unit, o.source, true); best_link(e, loss_dB, model; kw...).score); x0 = em[key].v; f(x0) <= target && return x0
    far = key == "emission_efficiency" ? max(x0, 0.22) : x0 * 10.0^(6better);      # the branching ratio bounds the efficiency
    f(far) > target && return missing; a, b = log(x0), log(far)
    for _ in 1:18; m = (a + b) / 2; f(exp(m)) <= target ? (b = m) : (a = m); end
    exp(b)
end

# ------------------------------------------------------------------ JSON flow
"Number of mirror holes on the output side whose guide-limited quality factor comes closest to Q: `t` = [[holes, Q], ...] from the FDTD runs, log Q linear in the holes. nothing without data."
function holes(t, Q)
    length(t) < 2 && return nothing; (n1, q1), (n2, q2) = t[1], t[end]; max(0, round(Int, n1 + (n2 - n1) * log(Q / q1) / log(q2 / q1)))
end
default_tls_spec() = Dict{String,Any}("code" => "pg4", "rounds" => 3, "shots" => 200_000, "target_logical_error" => 1e-3, "emitter" => Dict{String,Any}(), "cavity" => Dict{String,Any}("Q_rad" => 1e6, "V_um3" => 0.45, "Q_fab" => FAB_Q.v, "guide_Q" => Any[], "source" => "placeholder"),
    "switch" => Dict{String,Any}("layout" => "auto", "cell_dB" => 0.1, "crossing_dB" => 0.012, "coupling_dB" => 1.0, "guide_dB_per_cm" => 0.1, "source" => "placeholder"),
    "detector" => Dict{String,Any}("efficiency" => 0.9, "dark_per_s" => 10.0, "source" => "superconducting nanowires, assumed"))
_merge(a, b) = (c = copy(a); for (k, v) in b; haskey(a, k) || throw(ArgumentError("spec: unknown key \"$k\"")); c[k] = v isa AbstractDict && a[k] isa AbstractDict && !isempty(a[k]) ? _merge(a[k], v) : v; end; c)
"""tls_design(spec) -> Dict: from emitter numbers (overrides of `emitter()`, marked as assumed), cavity, switch and code to link rate and fidelity, circuit noise, logical error (Pauli frames, 95 % interval), comparison with
bare memories, what would have to improve, and a verdict."""
function tls_design(spec::AbstractDict)
    s = _merge(default_tls_spec(), spec); em = emitter()
    for (k, v) in s["emitter"]; haskey(em, k) || throw(ArgumentError("emitter: unknown number \"$k\"")); em[k] = Value(Float64(v), em[k].unit, "set in the specification, not a measured value (measured or default: $(em[k].v))", true); end
    q = s["code"] == "pg4" ? 4 : s["code"] == "steane" ? 2 : throw(ArgumentError("code must be pg4 or steane")); R = Int(s["rounds"]); 1 <= R <= 3 || throw(ArgumentError("rounds: 1 to 3"))
    code = pg_code(q); one = memory_circuit(code, 1); T1 = fault_table(one); model = NoiseModel(one, T1); sw = s["switch"]; det = s["detector"]; cv = s["cavity"]
    a = Float64(sw["guide_dB_per_cm"])
    B = PGOCS.Budget(il_fiber = sw["coupling_dB"], il_mzi = sw["cell_dB"], il_x_hub = sw["crossing_dB"], il_x_long = sw["crossing_dB"], alpha_dev = a, alpha_long = a); cand = switches(one, B; layout = sw["layout"]); net = cand[1]
    kw = (Q_rad = Float64(cv["Q_rad"]), V = Float64(cv["V_um3"]), Q_fab = Float64(cv["Q_fab"]), links = net.splitters, detector = Float64(det["efficiency"]), dark = Float64(det["dark_per_s"]), chip_loss_dB = 0.0)
    b = best_link(em, net.loss, model; kw...); n = b.noise; tgt = Float64(s["target_logical_error"]); layers = length(net.layers)
    circ = memory_circuit(code, R); T = fault_table(circ); low = n.p2 < 0.02 && n.pi < 0.02; dx, dz = (TableDecoder(mechanisms(circ, T, n, m); order = low ? 3 : 2) for m in (:x, :z))
    mc = sample_memory(circ, T, n, dx, dz; shots = low ? Int(s["shots"]) : min(Int(s["shots"]), 2000)); lo, hi = wilson(mc.failures, mc.shots); per(x) = 1 - (1 - x)^(1 / R)
    bare = 1 - (1 - n.pi)^(code.k * layers); r(x) = x isa Missing ? nothing : round(x; sigdigits = 4)
    needs = Any[]
    for (k, d) in (("memory_coherence", 1), ("spectral_diffusion", -1), ("homogeneous_linewidth", -1), ("emission_efficiency", 1)); v = required(em, net.loss, model, tgt; key = k, better = d, kw...)
        push!(needs, obj("quantity" => k, "unit" => em[k].unit, "now" => em[k].v, "needed_if_changed_alone_optimistic" => r(v))); end
    pl = per(mc.failures / mc.shots); ok = per(hi) <= tgt; gain = per(hi) < bare
    verdict = !net.ok ? "fails: a switch setting does not route" : ok && gain ? "meets the target; the code beats bare memories of the same duration" : ok ? "meets the target, but bare memories do better over the same time" :
              gain ? "misses the target; the code still beats bare memories" : "fails: the errors of links and waiting are above what the code can correct"
    obj("kind" => "tls_qpu", "code" => obj("n" => code.n, "k" => code.k, "distance" => q == 4 ? 6 : 3, "ancillas" => one.na, "qubits" => code.n + one.na, "circuit_distance" => PGCode.min_faults(mechanisms(one, T1, Noise(1e-3, 1e-3, 1e-3, 1e-3, 1e-3), :z); wmax = 4),
            "checks" => [PGCode.support(h) for h in code.H], "layers" => [[[x...] for x in L] for L in best_schedule(code)]),
        "emitter" => obj((k => obj("value" => em[k].v, "unit" => em[k].unit, "assumed" => em[k].assumed, "source" => em[k].source) for k in sort!(collect(keys(em))))...),
        "cavity" => obj("Q_radiation" => kw.Q_rad, "Q_fabrication" => kw.Q_fab, "V_um3" => kw.V, "Q_loaded" => r(b.cavity.Q), "guide_over_other_loss" => r(b.cavity.escape / (1 - b.cavity.escape)), "purcell" => r(b.cavity.P), "purcell_ideal_dipole" => r(b.cavity.ideal_purcell),
            "g_MHz" => r(b.cavity.g / 2π / 1e6), "kappa_GHz" => r(b.cavity.kappa / 2π / 1e9), "gamma_Hz" => r(b.cavity.gamma / 2π), "cooperativity" => r(b.cavity.C), "beta" => r(b.cavity.beta), "escape" => r(b.cavity.escape),
            "output_mirror_holes" => holes(cv["guide_Q"], b.cavity.Q / b.cavity.escape), "source" => cv["source"]),
        "switch" => obj("layout" => net.name, "ports" => net.ports, "cells" => net.cells, "compared" => [obj("layout" => x.name, "worst_loss_dB" => r(x.loss), "cells" => x.cells) for x in cand], "beam_splitters" => net.splitters, "settings_per_round" => layers, "settings_verified" => net.ok, "worst_loss_dB" => r(net.loss), "source" => sw["source"]),
        "link" => obj("photon_detected" => r(b.link.eta), "window_ns" => r(b.link.window * 1e9), "kept" => r(b.link.kept), "visibility" => r(b.link.visibility), "bell_fidelity" => r(b.link.fidelity), "success_per_try" => r(b.link.p), "try_us" => r(b.link.t_try * 1e6),
            "mean_time_ms" => r(b.link.time * 1e3), "layer_time_ms" => r(b.t_layer * 1e3), "round_time_ms" => r(b.t_layer * layers * 1e3)),
        "noise" => obj((String(k) => r(getfield(n, k)) for k in FIELDS)...),
        "logical" => obj("rounds" => R, "shots" => mc.shots, "failures" => mc.failures, "error_per_round" => r(pl), "low" => r(per(lo)), "high" => r(per(hi)), "bare_memories_same_time" => r(bare), "second_order_model" => r(b.score), "target" => tgt),
        "requirements" => needs, "verdict" => verdict)
end
end # module
