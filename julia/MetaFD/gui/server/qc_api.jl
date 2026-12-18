# Quantum computer page, part 3: routes /api/qc/*.  Functions used here are defined in qc_qasm.jl / qc_photonic.jl
# (loaded after this file; Julia resolves the names at call time).
#   GET  /api/qc/examples                  example programs in static/qasm
#   POST /api/qc/compile   {qasm, name, cz_kind, M, budget, rates}   parse, simulate, lower, peephole, photonic netlist,
#                                                                    grid-rounding table, other modalities, resources
#   POST /api/qc/simulate  {qasm, cz_kind, M, budget}                exact Fock simulation (permanents) + noise Monte Carlo
#   GET  /api/qc/clements?N=&trials=                                 Clements reconstruction check on Haar-random unitaries
#   POST /api/qc/minspm/send {qasm, name, cz_kind, M, budget}        writes jobs/minspm/in/<name>.{before.qasm,after.qasm,photonic.json,noise.json}
#   GET  /api/qc/minspm/results?name=                                JSON results from jobs/minspm/out/

"MINSPM hand-off root: gui/jobs/minspm (agreed), overridable by env MS_MINSPM_DIR (tests use a temp dir). Read per call."
qc_minspm_root() = get(ENV, "MS_MINSPM_DIR", joinpath(GUI_ROOT, "jobs", "minspm"))
qc_minspm_in() = joinpath(qc_minspm_root(), "in")
qc_minspm_out() = joinpath(qc_minspm_root(), "out")
const QC_FOCK_MAXQ = 4
const QC_FOCK_MAXPH = 14

qc_budget(b) = (d = copy(QC_NOISE_DEFAULTS); bb = b === nothing ? nothing : get(b, "budget", nothing);
                bb === nothing || for (k, v) in bb; haskey(d, k) && v isa Number && (d[k] = Float64(v)); end; d)
function qc_name(b)
    n = getstr(b, "name", "circuit")
    n = replace(n, r"[^\w.-]" => "_")
    isempty(n) ? "circuit" : first(n, 60)
end

"Parse + lower + peephole + equivalence; shared by all routes."
function qc_pipeline(b)
    src = getstr(b, "qasm", "")
    isempty(strip(src)) && throw(ApiError(400, "empty QASM program"))
    c = qc_parse(src)
    before = qc_compile_basis(c)
    after, log = qc_peephole(before)
    ψ = qc_statevector(c); ψb = qc_statevector(before); ψa = qc_statevector(after)
    dvb, φb = qc_phase_dist(ψb, ψ); dva, φa = qc_phase_dist(ψa, ψ)
    du = NaN; φu = NaN
    if c.n <= 7
        U = qc_unitary(c); Ua = qc_unitary(after); du, φu = qc_phase_dist(Ua, U)
        du = max(du, qc_phase_dist(qc_unitary(before), U)[1])
    end
    (c = c, before = before, after = after, log = log, ψ = ψ, ψa = ψa,
     equiv = Dict("sv_dev_before" => dvb, "sv_dev_after" => dva, "unitary_dev" => du, "global_phase_after" => φa,
                  "global_phase_unitary" => φu, "equivalent" => max(dvb, dva, isnan(du) ? 0.0 : du) < 1e-9,
                  "note" => "max |ψ_compiled − e^{iφ} ψ_input| over the statevector (and over the full unitary for n ≤ 7)"))
end

function qc_stats(c)
    Dict("gates" => length(c.gates), "counts" => qc_counts(c), "T_count" => qc_tcount(c), "cz_count" => qc_czcount(c),
         "depth" => qc_depth(c), "oneq" => count(g -> length(g.qubits) == 1, c.gates))
end

"Top outcome probabilities (all if 2^n ≤ 64)."
function qc_probs(ψ, n; top = 64)
    p = abs2.(ψ); idx = sortperm(p; rev = true)
    keep = [i for i in idx[1:min(top, length(idx))] if p[i] > 1e-12]
    length(ψ) <= 64 && (keep = collect(1:length(ψ)))
    [Dict("bits" => qc_bits(i - 1, n), "p" => p[i], "re" => real(ψ[i]), "im" => imag(ψ[i])) for i in keep]
end

"Fidelity of the grid-rounded netlist at the logical level (any n), plus Fock check for small circuits."
function qc_grid_table(after, ψa, cz_kind; Ms = (8, 16, 32, 64, 128), round_gadgets::Bool = false)
    rows = Any[]
    for M in Ms
        net = qc_photonic_compile(after; cz_kind, M, round_gadgets)
        ψr = qc_netlist_logical(net)
        F = abs2(sum(conj.(ψa) .* ψr)) / sum(abs2, ψr)
        nph = sum((c["type"] in ("mzi", "ps")) ? 1 : 0 for c in net["components"])
        clamped = count(c -> (c["type"] in ("mzi", "ps")) && ((haskey(c, "phi_k") && abs(c["phi_k"]) == 1 && abs(c["phi_exact"]) < π / M) ||
                                                             (haskey(c, "theta_k") && abs(c["theta_k"]) == 1 && abs(c["theta_exact"]) < π / M)), net["components"])
        maxerr = maximum([abs(qc_wrapp(c[k] - c[k*"_exact"])) for c in net["components"] for k in ("theta", "phi") if haskey(c, k * "_exact")]; init = 0.0)
        push!(rows, Dict("M" => M, "step_deg" => 360 / M, "fidelity" => F, "infidelity" => 1 - F, "phases" => nph,
                         "clamped" => clamped, "max_phase_err" => maxerr, "exact_Z8" => M == 8 && maxerr < 1e-12))
    end
    rows
end

"Rough fusion-based resource model (order of magnitude; assumptions in the returned notes)."
function qc_fusion(after)
    n = after.n; d = qc_depth(after)
    nodes = n * (2d + 1); edges = round(Int, 1.5nodes)
    out = Any[]
    for (lab, pf) in (("type-II fusion, p = 1/2", 0.5), ("boosted fusion, p = 3/4", 0.75))
        fus = edges / pf
        ghz = nodes / pf
        push!(out, Dict("scheme" => lab, "p_fusion" => pf, "cluster_nodes" => nodes, "fusions_expected" => fus,
                        "ghz3_states" => ghz, "photons_in_ghz3" => 3ghz, "photons_for_ghz3_generation" => 6ghz * 32,
                        "note" => "GHZ-3 from 6 single photons heralded with p = 1/32"))
    end
    Dict("rows" => out, "notes" => ["cluster nodes ≈ n (2·depth + 1) (brickwork-like MBQC translation), edges ≈ 1.5 nodes",
        "each fusion consumes two photons and succeeds with p_f; a failure removes the nodes and is retried (≈ 1/p_f overhead)",
        "boosting to 3/4 needs ancilla photons (Grice 2011, Ewert & van Loock 2014); not included in the photon count",
        "order-of-magnitude only; not a fault-tolerant FBQC layout (Bartolucci et al., Nat. Commun. 14, 912 (2023))"])
end

"Modality parameter sets: literature-typical defaults (generic, not tied to a vendor) overridden by b[\"modality_params\"]."
function qc_modality_params(b)
    base = vcat(deepcopy(QC_MODALITIES), [Dict{String,Any}("id" => "generic", "name" => "Generic (user-defined)", "native" => "1q + 2q",
        "e1" => 1e-3, "e2" => 1e-2, "ero" => 1e-2, "t1q_ns" => 50, "t2q_ns" => 200, "T2_us" => 100, "connectivity" => "all")])
    ov = b === nothing ? nothing : get(b, "modality_params", nothing)
    ov isa AbstractVector || return base
    for o in ov
        o isa AbstractDict || continue
        k = findfirst(m -> m["id"] == get(o, "id", ""), base); k === nothing && continue
        for (key, v) in o
            key in ("e1", "e2", "ero", "t1q_ns", "t2q_ns", "T2_us") && v isa Number && v >= 0 && (base[k][key] = Float64(v))
            key == "connectivity" && v in ("line", "all") && (base[k][key] = v)
        end
    end
    base
end

"CV measurement-based route: squeezed-light cluster + GKP qubits; thresholds vs the squeezing reachable with the SPDC source."
function qc_cv(after, b)
    d = qc_depth(after); n = after.n
    nodes = n * (2d + 1)
    sq = b === nothing ? nothing : get(b, "squeeze", nothing)
    sb = Dict{String,Any}("eta_I" => 3.58983e-9, "w_um" => 30.0, "P_W" => 1.0, "eta_det" => 0.9, "Q" => 5650)
    sq isa AbstractDict && for (k, v) in sq; v isa Number && (sb[k] = v); end
    S = sp_squeeze(sb)
    realistic = filter(x -> x["key"] == "spdc" && x["A"] == 1e-3, S["thermal_cw"])      # SPDC design, case (ii) absorption
    best_cw = isempty(realistic) ? nothing : maximum(x -> x["dB_ideal"], realistic)
    rp = filter(x -> x["design"] == "spdc", S["thermal_pulsed"])
    best_pl = isempty(rp) ? nothing : maximum(x -> x["dB_ideal"], rp)
    reach = maximum(filter(!isnothing, [S["squeezing_ideal_dB"], best_cw, best_pl]); init = 0.0)
    obs = S["max_obs_dB"]
    th = [Dict("label" => "GKP + CV cluster, fault-tolerant (Fukui et al., PRX 8, 021054 (2018))", "dB" => 10.5),
          Dict("label" => "GKP surface-code threshold, realistic (Bourassa et al., PRX Quantum 2, 010315 (2021); Tzitrin et al. 2021)", "dB" => 10.0),
          Dict("label" => "CV cluster without GKP (Menicucci, PRL 112, 120504 (2014))", "dB" => 20.5),
          Dict("label" => "GKP state preparation, useful (Δ ≲ 0.3, ≈ 10 dB GKP squeezing)", "dB" => 10.0)]
    for t in th
        t["reachable_ideal"] = reach >= t["dB"]
        t["reachable_observed"] = obs >= t["dB"]
    end
    Dict("cluster_nodes" => nodes, "modes_time_domain" => 4 * nodes, "depth" => d, "thresholds" => th,
         "squeeze_inputs" => sb, "dB_at_inputs" => S["squeezing_ideal_dB"], "dB_thermal_cw" => best_cw, "dB_thermal_pulsed" => best_pl,
         "dB_reachable_ideal" => reach, "dB_observed_ceiling" => obs,
         "notes" => ["time-domain 2D cluster (Asavanant 2019 / Larsen 2019) uses ~4 squeezed modes per node; nodes ≈ n (2·depth + 1)",
                     "squeezing from the SPDC page formula r = √(η_I I_p), dB = 20 r / ln 10 (ideal); the detection-efficiency ceiling −10 log10(1−η_det) applies to the observed value",
                     "thermal limits from results/ln_phonon at w = $(sb["w_um"]) µm, SPDC design, absorption case (ii) A = 1e-3 (CW) and the pulse-energy limit (pulsed, capped by damage)"])
end

"Multi-photon event rate from heralded SPDC sources."
function qc_rates(net, b, p_success)
    r = b === nothing ? nothing : get(b, "rates", nothing)
    g(k, d) = r === nothing ? d : Float64(get(r, k, d))
    R = g("pairs_per_s_mW", 3.6e3); P = g("pump_mW", 10.0); f = g("f_rep_Hz", 1e8); m = g("mux", 1.0)
    ηh = g("eta_herald", 0.8); ηd = g("eta_det", 0.9)
    N = net["photons"]
    μ = R * P / f
    p1 = μ * exp(-μ) * ηh
    pm = 1 - (1 - p1)^m
    rate = f * pm^N * p_success * ηd^N
    Dict("pairs_per_s_per_source" => R * P, "mu_per_pulse" => μ, "p_single_per_pulse" => p1, "p_single_mux" => pm,
         "photons" => N, "sources" => N, "event_rate_Hz" => rate, "seconds_per_event" => 1 / rate,
         "inputs" => Dict("pairs_per_s_mW" => R, "pump_mW" => P, "f_rep_Hz" => f, "mux" => m, "eta_herald" => ηh, "eta_det" => ηd))
end

"CZ gadget scheme: auto (default; heralded Knill only where post-selection would not compose) | ralph | knill."
function qc_kind(b)
    k = getstr(b, "cz_kind", "auto")
    k in ("auto", "ralph", "knill") || throw(ApiError(400, "cz_kind must be auto, ralph or knill"))
    k
end
"round_gadgets: false (default; grid rounds logical DAC-driven phases only) | true (also the gadget-internal Knill mesh)."
function qc_round_gadgets(b)
    v = get(b, "round_gadgets", false)
    v === nothing && return false
    v isa Bool || throw(ApiError(400, "round_gadgets must be true or false"))
    v
end

function qc_compile_route(b)
    P = qc_pipeline(b)
    kind = qc_kind(b)
    M = getint(b, "M", 0; lo = 0, hi = 4096)
    (M == 0 || (M >= 8 && ispow2(M))) || throw(ApiError(400, "grid M must be 0 (no rounding) or a power of two ≥ 8 (grids start at 2π/8)"))
    name = qc_name(b)
    rg = qc_round_gadgets(b)
    net = qc_photonic_compile(P.after; cz_kind = kind, M, name, round_gadgets = rg)
    bud = qc_budget(b)
    ncomp = Dict{String,Int}()
    for c in net["components"]; ncomp[c["type"]] = get(ncomp, c["type"], 0) + 1; end
    pideal = net["p_success_ideal"]
    kc = Dict{String,Int}()
    for gd in net["gadgets"]; length(gd["qubits"]) == 2 && (kc[gd["kind"]] = get(kc, gd["kind"], 0) + 1); end
    Dict("name" => name, "n" => P.c.n, "warnings" => P.c.warnings, "netlist_warnings" => net["warnings"], "cz_kind" => kind,
         "round_gadgets" => rg, "gadget_kinds" => kc, "postselection_composes" => net["postselection_composes"],
         "qregs" => [Dict("name" => r[1], "offset" => r[2], "size" => r[3]) for r in P.c.qregs],
         "measures" => [Dict("q" => q, "c" => l) for (q, l) in P.c.measures],
         "input_gates" => qc_gate_dicts(P.c), "before" => qc_gate_dicts(P.before), "after" => qc_gate_dicts(P.after),
         "qasm_before" => qc_to_qasm(P.before; header = ["metafd: compiled to {h,x,z,s,sdg,t,tdg,cz,cx,rz}, before peephole; qubit order kept"]),
         "qasm_after" => qc_to_qasm(P.after; header = ["metafd: compiled to {h,x,z,s,sdg,t,tdg,cz,cx,rz}, after peephole; qubit order kept"]),
         "stats_input" => qc_stats(P.c), "stats_before" => qc_stats(P.before), "stats_after" => qc_stats(P.after),
         "peephole_log" => P.log, "equivalence" => P.equiv,
         "probs" => qc_probs(P.ψ, P.c.n), "netlist" => net, "component_counts" => ncomp,
         "grid" => qc_grid_table(P.after, P.ψa, kind; round_gadgets = rg),
         "modalities" => vcat([Dict("id" => "photonic", "name" => "Photonic dual-rail LNOI (this compile, $(kind))",
                                    "native" => "MZI(θ,φ), phase shifter, CZ gadgets: " * join(["$(v) × $(k == "knill" ? "heralded Knill (2/27)" : "post-selected Ralph/Hofmann–Takeuchi (1/9)")" for (k, v) in sort(collect(kc))], ", "),
                                    "oneq" => get(ncomp, "mzi", 0) + get(ncomp, "ps", 0), "twoq" => qc_czcount(P.after),
                                    "depth" => qc_depth(P.after), "p_success" => pideal, "photons" => net["photons"])],
                              [qc_modality_estimate(P.after, m) for m in qc_modality_params(b)]),
         "modality_params" => qc_modality_params(b), "cv" => qc_cv(P.after, b),
         "fusion" => qc_fusion(P.after), "rates" => qc_rates(net, b, pideal),
         "noise_sidecar" => qc_noise_sidecar(net, bud), "budget" => bud,
         "fock_available" => P.c.n <= QC_FOCK_MAXQ && net["photons"] <= QC_FOCK_MAXPH)
end

function qc_simulate_route(b)
    P = qc_pipeline(b)
    kind = qc_kind(b)
    M = getint(b, "M", 0; lo = 0, hi = 4096)
    (M == 0 || (M >= 8 && ispow2(M))) || throw(ApiError(400, "grid M must be 0 (no rounding) or a power of two ≥ 8 (grids start at 2π/8)"))
    rg = qc_round_gadgets(b)
    net = qc_photonic_compile(P.after; cz_kind = kind, M, round_gadgets = rg)
    (P.c.n <= QC_FOCK_MAXQ && net["photons"] <= QC_FOCK_MAXPH) ||
        throw(ApiError(400, "Fock simulation limited to ≤ $(QC_FOCK_MAXQ) qubits and ≤ $(QC_FOCK_MAXPH) photons (this circuit: $(P.c.n) qubits, $(net["photons"]) photons)"))
    bud = qc_budget(b)
    T = qc_transfer(net)
    ψp = qc_logical_out(net, T)
    p, F = qc_pf(ψp, P.ψa)
    ψn = p > 0 ? ψp ./ sqrt(p) : ψp
    # same check against the exact (unrounded) netlist for the rounding-only fidelity
    t = @elapsed mc = qc_noise_mc(net, P.ψa, bud)
    nCZ = qc_czcount(P.after)
    Dict("p_success" => p, "p_ideal" => net["p_success_ideal"], "p_ratio" => p / net["p_success_ideal"], "fidelity" => F,
         "n_cz" => nCZ, "photons" => net["photons"], "modes" => net["modes"],
         "verdict" => abs(p / net["p_success_ideal"] - 1) < 1e-9 && F > 1 - 1e-9 ? "exact: post-selected output = logical statevector, p = p_gate^nCZ" :
                      !net["postselection_composes"] && M == 0 ? "post-selected Ralph gadgets do NOT compose here (leakage and return: a later gadget path refills a qubit pair emptied by an earlier failure, and the final coincidence filter passes it); use cz_kind = auto" :
                      "differs from the ideal (grid rounding and/or non-cascadable post-selection)",
         "probs_photonic" => [Dict("bits" => qc_bits(i - 1, P.c.n), "p" => abs2(ψn[i]), "p_ideal" => abs2(P.ψa[i])) for i in eachindex(ψn)],
         "noise" => mc, "mc_seconds" => t, "budget" => bud, "netlist_warnings" => net["warnings"],
         "round_gadgets" => rg, "M" => M)
end

route!("GET", "/api/qc/examples", function (q)
    dir = joinpath(GUI_ROOT, "static", "qasm")
    fs = isdir(dir) ? sort(filter(f -> endswith(f, ".qasm"), readdir(dir))) : String[]
    Dict("examples" => [Dict("name" => splitext(f)[1], "qasm" => read(joinpath(dir, f), String)) for f in fs])
end)
route!("POST", "/api/qc/compile", (q, b) -> qc_compile_route(b))
route!("POST", "/api/qc/simulate", (q, b) -> qc_simulate_route(b))
route!("GET", "/api/qc/clements", function (q)
    N = clamp(round(Int, qnum(q, "N", 8)), 2, 16); trials = clamp(round(Int, qnum(q, "trials", 20)), 1, 200)
    rng = MersenneTwister(round(Int, qnum(q, "seed", 1)))
    errs = Float64[]
    for _ in 1:trials
        U = qc_haar(N, rng); mz, D = qc_clements(U)
        push!(errs, maximum(abs.(qc_clements_reconstruct(mz, D, N) .- U)))
    end
    Dict("N" => N, "trials" => trials, "max_err" => maximum(errs), "mzis" => N * (N - 1) ÷ 2, "pass" => maximum(errs) < 1e-12)
end)
"Write the four hand-off files for MINSPM; returns the paths."
function qc_minspm_write(b)
    r = qc_compile_route(b)
    name = r["name"]; mkpath(qc_minspm_in()); mkpath(qc_minspm_out())
    files = Dict(
        "$(name).before.qasm" => r["qasm_before"], "$(name).after.qasm" => r["qasm_after"],
        "$(name).photonic.json" => sprint(io -> JSON.print(io, sanitize(r["netlist"]), 1)),
        "$(name).noise.json" => sprint(io -> JSON.print(io, sanitize(r["noise_sidecar"]), 1)))
    for (f, s) in files; write(joinpath(qc_minspm_in(), f), s); end
    Dict("written" => sort(collect(keys(files))), "dir" => qc_minspm_in(), "out_dir" => qc_minspm_out(), "name" => name)
end
route!("POST", "/api/qc/minspm/send", (q, b) -> qc_minspm_write(b))
route!("GET", "/api/qc/minspm/results", function (q)
    name = get(q, "name", "")
    isdir(qc_minspm_out()) || return Dict("results" => Any[], "dir" => qc_minspm_out())
    out = Any[]
    for f in sort(readdir(qc_minspm_out()))
        endswith(f, ".json") || continue
        (isempty(name) || startswith(f, name * ".") || startswith(f, name * "_")) || continue
        p = joinpath(qc_minspm_out(), f)
        d = try JSON.parsefile(p) catch e; Dict("error" => "unreadable: " * sprint(showerror, e)) end
        push!(out, Dict("file" => f, "mtime" => string(Dates.unix2datetime(mtime(p))), "data" => d))
    end
    inq = isdir(qc_minspm_in()) ? sort(readdir(qc_minspm_in())) : String[]
    Dict("results" => out, "dir" => qc_minspm_out(), "inbox" => inq)
end)

warmup!(() -> begin
    src = "OPENQASM 2.0; include \"qelib1.inc\"; qreg q[2]; h q[0]; cx q[0],q[1];"
    qc_compile_route(Dict("qasm" => src)); qc_simulate_route(Dict("qasm" => src, "budget" => Dict("n_traj" => 5)))
end)
