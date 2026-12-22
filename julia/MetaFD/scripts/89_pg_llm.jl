# Capstone: the projective plane on a torus, the incidence switch of the Dhillon-Karmarkar machine, and an LLM
# server built on it (src/pgocs.jl, src/pic_thermal.jl, src/pg_llm.jl).
#   julia -t auto --project=. scripts/89_pg_llm.jl SECTION
# SECTION:
#   geometry    torus coordinates of the cyclic planes, Baer subplanes, shard moduli, the plane as a network against
#               tori of the same degree, and the torus floorplan of the any-to-any fabric against the two-column one
#   thermal     2D heat conduction of the thermo-optic phase shifter: power for pi, switching time, sensitivity
#   incidence   the incidence switch (selector trees only): elements, loss and crosstalk over the Singer matchings
#   llm         the LLM server on PG(2,q) with the engine figures of results/pg_llm/engines.json (bsc_julia)
#   scorecard   the three switches of this work against Palomar, criterion by criterion
#   summary     concatenate results/pg_llm/<section>.txt into summary.txt
#   all         every section in this order
# CPU only, minutes. Needs results/pg_ocs/components.toml (scripts/86_pg_ocs.jl) for the switch-element numbers.
# engines.json is written by ~/GITHUB/bsc_julia/examples/llm/ocs_pool/run_ocs_pool.jl and copied here.
using Printf, Statistics, Random, TOML
include(joinpath(@__DIR__, "..", "src", "pgocs.jl"))
include(joinpath(@__DIR__, "..", "src", "pg_llm.jl"))
include(joinpath(@__DIR__, "..", "src", "ocs_cad.jl"))
include(joinpath(@__DIR__, "..", "src", "pic_thermal.jl"))
using .PGOCS, .PGLLM, .OCSCAD
const OUT = joinpath(@__DIR__, "..", "results", "pg_llm"); mkpath(OUT)
const COMPF = joinpath(@__DIR__, "..", "results", "pg_ocs", "components.toml")
const ENGF = joinpath(OUT, "engines.json")
const SECTION = isempty(ARGS) ? "geometry" : ARGS[1]
const FLOOR_DB = -35.0
logf = Ref{IOStream}()
say(a...) = (s = string(a...); println(s); println(logf[], s); flush(logf[]))
function section(f, name)
    logf[] = open(joinpath(OUT, "$name.txt"), "w")
    say("# ", name, "   CPU ", Threads.nthreads(), " threads   ", Libc.strftime("%Y-%m-%d %H:%M", time()))
    t = @elapsed f()
    say(@sprintf("[%s done in %.1f s]", name, t)); close(logf[])
end
function put_components(pairs::Pair...)
    d = isfile(COMPF) ? TOML.parsefile(COMPF) : Dict{String,Any}()
    for (k, v) in pairs; d[String(k)] = v; end
    open(io -> TOML.print(io, d; sorted = true), COMPF, "w")
end
elements_of(C) = [ElementModel(k; il_dc_dB = e, floor_dB = FLOOR_DB) for (k, e) in zip(C["winc_kappa"], C["winc_excess_dB"])]
"Element loss of the worst connection and worst crosstalk of the incidence switch over all q+1 Singer matchings."
function incidence_worst(P, Es)
    il = 0.0; xt = -Inf
    for d in P.D, E in Es
        r = incidence_crosstalk(P, [mod(k + d, P.n) for k in 0:P.n-1], E); il = max(il, r.il_max_dB); xt = max(xt, r.worst_dB)
    end
    il, xt
end

# ---------------------------------------------------------------- geometry
function sec_geometry()
    say("The cyclic plane on a torus. Z_n splits into its prime-power factors (Chinese remainder theorem); a line is one stencil D")
    say("translated over the torus. For a square q, n = (q - sqrt q + 1)(q + sqrt q + 1) and the rows of that torus are Baer subplanes.")
    say("   q     n   torus      shard moduli (a | n with D onto Z_a)    Baer cosets: count x size, points of a line per coset")
    for q in (2, 3, 4, 5, 7, 8, 9, 11, 13, 16)
        P = Plane(q); dims = torus_dims(P.n); mods = shard_moduli(P)
        baer = "-"
        if isqrt(q)^2 == q
            cs = baer_cosets(P); r = isqrt(q)
            ok = all(is_blocking_set(P, c) && is_subplane(P, c, r) for c in cs)
            baer = @sprintf("%d x %d, %s, subplanes of order %d: %s", length(cs), length(cs[1]), string(sort([count(in(Set(c)), points_on_line(P, 0)) for c in cs])), r, ok)
        end
        say(@sprintf("  %2d   %3d   %-9s  %-38s  %s", q, P.n, join(dims, " x "), isempty(mods) ? "none" : string(mods), baer))
    end
    say("\nThe plane as a network: n processors and n memory modules, degree q+1, any two processors two hops apart (through the")
    say("memory module they share). It has as many nodes as a bipartite graph of that degree and diameter 3 can have (Moore bound).")
    say("   q   degree   nodes (2n)   bipartite Moore bound   diameter (checked)  |  torus of the same degree: k-ary d-cube   nodes   diameter")
    for q in (3, 5, 7, 9, 13)
        P = Plane(q); n = P.n; m = incidence_metrics(q)
        # breadth-first search over the incidence graph from processor 0
        dist = Dict{Tuple{Symbol,Int},Int}((:l, 0) => 0); fr = [(:l, 0)]
        while !isempty(fr)
            nx = Tuple{Symbol,Int}[]
            for (s, v) in fr, w in (s === :l ? points_on_line(P, v) : lines_through(P, v))
                key = (s === :l ? :p : :l, w)
                haskey(dist, key) || (dist[key] = dist[(s, v)] + 1; push!(nx, key))
            end
            fr = nx
        end
        d = (q + 1) ÷ 2; cands = [(k, torus_network_metrics(k, d)) for k in 3:20]
        k, t = cands[findfirst(c -> c[2].nodes >= 2n, cands)]
        say(@sprintf("  %2d     %2d       %4d            %4d                 %d              |          %d-ary %d-cube                %5d       %d", q, q + 1,
                     m.nodes, m.bipartite_moore, maximum(values(dist)), k, d, t.nodes, t.diameter))
    end
    say("  (the torus listed is the smallest k-ary cube of degree 2 floor((q+1)/2) with at least 2n nodes)")
    if isfile(COMPF)
        C = TOML.parsefile(COMPF); Es = elements_of(C)
        x = max(C["x_sin_sin_dB"][end], 1e-4)
        B = Budget(il_fiber = 1.0, il_mzi = 0.1707, il_x_hub = x, il_x_long = x, il_via = 0.075, n_via = 12, alpha_dev = 1.5, alpha_long = 0.2)
        say("\nTorus floorplan of the any-to-any fabric (hub and port group of residue i in cell (i mod a, i mod b), L-shaped links on a folded")
        say("torus, both sides on one pair of wiring layers) against the two-column layout of fabric.txt. Best 136 x 136 ports, 1.2 um layer gap.")
        say("   q   g   torus     crossings per link: torus mean / max   two-column mean / max (per side)    IL torus: min mean max    IL two-column: min mean max")
        rows = Vector{Float64}[]
        for (q, g) in ((4, 7), (7, 3), (9, 2), (13, 1))
            F = Fabric(q; g = g); fp = footprint(F, B); cell = sqrt(fp.area_mm2 / F.P.n)
            xt, len = torus_layout(F)
            IL = il_matrix_layout(F, B, Es, xt, len .* cell); r, c = downselect(IL, 136); S = IL[r, c]
            I0 = reduce((u, v) -> max.(u, v), [il_matrix(F, B, E) for E in Es]); r0, c0 = downselect(I0, 136); S0 = I0[r0, c0]
            say(@sprintf("  %2d  %2d   %-7s        %7.1f / %5d                    %7.1f / %5d                  %5.2f %5.2f %5.2f          %5.2f %5.2f %5.2f", q, g,
                         join(torus_dims(F.P.n), " x "), mean(xt), maximum(xt), mean(F.xlong), maximum(F.xlong), minimum(S), mean(S), maximum(S),
                         minimum(S0), mean(S0), maximum(S0)))
            push!(rows, Float64[q, g, mean(xt), maximum(xt), mean(F.xlong), maximum(F.xlong), mean(S), maximum(S), mean(S0), maximum(S0)])
        end
        put_components("torus_floorplan_rows" => rows)
        say("  The torus floorplan does not lower the loss of the any-to-any fabric: its links meet more wires, because the input and the output")
        say("  wiring share the same cells, and the worst links are longer. The torus matters for the incidence switch and the shards, below.")
    end
end

# ---------------------------------------------------------------- thermal
function sec_thermal()
    say("thermo-optic phase shifter, 2D heat conduction in the cross-section (finite volumes, banded Cholesky, backward Euler)")
    say("Si core 0.40 x 0.22 um on 2.0 um buried oxide, 1.0 um oxide above the core, TiN heater 2.0 x 0.12 um; substrate an ideal sink;")
    say("top and sides adiabatic; dn/dT = 1.86e-4 /K at 1310 nm. An ideal sink and no spreading along the guide: P_pi is a lower bound.")
    u = thermal_phase_shifter(; uniform = true, w_heat = 10.0, width = 10.0, w_core = 10.0, t_box = 2.0, t_core = 0.2, t_clad = 0.8, t_heat = 0.1, h = 0.05, t_end = 80e-6)
    say(@sprintf("  check, uniform slab heated over its whole width: R = %.4e K m/W (analytic y/(k W) = %.4e); 1/e time %.2f us", u.R, 2.1e-6 / (1.38 * 10e-6), u.tau_us))
    say("   grid um   R (K m/W)   P_pi (mW)   rise 10-90 % (us)   1/e (us)   99 % (us)   neighbour 25 um away")
    r = nothing
    for h in (0.1, 0.05)
        r = thermal_phase_shifter(; h = h)
        say(@sprintf("    %.3f    %.4f      %5.1f          %5.1f            %5.1f       %5.1f          %.1e", h, r.R, r.P_pi_mW, r.t_rise_us, r.tau_us, r.settle99_us, r.leak))
    end
    say("   sensitivity (grid 0.1 um):  buried oxide um / cladding um   P_pi (mW)   rise (us)   99 % (us)")
    sens = Vector{Float64}[]
    for (tb, tc) in ((1.0, 1.0), (2.0, 1.0), (3.0, 1.0), (2.0, 0.5), (2.0, 2.0))
        s = thermal_phase_shifter(; h = 0.1, t_box = tb, t_clad = tc); push!(sens, Float64[tb, tc, s.P_pi_mW, s.t_rise_us, s.settle99_us])
        say(@sprintf("                                       %.1f / %.1f              %5.1f      %5.1f       %5.1f", tb, tc, s.P_pi_mW, s.t_rise_us, s.settle99_us))
    end
    say(@sprintf("\n  used below: P_pi = %.1f mW, switching settled to 1 %% in %.1f us. Palomar: millisecond switching (commercial MEMS: 10 to 20 ms).", r.P_pi_mW, r.settle99_us))
    put_components("thermal_P_pi_mW" => r.P_pi_mW, "thermal_rise_us" => r.t_rise_us, "thermal_settle99_us" => r.settle99_us, "thermal_tau_us" => r.tau_us,
                   "thermal_R_KmW" => r.R, "thermal_neighbour" => r.leak, "thermal_sens_rows" => sens, "thermal_slab_R" => u.R,
                   "thermal_slab_R_exact" => 2.1e-6 / (1.38 * 10e-6))
end

# ---------------------------------------------------------------- incidence
function sec_incidence()
    C = TOML.parsefile(COMPF); Es = elements_of(C); Pp = get(C, "thermal_P_pi_mW", NaN)
    say("the incidence switch: the switch layer of the Dhillon-Karmarkar machine itself. Processor k (a line) and memory module p (a")
    say("point) are joined by a fibre when p lies on k; each end has a 1 x (q+1) selector tree. A path is two trees: no hub, no mesh,")
    say("no waveguide crossing. Elements: wavelength-insensitive coupler of winc.txt, extinction floor ", FLOOR_DB, " dB (assumed).")
    say("   q    n   links   elements   stages   element loss dB (worst)   crosstalk dB (worst, all q+1 Singer matchings)   heater power per link mW (worst)")
    rows = Vector{Float64}[]
    for q in (2, 3, 4, 5, 7, 8, 9, 11, 13, 16)
        P = Plane(q); m = incidence_metrics(q); il, xt = incidence_worst(P, Es)
        d = m.stages ÷ 2; pw = 2 * maximum(count_ones(r) for r in 0:q) * Pp
        say(@sprintf("  %2d  %3d   %5d    %6d      %2d            %.3f                        %6.1f                                      %5.1f", q, m.n, m.fibres,
                     m.elements, m.stages, il, xt, pw))
        push!(rows, Float64[q, m.n, m.fibres, m.elements, m.stages, il, xt, pw])
        q == 9 && put_components("inc_q9_il_dB" => il, "inc_q9_xt_dB" => xt, "inc_q9_elements" => m.elements, "inc_q9_power_mW" => pw)
    end
    put_components("inc_rows" => rows)
    say("  Loss: the two fibre couplings of the link itself are not counted; any optical link has them, switch or no switch.")
    say("  Power: elements in the cross state on a path (the bar state is the unpowered one), times P_pi; an estimate from the 2D model.")
    say("  The switch connects only incident pairs: it is not an any-to-any switch. What it guarantees is that any two processors share")
    say("  exactly one memory module and any two memory modules exactly one processor, with q+1 disjoint perfect matchings between them.")
end

# ---------------------------------------------------------------- llm
"Minimal reader of the engines.json written by bsc_julia."
function load_engines()
    isfile(ENGF) || error("$(ENGF) is missing: run ~/GITHUB/bsc_julia/examples/llm/ocs_pool/run_ocs_pool.jl figures and copy its engines")
    d = json_parse(read(ENGF, String))
    d, [(name = e["name"], weight_bytes = e["weight_bytes"], weight_GBs = e["weight_GBs"], state_GBs = e["state_GBs"], tok_s = e["tok_s"],
         state_bytes = e["state_bytes_per_session"], image_bytes = e["image_bytes"], plans = e["shard_bytes"]) for e in d["engines"]]
end
function sec_llm()
    C = TOML.parsefile(COMPF); Es = elements_of(C); ts = C["thermal_settle99_us"]
    meta, engs = load_engines()
    say("LLM server on the plane: engine = line, memory module = point. ", meta["provenance"])
    say(@sprintf("switch elements: wavelength-insensitive coupler (2D FDTD); settling time %.1f us (2D heat conduction); fibre 400 Gb/s (CWDM4).", ts))
    hbm = meta["hbm_reference_GBs"]
    for e in engs
        say("\nengine: ", e.name)
        say(@sprintf("  weights %.3f MB, weight stream %.3f GB/s, state %.3f GB/s, %.1f tokens/s; memory traffic %.1f %% of the %.0f GB/s HBM reference", e.weight_bytes / 1e6,
                     e.weight_GBs, e.state_GBs, e.tok_s, 100 * (e.weight_GBs + e.state_GBs) / hbm, hbm))
        say(@sprintf("  stored weight image %.3f MB; shards by the slots of the engine's step program (tables held whole in every slot that reads them)", e.image_bytes / 1e6))
        say("     q  engines  links  shards  slot us   switching/slot   fibres/link (weights+state)  elements  switch loss dB  crosstalk dB   weight memory: private -> pooled   saving   tokens/s (server)")
        rows = Vector{Float64}[]
        for q in (4, 7, 9, 16)
            sb = e.plans[string(maximum(shard_moduli(Plane(q))))]
            d = llm_server_design(q; engine = e, fibre_gbps = 400.0, elements = Es, t_switch_us = ts, image_bytes = e.image_bytes, shard_bytes = sb)
            push!(rows, Float64[q, d.engines, d.links_per_engine, d.shards, d.slot_us, 100 * d.guard_fraction, d.fibres, d.switch_elements, d.switch_il_dB, d.crosstalk_dB,
                                d.weight_bytes_dedicated / 1e6, d.weight_bytes_pooled / 1e6])
            say(@sprintf("    %2d   %4d     %2d     %2d   %8.1f      %6.1f %%              %d + %d                %6d       %.2f          %6.1f       %11.2f -> %10.2f MB     %5.2fx      %9.0f",
                         q, d.engines, d.links_per_engine, d.shards, d.slot_us, 100 * d.guard_fraction, d.lanes_weight, d.lanes_state, d.switch_elements, d.switch_il_dB,
                         d.crosstalk_dB, d.weight_bytes_dedicated / 1e6, d.weight_bytes_pooled / 1e6, d.saving_factor, d.tokens_per_s_total))
            if q == 9 && e === engs[1]
                put_components("llm_q9_engines" => d.engines, "llm_q9_shards" => d.shards, "llm_q9_slot_us" => d.slot_us, "llm_q9_guard" => d.guard_fraction,
                               "llm_q9_il_dB" => d.switch_il_dB, "llm_q9_xt_dB" => d.crosstalk_dB, "llm_q9_elements" => d.switch_elements,
                               "llm_q9_fibres" => d.fibres, "llm_q9_dedicated_MB" => d.weight_bytes_dedicated / 1e6, "llm_q9_pooled_MB" => d.weight_bytes_pooled / 1e6,
                               "llm_q9_tok_s" => d.tokens_per_s_total, "llm_engine_weight_GBs" => e.weight_GBs, "llm_engine_state_GBs" => e.state_GBs,
                               "llm_engine_tok_s" => e.tok_s, "llm_engine_weight_MB" => e.weight_bytes / 1e6, "llm_hbm_ref_GBs" => hbm,
                               "llm_engine_state_MB" => e.state_bytes / 1e6, "llm_q9_shifts" => d.shifts, "llm_q9_module_MB" => d.module_bytes / 1e6,
                               "llm_q9_saving" => d.saving_factor, "llm_engine_image_MB" => e.image_bytes / 1e6, "llm_q9_shard_MB" => sb ./ 1e6)
            end
        end
        d = llm_server_design(9; engine = e, fibre_gbps = 400.0, elements = Es, t_switch_us = ts, image_bytes = e.image_bytes, shard_bytes = e.plans["7"])
        put_components((e === engs[1] ? "llm_rows" : "llm_rows_gdn") => rows)
        e === engs[1] || put_components("llm_gdn_tok_s" => e.tok_s, "llm_gdn_weight_MB" => e.weight_bytes / 1e6, "llm_gdn_slot_us_q9" => d.slot_us)
        if d.guard_fraction >= 0.5
            say(@sprintf("  A token of this engine is shorter than the switch can follow (slot %.1f us, settling %.1f us): its %.0f kB of weights belong on the", d.slot_us, ts,
                         e.weight_bytes / 1e3))
            say("  chip, and only its state memory is worth pooling, with one static circuit per session.")
        end
    end
    e = engs[1]; P = Plane(9); a = maximum(shard_moduli(P)); sh = tdma_shifts(P, a)
    say("\nThe schedule on PG(2,9), in the terms of the 1991 paper:")
    say("  module p holds shard p mod ", a, "; the classes mod ", a, " are the 7 Baer subplanes PG(2,3), and every line meets each of them.")
    say("  slot t uses the connection pattern C_d = {(engine k, module k + d)} with d = d_t = ", sh, " (d_t = t mod ", a, ").")
    say("  schedule_check: every slot a perfect matching along incidences, every engine meets every shard once per token: ", schedule_check(P, a, sh))
    say("  spare links per engine: ", P.q + 1 - a, " (the line meets one Baer subplane in ", isqrt(P.q) + 1, " points: alternative modules for that shard).")
    k1, k2 = 3, 40
    say("  state hand-over: engines ", k1, " and ", k2, " share memory module ", handoff_module(P, k1, k2), " and no other; every pair of engines has such a module.")
    say("\nWhat this does to the HBM question, for this engine:")
    say(@sprintf("  - the engine needs %.1f GB/s of memory traffic; the optical links carry it on 3 fibres of 400 Gb/s (150 GB/s), so the memory can", e.weight_GBs + e.state_GBs))
    say("    sit in shared modules outside the package instead of an HBM stack on every engine;")
    say(@sprintf("  - a module streams to one engine at a time, so it needs the bandwidth of one private memory (%.1f GB/s), not more;", e.weight_GBs))
    say("  - words read in order are stored b = q + sqrt(q) + 1 times in all instead of once per engine: a = q - sqrt(q) + 1 times less (3x, 7x,")
    say("    13x for q = 4, 9, 16). A table read by position in every slot (RoPE) is in every shard and is not saved, so the whole image of this")
    say("    engine shrinks by the factors of the table above. What is saved is capacity, not bandwidth: the server still moves n engine streams.")
    say("  - the frame is the token at a full attention window; earlier tokens are shorter and the engine clock must be held (not built here).")
    say("  - not modelled: the memory modules themselves, serialisers, the optical power budget of a real transceiver, and latency.")
end

# ---------------------------------------------------------------- scorecard
function sec_scorecard()
    C = TOML.parsefile(COMPF)
    say("Three switches from the same geometry against Palomar (Urata et al., arXiv:2208.10041). `computed` = from the FDTD, thermal and")
    say("combinatorial models of this work; `assumed` = a number not simulated here; Palomar's column is from the paper.")
    say("")
    say("                              Palomar              any-to-any chip PG(2,5) x 5         incidence switch PG(2,9)            fabric of 136-port switches")
    say("  connectivity                any-to-any, 136      any-to-any, 136 (155 built)         incident pairs only, 91 + 91        any-to-any, 969 (q = 7)")
    say(@sprintf("  insertion loss              2 dB worst           %.2f dB worst with designed parts    %.2f dB (computed; fibre couplings   2 dB + two selectors", get(C, "match_il", [0, 0, C["beyond_fdtd_il_max"]])[3], C["inc_q9_il_dB"]))
    say(@sprintf("                                                   (one polarisation); %.2f dB with the  of the link not counted)            (selector loss assumed)", C["beyond_fdtd_il_max"]))
    say("                                                   first assumptions")
    say(@sprintf("  switching time              milliseconds         %.0f us (computed, 2D thermal)        %.0f us (computed, 2D thermal)        that of its hubs", C["thermal_settle99_us"], C["thermal_settle99_us"]))
    say(@sprintf("  crosstalk                   not given            %.1f dB (computed; crossings not)   %.1f dB (computed; no crossings)    not computed", C["xt_winc_dB"], C["inc_q9_xt_dB"]))
    say(@sprintf("  switch elements             2 x 176 mirrors      55,490                              %d per fibre lane                   57 hubs + 1,938 selectors", C["inc_q9_elements"]))
    say("  return loss                 -38 dB worst         not shown                           not shown                           not shown")
    say("  polarisation                insensitive          two fabrics, +2.3 dB                one polarisation (needs polarisation- that of its hubs")
    say("                                                                                       maintaining links or diversity)")
    say("  port count                  136                  136                                 91 processors x 10 links            969 to 2,184")
    say("")
    say("Where this work is better than Palomar, and on what evidence:")
    say(@sprintf("  1. Switching time: %.0f us against milliseconds, two orders of magnitude (computed in a 2D thermal model with an ideal heat sink).", C["thermal_settle99_us"]))
    say(@sprintf("  2. Loss of the incidence switch: %.2f dB against 2 dB, for the connections the Dhillon-Karmarkar machine needs. It is NOT an", C["inc_q9_il_dB"]))
    say("     any-to-any switch; it replaces any-to-any connectivity by the guarantee that every two processors share a memory module.")
    say("  3. Port count: 969 or more ports with one hub on every path, against 136; this uses whole switches of Palomar's class as hubs.")
    say(@sprintf("As a 136 x 136 any-to-any switch: %.1f dB against 2 dB with the losses first assumed in fabric.txt.", C["beyond_fdtd_il_max"]))
    if haskey(C, "match_il")
        t = C["match_terms"]
        say(@sprintf("With the assumed parts designed (match2.txt: two-tip facet %.3f dB, transitions %.3f dB each on average, crossing 1.0e-4 dB at a 1.4 um", C["match_facet_dB"], C["match_via_dB"]))
        say(@sprintf("layer gap, elements of %.0f um) the worst connection loses %.2f + %.2f + %.2f + %.2f + %.2f = %.2f dB: BELOW Palomar's 2 dB,", C["match_element_um"], t..., C["match_il"][3]))
        say(@sprintf("for one polarisation and for waveguide losses up to about 1 dB/cm (Si) at 0.02 dB/cm (SiN). With polarisation diversity %.2f dB.", C["match_il_pol_max"]))
        say("Not matched: polarisation independence and return loss (not shown). The facet is a scalar mode overlap, the rest 2D models.")
    end
end

function sec_summary()
    open(joinpath(OUT, "summary.txt"), "w") do io
        for s in ("geometry", "thermal", "incidence", "llm", "scorecard")
            f = joinpath(OUT, "$s.txt")
            isfile(f) ? (write(io, read(f, String)); println(io)) : println(io, "# $s: not run\n")
        end
    end
    println("wrote ", joinpath(OUT, "summary.txt"))
end

const SECS = Dict("geometry" => sec_geometry, "thermal" => sec_thermal, "incidence" => sec_incidence, "llm" => sec_llm, "scorecard" => sec_scorecard)
if SECTION == "summary"
    sec_summary()
elseif SECTION == "all"
    for s in ("geometry", "thermal", "incidence", "llm", "scorecard"); section(SECS[s], s); end
    sec_summary()
elseif haskey(SECS, SECTION)
    section(SECS[SECTION], SECTION)
else
    error("unknown section $(SECTION); see the header of this script")
end
