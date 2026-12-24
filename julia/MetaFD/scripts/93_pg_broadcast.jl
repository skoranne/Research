# Weights broadcast by light from shared memory modules to LLM engines on the projective plane PG(2,9) (src/pg_bcast.jl): schedule, loss and
# link budget, memory traffic, and the comparison with fixed splitters that need no switch.
#   julia --project=. scripts/93_pg_broadcast.jl [schedule|optics|memory|summary|all]
# Inputs: results/pg_llm/engines.json and results/pg_bcast/engine_tables.toml (engine of bsc_julia), results/pg_ocs/components.toml (silicon parts),
# results/ocs_sp90 (nitride parts). Writes results/pg_bcast/<section>.txt and keys_<section>.toml. Seconds on a CPU. The RTL of the controller and
# the co-simulation of the server are in ~/GITHUB/bsc_julia/examples/llm/ocs_pool/run_bcast_pool.jl.
using Printf, TOML
for f in ("pgocs.jl", "pg_llm.jl", "ocs_cad.jl", "pg_bcast.jl"); include(joinpath(@__DIR__, "..", "src", f)); end
using .PGOCS, .PGLLM, .PGBCAST
using .PGOCS: Plane, ElementModel
const RES = joinpath(@__DIR__, "..", "results"); const OUT = joinpath(RES, "pg_bcast")
const ENG = OCSCAD.json_parse(read(joinpath(RES, "pg_llm", "engines.json"), String))["engines"][1]
const TAB = TOML.parsefile(joinpath(OUT, "engine_tables.toml")); const SI = TOML.parsefile(joinpath(RES, "pg_ocs", "components.toml"))
const SN = Dict(k => TOML.parsefile(joinpath(RES, "ocs_sp90", "keys_$k.toml")) for k in ("budget", "facet", "thermal"))
const PL = Plane(9); const A = 7; const SH = tdma_shifts(PL, A)
const PARTS = (silicon = SELECTOR(facet_dB = SI["match_facet_dB"], element_dB = maximum(SI["winc_mzi_il_cross_dB"]), pol_dB = SI["pol_il_te_dB"], settle_us = SI["thermal_settle99_us"]),
    nitride = SELECTOR(facet_dB = SN["facet"]["facet_te_dB"], element_dB = SN["budget"]["terms"][2] / 16, pol_dB = 0.0, settle_us = SN["thermal"]["heat_settle_plain_us"]))
const PLAN = Int.(ENG["shard_bytes"]["7"]); const SHARDS = stream_shards(PLAN, TAB["emb_bytes"] + TAB["rope_bytes"], TAB["tables_in_shards_7"])
const ROW = TAB["emb_bytes"] ÷ TAB["vocabulary"] + TAB["rope_bytes"] ÷ TAB["positions"]

function section(f, name)
    io = IOBuffer(); K = Dict{String, Any}(); f((a...) -> println(io, a...), K); s = "# $name\n" * String(take!(io))
    write(joinpath(OUT, "$name.txt"), s); open(o -> TOML.print(o, K; sorted = true), joinpath(OUT, "keys_$name.toml"), "w"); println(s)
end
keysof(n) = TOML.parsefile(joinpath(OUT, "keys_$n.toml"))

schedule() = section("schedule") do say, K
    say("All engines run the same step program and want the same weight words at the same time. Slot t: engine k listens to module k + d((t - k) mod a).")
    say("   q    n   shards a   modules that speak in a slot   listeners of each   checked   engines without a second source when a module dies")
    for (q, a) in ((4, 3), (7, 3), (9, 7), (16, 13))
        P = Plane(q); s = tdma_shifts(P, a); ok = broadcast_check(P, s); l = [length(lost_engines(P, s, p)) for p in 0:P.n-1]
        say(@sprintf("  %2d  %3d      %2d                %3d                         %2d           %-5s     %d of %d", q, P.n, a, P.n ÷ a, a, ok, maximum(l), a))
        K["ok_q$q"] = ok; q == 9 && (K["lost"] = maximum(l))
    end
    say("\nPG(2,9): shifts d = $(SH). Module 0 is heard by engines $(module_listeners(PL, SH, 0)), in every slot the same seven: its splitter is fixed.")
    say("In slot 0 the 13 modules $(collect(0:A:90)) (a Baer subplane) feed all 91 engines.")
    say("\nWhat cannot be broadcast: the row of the embedding table (chosen by the token) and of the RoPE table (chosen by the position). The module of")
    t = preload_us(ROW, A, ENG["weight_GBs"]); K["preload_us"] = t; K["row_bytes"] = ROW
    say(@sprintf("class 0 sends its seven listeners their own rows, %d bytes each, one after another before slot 0: %.1f us per token.", ROW, t))
    say("Its listeners must tell it their token and position over some other path: a few bytes per token.")
end

optics() = section("optics") do say, K
    o = OPTICS
    say("Transceivers, per lane, 100G Lambda MSA: 400G-FR4 allows $(o.FR4.max_dB) dB of channel loss; 400G-ER4-30 $(o.ER4_30.min_dB) to $(o.ER4_30.max_dB) dB.")
    Es = [ElementModel(k; il_dc_dB = e, floor_dB = -35.0) for (k, e) in zip(SI["winc_kappa"], SI["winc_excess_dB"])]
    bare = maximum(selector_state(E, A; gate = false).xt_dB for E in Es); gated = maximum(selector_state(E, A).xt_dB for E in Es); K["xt_bare_dB"] = bare; K["xt_gated_dB"] = gated
    beat(x) = 200 * 10^(x / 20)
    say(@sprintf("\nSelector of an engine, 7 inputs, every laser on: light of the six others %.1f dB below the signal, which beats with it by up to %.1f %% of its power;", -bare, beat(bare)))
    say(@sprintf("  with a gate element at every input %.1f dB and %.2f %%. The levels of PAM4 are 33 %% apart: the gates are kept (13 elements per fibre instead of 6).", -gated, beat(gated)))
    say("\nWeight path: module, 1 x 8 passive splitter (7 used, 1 dB excess assumed), selector chip, receiver; 3 connections of 0.5 dB (assumed). dB:")
    say("  selector chip   split   excess   connections   selector   total   margin to 15 dB   state path (two selector chips, FR4, 4 dB)")
    for (nm, p) in pairs(PARTS)
        b = broadcast_loss(A, p; ports = 8); st = 4p.facet_dB + 8p.element_dB + 2p.pol_dB + 1.5
        say(@sprintf("  %-13s   %.2f    %.2f        %.2f         %.2f     %.2f       %+.2f            %.2f (%s)", nm, b.split, b.excess, b.connections, b.selector, b.total, o.ER4_30.max_dB - b.total, st,
            st <= o.FR4.max_dB ? "met" : "NOT met"))
        K["loss_$nm"] = b.total; K["margin_$nm"] = o.ER4_30.max_dB - b.total; K["state_$nm"] = st; K["settle_$nm"] = p.settle_us
    end
    least = 10log10(7); hot = o.ER4_30.launch_max_dBm - 2.0; K["least_passive_dB"] = 10log10(8)
    say("  silicon: one polarisation per fabric, two fabrics (polarisation diversity) included. nitride: one element for both polarisations.")
    say(@sprintf("\nWhy the splitter is passive: a tree of switches set to split 7 ways loses %.2f dB, but a wrong setting sends all of up to %.1f dBm to one receiver,", least, o.ER4_30.launch_max_dBm))
    say(@sprintf("  about %.1f dBm after 2 dB of other loss, against a damage threshold of %.1f dBm. A passive 1 x 8 splitter can never deliver more than %.1f dBm.", hot, o.ER4_30.damage_dBm, o.ER4_30.launch_max_dBm - 10log10(8)))
    say("\nTime lost to switching (slot $(round(1e6 / (ENG["tok_s"] * A); digits = 0)) us, 7 slots and one preload per token):"); slot = 1e6 / (ENG["tok_s"] * A); pre = preload_us(ROW, A, ENG["weight_GBs"])
    for (nm, p) in pairs(PARTS)
        r = A * slot / (A * (slot + p.settle_us) + pre); K["speed_$nm"] = r; say(@sprintf("  %-8s settles in %5.1f us: %.1f %% of the private-memory token rate", nm, p.settle_us, 100r))
    end
    K["speed_twin"] = A * slot / (A * slot + pre)
    say(@sprintf("  two selectors and receivers per engine, one settling while the other receives: %.1f %%", 100K["speed_twin"]))
    say("  Not counted: a receiver must lock to the clock of the new module after every slot. A standard 400G module is not built for that; a burst-mode one is needed.")
end

memory() = section("memory") do say, K
    W, S = ENG["weight_GBs"], ENG["state_GBs"]; img = TAB["image_bytes"]
    T = server_traffic(PL, A; weight_GBs = W, state_GBs = S, image_bytes = img, unicast_shards = PLAN, shards = SHARDS)
    say(@sprintf("Engine: %s, %.1f GB/s of weights, %.1f GB/s of state, 91 engines, %.0f tokens/s in all before switching losses.", ENG["name"], W, S, 91ENG["tok_s"]))
    say("Shards with the tables only in class 0 (MB): $(round.(SHARDS ./ 1e6; digits = 1))")
    say("\n  server                          modules   weight memory GB   weight reads GB/s   weights + state GB/s   module busy   7:1 selectors")
    for t in T; say(@sprintf("  %-30s    %2d         %6.1f             %6.0f               %6.0f             %3.0f %%         %s", t.name, t.modules, t.bytes / 1e9, t.weight_read, t.total, 100t.duty,
        t.name == "pool, one engine per module" ? "182 (10:1, both ends)" : t.selectors)); end
    f = max_fanout(OPTICS.ER4_30.max_dB); m = cld(91, f); K["star_fanout"] = f; K["star_modules"] = m
    say(@sprintf("  %-30s    %2d         %6.1f             %6.0f               %6.0f             100 %%         0", "fixed stars of up to $f", m, m * img / 1e9, m * W, m * W + 91S))
    K["read_factor"] = T[2].weight_read / T[3].weight_read; K["total_factor"] = T[2].total / T[3].total; K["pooled_GB"] = T[3].bytes / 1e9; K["star_GB"] = T[4].bytes / 1e9
    K["saving"] = T[1].bytes / T[3].bytes; K["reads_GBs"] = T[3].weight_read; K["reads_unicast_GBs"] = T[2].weight_read
    say(@sprintf("\nThe broadcast reads the weights %.0f times less (%.1f times less traffic with the state) and holds %.2f times less than private copies.", K["read_factor"], K["total_factor"], K["saving"]))
    say("The fixed stars do the same with 13 modules or fewer, no selector, no slot, no relocking. For ONE model shared by all engines the switch earns nothing.")
    say("\nWhere the same wiring needs its switch: seven models, one per class. An engine chooses its model with its own selector; every module has the same seven")
    say("possible listeners, so any choice of all engines is possible at once, and a selector moves only when demand moves (no slots).")
    act = 1 - (1 - 1 / A)^A; K["models_GB"] = 91img / 1e9; K["models_private_GB"] = 7 * 91img / 1e9; K["models_active"] = act
    say(@sprintf("  weight memory %.0f GB; private memories able to run any of the seven: %.0f GB. Modules with a listener when engines choose at random: %.0f %%, so", K["models_GB"], K["models_private_GB"], 100act))
    say(@sprintf("  %.0f GB/s of weight reads instead of %.0f; when all choose one model, %.0f.", 91act * W, 91W, 13W))
end

summary() = begin
    S, O, M = keysof.(("schedule", "optics", "memory"))
    s = """
# Broadcast of weights on PG(2,9): summary (scripts/93_pg_broadcast.jl)
schedule     91 engines, 13 modules speak per slot, 7 fixed listeners each; checked for q = 4, 7, 9, 16
memory       weight reads $(@sprintf("%.0f", M["reads_unicast_GBs"])) -> $(@sprintf("%.0f", M["reads_GBs"])) GB/s ($(@sprintf("%.0f", M["read_factor"])) times less; $(@sprintf("%.1f", M["total_factor"])) times with the state), capacity $(@sprintf("%.2f", M["saving"])) times less than private copies ($(@sprintf("%.1f", M["pooled_GB"])) GB)
loss         silicon selector $(@sprintf("%.1f", O["loss_silicon"])) dB (margin $(@sprintf("%.1f", O["margin_silicon"]))), nitride $(@sprintf("%.1f", O["loss_nitride"])) dB (margin $(@sprintf("%.1f", O["margin_nitride"]))), limit 15 dB (400G-ER4-30); 1 dB splitter excess and 0.5 dB connections assumed
state path   silicon $(@sprintf("%.1f", O["state_silicon"])) dB, nitride $(@sprintf("%.1f", O["state_nitride"])) dB, limit 4 dB (400G-FR4)
crosstalk    $(@sprintf("%.1f", O["xt_bare_dB"])) dB without, $(@sprintf("%.1f", O["xt_gated_dB"])) dB with a gate at every selector input
token rate   $(@sprintf("%.0f", 100O["speed_silicon"])) % (silicon), $(@sprintf("%.0f", 100O["speed_nitride"])) % (nitride), $(@sprintf("%.1f", 100O["speed_twin"])) % with two receivers per engine
baseline     13 fixed stars without a switch need the same memory and the same reads; $(M["star_modules"]) stars of up to $(M["star_fanout"]) engines fit the 15 dB
use          seven models, any engine on any model: $(@sprintf("%.0f", M["models_GB"])) GB against $(@sprintf("%.0f", M["models_private_GB"])) GB; there the switch is needed and moves rarely
weak points  a dead module stops $(S["lost"]) of its 7 engines; receivers must relock every slot (burst mode); lockstep of all engines
"""
    write(joinpath(OUT, "summary.txt"), s); println(s)
end
const SECTIONS = (; schedule, optics, memory, summary); what = isempty(ARGS) ? "all" : ARGS[1]
what == "all" ? foreach(f -> f(), SECTIONS) : SECTIONS[Symbol(what)]()
