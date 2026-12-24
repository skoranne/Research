# Seven models on one server of 91 engines, any engine on any model (src/pg_models.jl): wiring, memory reads, sessions served, time to change the
# model, and the same service without an optical switch.
#   julia --project=. scripts/94_pg_models.jl [wiring|reads|sessions|change|alternatives|summary|all]
# Inputs as scripts/93_pg_broadcast.jl (run it first: results/pg_bcast/keys_optics.toml). Writes results/pg_models/. Under a minute on a CPU.
# RTL: ~/GITHUB/bsc_julia/examples/llm/ocs_pool/run_models_pool.jl.
using Printf, TOML, Random
for f in ("pgocs.jl", "pg_llm.jl", "ocs_cad.jl", "pg_bcast.jl", "pg_models.jl"); include(joinpath(@__DIR__, "..", "src", f)); end
using .PGOCS, .PGLLM, .PGBCAST, .PGMODELS
const RES = joinpath(@__DIR__, "..", "results"); const OUT = mkpath(joinpath(RES, "pg_models"))
const ENG = OCSCAD.json_parse(read(joinpath(RES, "pg_llm", "engines.json"), String))["engines"][1]
const TAB = TOML.parsefile(joinpath(RES, "pg_bcast", "engine_tables.toml")); const OPT = TOML.parsefile(joinpath(RES, "pg_bcast", "keys_optics.toml"))
const PL = PGOCS.Plane(9); const N = PL.n; const A = 7; const WP = plane_wiring(PL, tdma_shifts(PL, A)); const WG = group_wiring(N, A)
const IMG = TAB["image_bytes"]; const TABLES = TAB["emb_bytes"] + TAB["rope_bytes"]; const STREAM = IMG - TABLES
const W = ENG["weight_GBs"]; const TOK = 1e6 / ENG["tok_s"]; const ZIPF = (z = [1 / i for i in 1:A]; z ./ sum(z))
const FIBRES = 2                                                                    # 400G fibres that carry the weight stream of one engine
function section(f, name)
    io = IOBuffer(); K = Dict{String, Any}(); f((a...) -> println(io, a...), K); s = "# $name\n" * String(take!(io))
    write(joinpath(OUT, "$name.txt"), s); open(o -> TOML.print(o, K; sorted = true), joinpath(OUT, "keys_$name.toml"), "w"); println(s)
end
keysof(n) = TOML.parsefile(joinpath(OUT, "keys_$n.toml"))
"Whole engines for shares of the load, largest remainder."
function engines_for(share; n = N)
    d = floor.(Int, n .* share); r = n .* share .- d; for i in sortperm(r; rev = true)[1:n-sum(d)]; d[i] += 1; end; d
end

wiring() = section("wiring") do say, K
    K["plane_ok"] = wiring_check(WP); K["group_ok"] = wiring_check(WG)
    say("91 engines, 91 modules, 7 models, 13 modules per model; an engine hears one module of every model, a module has 7 listeners.")
    say("  wiring on the plane PG(2,9): $(K["plane_ok"]); 13 separate groups of 7 engines and 7 modules: $(K["group_ok"]). Same parts, same loss, any choice possible.")
    share(Wi) = maximum(length(intersect(Wi[i, :], Wi[j, :])) for i in 1:N for j in i+1:N); K["shared_plane"] = share(WP); K["shared_group"] = share(WG)
    say("  modules two engines have in common, at most: plane $(K["shared_plane"]), groups $(K["shared_group"]).")
end

reads() = section("reads") do say, K
    cases = [("one model for all", [91, 0, 0, 0, 0, 0, 0]), ("equal demand", fill(13, 7)), ("Zipf demand", engines_for(ZIPF)), ("two models", [46, 45, 0, 0, 0, 0, 0])]
    say(@sprintf("A module reads its memory (%.1f GB/s) only while it has a listener. Active modules of 91:", W))
    say("  demand                 engines per model                lower bound   plane, engines chosen well   groups, chosen well   any wiring, engines at random")
    for (nm, d) in cases
        b = active_bound(d, A); p = minimum(pack(WP, d; seed = s).active for s in 1:4); g = minimum(pack(WG, d; seed = s).active for s in 1:4)
        rng = Xoshiro(7); base = reduce(vcat, fill(c - 1, d[c]) for c in 1:A); r = sum(active_modules(WP, shuffle(rng, base)) for _ in 1:400) / 400
        say(@sprintf("  %-20s   %-30s      %3d                %3d                       %3d                       %5.1f", nm, join(d, " "), b, p, g, r))
        t = replace(nm, " " => "_"); K["bound_$t"] = b; K["plane_$t"] = p; K["group_$t"] = g; K["random_$t"] = r
    end
    say("\nThe plane is the worse wiring here: engines of a full star of one model are spread over seven stars of every other model.")
    say(@sprintf("Zipf demand: %.0f GB/s of weight reads on the plane, %.0f with groups, %.0f with private memories.", K["plane_Zipf_demand"] * W, K["group_Zipf_demand"] * W, N * W))
end

sessions() = section("sessions") do say, K
    B = 0.01; eq = fill(1 / 7, 7); pool = offered_load(N, B); K["pool"] = pool
    say("One engine serves one session; a session that finds no engine is refused (Erlang's loss formula). Sessions at a time with 1 % refused:")
    say(@sprintf("  any engine, any model                                      %.1f", pool))
    for (nm, s, t) in (("equal demand", eq, "equal"), ("Zipf demand", ZIPF, "zipf"))
        f = offered_load(fill(13, 7), s, B); m, o = sized_partition(N, s, B); K["fixed_$t"] = f; K["sized_$t"] = o
        say(@sprintf("  %-13s 13 engines fixed per model               %.1f   (the pool serves %.2f times more)", nm, f, pool / f))
        say(@sprintf("  %-13s best fixed division %-19s %.1f   (%.2f times)", nm, join(m, " "), o, pool / o))
    end
end

change() = section("change") do say, K
    pre = PGBCAST.preload_us(TAB["emb_bytes"] ÷ TAB["vocabulary"] + TAB["rope_bytes"] ÷ TAB["positions"], A, W); fr = TOK + pre; K["frame_us"] = fr
    K["rate"] = TOK / fr
    say(@sprintf("No time slots: a module sends its whole model once per token (%.0f us, %.1f us of it for table rows), so the engines run at %.2f %% of the private rate.", fr, pre, 100K["rate"]))
    say("Change of model (all modules start their frames together):")
    say("                                            time (us)   share of the engine's time if every session of 200 tokens changes the model")
    rows = [("optical selector, silicon", change_us(OPT["settle_silicon"], fr), "silicon"), ("optical selector, nitride", change_us(OPT["settle_nitride"], fr), "nitride"),
        (@sprintf("reload private memory, whole image %.2f GB", IMG / 1e9), reload_us(IMG, 50.0FIBRES), "reload_all"), (@sprintf("reload private memory, stream only %.2f GB", STREAM / 1e9), reload_us(STREAM, 50.0FIBRES), "reload_stream")]
    for (nm, t, k) in rows; K[k] = t; K["lost_$k"] = lost_share(t, 200, TOK); say(@sprintf("  %-44s %9.0f   %6.2f %%", nm, t, 100K["lost_$k"])); end
    say("  Reload over the same two 400G fibres (100 GB/s, no overhead counted). Stream only: tiles, scales and gains; the engine fetches the table rows of a token (27 kB) as it needs them.")
end

alternatives() = section("alternatives") do say, K
    R, C = keysof("reads"), keysof("change"); e = OPT; pi_si = TOML.parsefile(joinpath(RES, "pg_ocs", "components.toml"))["thermal_P_pi_mW"]; z = "Zipf_demand"
    pool7 = 7IMG; rx = N * FIBRES
    T = [("private copies of all 7 models", N * pool7, N, rx * 0, 0, 0.0), ("private copy of 1, reloaded whole", N * IMG + pool7, N, rx, 0, C["reload_all"]),
        ("private stream of 1, tables shared", N * STREAM + pool7, N, rx, 0, C["reload_stream"]), ("7 receivers per engine, no optical switch", N * IMG, R["group_$z"], 7rx, 0, C["frame_us"]),
        ("optical selector, plane", N * IMG, R["plane_$z"], rx, 13rx, C["silicon"]), ("optical selector, groups of 7", N * IMG, R["group_$z"], rx, 13rx, C["silicon"]),
        ("the same, tables once per model", N * STREAM + 7TABLES, R["group_$z"], rx, 13rx, C["silicon"])]
    say("Any engine on any of seven models, Zipf demand:")
    say("                                               memory GB   weight reads GB/s   400G receivers   switch elements   change of model (us)")
    for (nm, b, act, r, el, t) in T; say(@sprintf("  %-42s    %6.0f            %6.0f             %4d              %4d            %8.0f", nm, b / 1e9, act * W, r, el, t)); end
    K["mem_private7"] = T[1][2] / 1e9; K["mem_stream"] = T[3][2] / 1e9; K["mem_plane"] = T[5][2] / 1e9; K["mem_once"] = T[7][2] / 1e9; K["rx"] = rx; K["rx7"] = 7rx
    s = 1 - R["group_$z"] / N; K["breakeven"] = s; K["heater_mW"] = 4pi_si
    say("  Reads of the shared memories hold for engines chosen well; sessions that come and go at random move them towards $(round(Int, R["random_$z"] * W)) GB/s.")
    say("\nWhat the optical selector buys:")
    say("  against 7 receivers per engine: $(6rx) receivers of 400G; that is its clear gain.")
    say(@sprintf("  against private streams that are reloaded (row 3): not memory, not time; only DRAM reads, %.0f %% fewer. It saves energy only if the light (laser share, modulator,", 100s))
    say(@sprintf("  receiver) costs less per bit than %.2f of a DRAM read: %.1f pJ/bit if DRAM takes 4 pJ/bit (assumed). A 400G module of 10 W (assumed) takes 25.", s, 4s))
    say(@sprintf("  A selector holds at most 4 heaters: %.0f mW per fibre (silicon, 2D heat conduction).", 4pi_si))
end

summary() = begin
    R, S, C, L = keysof.(("reads", "sessions", "change", "alternatives")); f(x, n = 0) = string(n == 0 ? round(Int, x) : round(x; digits = n))
    s = """
# Seven models on 91 engines: summary (scripts/94_pg_models.jl)
wiring       13 modules per model, 7 fixed listeners each; any choice of all engines works at once; on the plane and with 13 separate groups of 7
memory       $(f(L["mem_plane"])) GB against $(f(L["mem_private7"])) GB for private copies of all seven; $(f(L["mem_once"])) GB with the look-up tables once per model
token rate   $(f(100C["rate"], 1)) % of private memory (no slots); a change of model costs $(f(C["silicon"])) us (one token)
sessions     $(f(S["pool"], 1)) at 1 % refused; 13 engines fixed per model: $(f(S["fixed_equal"], 1)) at equal demand, $(f(S["fixed_zipf"], 1)) at Zipf demand; best fixed division $(f(S["sized_zipf"], 1))
reads        Zipf demand, active modules of 91: plane $(R["plane_Zipf_demand"]), groups $(R["group_Zipf_demand"]), lower bound $(R["bound_Zipf_demand"]), engines at random $(f(R["random_Zipf_demand"], 1))
baseline     private $(f(STREAM / 1e6)) MB streams reloaded over the same fibres: $(f(L["mem_stream"])) GB, $(f(C["reload_stream"])) us per change; the optical selector wins only on DRAM reads
"""
    write(joinpath(OUT, "summary.txt"), s); println(s)
end
const SECTIONS = (; wiring, reads, sessions, change, alternatives, summary); what = isempty(ARGS) ? "all" : ARGS[1]
what == "all" ? foreach(f -> f(), SECTIONS) : SECTIONS[Symbol(what)]()
