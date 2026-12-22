# PGLLM: an LLM server whose engines and memory are joined by the incidence switch of a projective plane.
# Add-on file (not part of the MetaFD module); needs src/pgocs.jl:
#     include("../src/pgocs.jl"); include("../src/pg_llm.jl"); using .PGOCS, .PGLLM
#
# This is the machine of Dhillon, Karmarkar and Ramakrishnan with its original roles:
#   memory module = point      holds one shard of the model weights, and the state of some sessions
#   processor     = line       an LLM engine whose weight memory and state memory are outside the chip
#   switch                     a 1 x (q+1) optical selector tree at each end of every engine-memory link
# Facts used (all checked by `schedule_check` and the tests):
#   * two engines share exactly one memory module; two memory modules share exactly one engine;
#   * if a divides n and the difference set D is onto Z_a, the points with a given residue mod a meet every line, so
#     one shard per residue class puts every shard within reach of every engine; for a square order q the classes
#     mod a = q - sqrt(q) + 1 are Baer subplanes (the largest such a);
#   * with d_t in D, d_t = t (mod a), the connection pattern C_{d_t} = { engine k <-> module k + d_t } is one of the
#     conflict-free patterns of the 1991 paper: a perfect matching. Used as time slot t it gives engine k the shard
#     (k + t) mod a, so in a frame of a slots every engine reads the whole model and every memory module serves
#     exactly one engine in every slot.
module PGLLM
using Printf
using ..PGOCS
import ..PGOCS: clog2

export shard_moduli, tdma_shifts, schedule_check, slot_attachment, handoff_module, llm_server_design, any_to_any_alternative,
       design_server, SERVER_SPEC_FORMAT, SERVER_DESIGN_FORMAT

const SERVER_SPEC_FORMAT = "pg-llm-server-spec/1"
const SERVER_DESIGN_FORMAT = "pg-llm-server/1"

"Divisors a > 1 of n for which every line meets every residue class mod a (D is onto Z_a), ascending."
function shard_moduli(P::Plane)
    [a for a in 2:P.n if P.n % a == 0 && length(unique(mod.(P.D, a))) == a]
end

"One difference d_t = t (mod a) per slot t = 0..a-1 (the smallest in D); needs `a in shard_moduli(P)`."
function tdma_shifts(P::Plane, a::Integer)
    a in shard_moduli(P) || throw(ArgumentError("a = $a is not a shard modulus of PG(2,$(P.q)): $(shard_moduli(P))"))
    [minimum(d for d in P.D if mod(d, a) == t) for t in 0:a-1]
end

"Memory module of every engine in slot t: `attach[k+1] = k + d_t`."
slot_attachment(P::Plane, shifts::AbstractVector{<:Integer}, t::Integer) = [mod(k + shifts[t+1], P.n) for k in 0:P.n-1]

"""
    schedule_check(P, a, shifts) -> Bool

True iff in every slot the engines are matched one-to-one to incident memory modules, and over the frame every
engine meets every residue class (shard) exactly once.
"""
function schedule_check(P::Plane, a::Integer, shifts::AbstractVector{<:Integer})
    n = P.n; length(shifts) == a || return false
    for t in 0:a-1
        att = slot_attachment(P, shifts, t)
        sort(att) == collect(0:n-1) || return false                              # a perfect matching
        all(mod(att[k+1] - k, n) in P.D for k in 0:n-1) || return false          # along incidences only
    end
    all(sort([mod(slot_attachment(P, shifts, t)[k+1], a) for t in 0:a-1]) == collect(0:a-1) for k in 0:n-1)
end

"The memory module two engines have in common: the place for state that moves between them without a copy."
handoff_module(P::Plane, k1::Integer, k2::Integer) = point_on(P, k1, k2)

"""
    llm_server_design(q; engine, fibre_gbps = 400, elements = nothing, t_switch_us = 20, a = nothing) -> NamedTuple

Size the server on PG(2,q). `engine` is a NamedTuple with `name`, `weight_bytes` (model weights as stored),
`weight_GBs` and `state_GBs` (traffic of the weight stream and of the state memory at the engine's token rate) and
`tok_s`. Each engine-memory link carries the weight stream on `lanes_w` fibres and the state traffic on `lanes_s`
fibres of `fibre_gbps` each. `elements` (one `ElementModel` per wavelength) gives loss and crosstalk of the selector
trees; `t_switch_us` is the settling time of a switch element. `a` (default: the largest shard modulus) is the
number of weight shards and of slots per token.
"""
function llm_server_design(q::Integer; engine, fibre_gbps::Real = 400.0, elements = nothing, t_switch_us::Real = 20.0, a = nothing,
                           image_bytes = nothing, shard_bytes = nothing)
    P = Plane(q); n = P.n; mods = shard_moduli(P)
    isempty(mods) && a === nothing && throw(ArgumentError("PG(2,$q) has no shard modulus: n = $n, D mod a is never onto"))
    a = a === nothing ? maximum(mods) : Int(a)
    shifts = tdma_shifts(P, a); schedule_check(P, a, shifts) || error("schedule check failed")
    lanes_w = cld(8 * engine.weight_GBs, fibre_gbps); lanes_s = max(cld(8 * engine.state_GBs, fibre_gbps), 1)
    lanes = Int(lanes_w + lanes_s); im = incidence_metrics(q; lanes = lanes)
    slot_us = 1e6 / (engine.tok_s * a)
    il = NaN; xt = NaN
    if elements !== nothing
        il = 0.0; xt = -Inf
        for E in elements, t in 0:a-1
            r = incidence_crosstalk(P, slot_attachment(P, shifts, t), E); il = max(il, r.il_max_dB); xt = max(xt, r.worst_dB)
        end
    end
    W = engine.weight_bytes
    # Stored memory. Without a shard plan: `a` equal shards of the weights. With one (`shard_bytes[s+1]` = bytes of shard s as the
    # engine's own program reads it, tables included): module p holds shard p mod a, whatever its size.
    weight_bytes_dedicated = n * W; weight_bytes_pooled = n * cld(W, a); module_bytes = cld(W, a); saving = a
    if shard_bytes !== nothing
        length(shard_bytes) == a || throw(ArgumentError("shard_bytes must have one entry per shard ($(a)), got $(length(shard_bytes))"))
        img = image_bytes === nothing ? W : Int(image_bytes)
        weight_bytes_dedicated = n * img; weight_bytes_pooled = sum(Int(shard_bytes[mod(p, a)+1]) for p in 0:n-1)
        module_bytes = Int(maximum(shard_bytes)); saving = weight_bytes_dedicated / weight_bytes_pooled
    end
    (q = q, engines = n, memory_modules = n, links_per_engine = q + 1, shards = a, shifts = shifts, shard_moduli = mods,
     spare_links_per_engine = q + 1 - a, lanes_weight = Int(lanes_w), lanes_state = Int(lanes_s), fibres = im.fibres,
     switch_elements = im.elements, stages = im.stages, switch_il_dB = il, crosstalk_dB = xt,
     slot_us = slot_us, guard_fraction = t_switch_us / slot_us, tokens_per_s_total = n * engine.tok_s,
     weight_bytes_dedicated = weight_bytes_dedicated, weight_bytes_pooled = weight_bytes_pooled, weight_copies_dedicated = n,
     weight_copies_pooled = n / a, saving_factor = saving, module_bytes = module_bytes, module_GBs = engine.weight_GBs,
     server_weight_GBs = n * engine.weight_GBs, diameter_engine_to_engine = 2, nodes = 2n, bipartite_moore = im.bipartite_moore)
end

"""
    any_to_any_alternative(d; il_dB, t_switch_us) -> NamedTuple

The same server with a general any-to-any optical circuit switch between engines and memory modules (one port per
fibre on each side) instead of the incidence switch: its port count, loss, and the fraction of a slot lost to
switching.
"""
function any_to_any_alternative(d; il_dB::Real, t_switch_us::Real)
    lanes = d.lanes_weight + d.lanes_state
    (ports = d.engines * lanes, il_dB = il_dB, guard_fraction = t_switch_us / d.slot_us, usable = t_switch_us < d.slot_us)
end

"""
    design_server(spec) -> ordered Vector of `String => value` pairs (JSON-ready; `OCSCAD.json_string` writes it)

Design an LLM server from a `pg-llm-server-spec/1` object:
  "engine":     {"name", "weight_bytes", "weight_GBs", "state_GBs", "tok_s"}
  "q":          a prime power with a shard modulus, or "auto" (the largest saving among "q_candidates" whose
                switching time stays within "targets.guard_fraction" of a slot)
  "fibre_gbps": capacity of one fibre (default 400)
  "technology": {"coupler_kappa", "coupler_excess_dB" (per wavelength), "element_floor_dB", "t_switch_us", "p_pi_mW"}
  "targets":    {"switch_il_dB", "crosstalk_dB", "guard_fraction"}
The design lists the plane, the schedule, the netlist (links of every engine, shard of every memory module), the
loss, crosstalk and heater power of the switch, the memory saved and the verdict on each target.
"""
function design_server(spec::AbstractDict)
    get(spec, "format", "") == SERVER_SPEC_FORMAT || throw(ArgumentError("specification format must be \"$SERVER_SPEC_FORMAT\""))
    haskey(spec, "engine") || throw(ArgumentError("specification needs \"engine\""))
    e = spec["engine"]
    for k in ("weight_bytes", "weight_GBs", "state_GBs", "tok_s")
        (haskey(e, k) && e[k] isa Real && e[k] > 0) || throw(ArgumentError("engine.$k must be a positive number"))
    end
    eng = (name = String(get(e, "name", "engine")), weight_bytes = Int(e["weight_bytes"]), weight_GBs = Float64(e["weight_GBs"]),
           state_GBs = Float64(e["state_GBs"]), tok_s = Float64(e["tok_s"]))
    tech = get(spec, "technology", Dict{String,Any}()); targ = get(spec, "targets", Dict{String,Any}())
    for k in keys(tech)
        k in ("coupler_kappa", "coupler_excess_dB", "element_floor_dB", "t_switch_us", "p_pi_mW") || throw(ArgumentError("technology: unknown key \"$k\""))
    end
    Es = nothing
    if haskey(tech, "coupler_kappa")
        ks = Float64.(tech["coupler_kappa"]); ex = Float64.(get(tech, "coupler_excess_dB", zeros(length(ks))))
        length(ex) == length(ks) || throw(ArgumentError("technology.coupler_excess_dB must have one value per coupler_kappa"))
        Es = [ElementModel(k; il_dc_dB = x, floor_dB = Float64(get(tech, "element_floor_dB", -35.0))) for (k, x) in zip(ks, ex)]
    end
    ts = Float64(get(tech, "t_switch_us", 20.0)); fib = Float64(get(spec, "fibre_gbps", 400.0)); gmax = Float64(get(targ, "guard_fraction", 0.1))
    plans = get(e, "shard_bytes", nothing); img = get(e, "image_bytes", nothing)            # optional: {"7": [bytes of shard 0, ...], ...}
    plans === nothing || plans isa AbstractDict || throw(ArgumentError("engine.shard_bytes must be an object keyed by the number of shards"))
    qv = get(spec, "q", "auto"); best = nothing
    cand = qv == "auto" ? Int.(get(spec, "q_candidates", Any[4, 7, 9, 13, 16])) : [Int(qv)]
    for q in cand
        aq = maximum(shard_moduli(Plane(q)); init = 0)
        sb = plans === nothing ? nothing : get(plans, string(aq), nothing)
        d = llm_server_design(q; engine = eng, fibre_gbps = fib, elements = Es, t_switch_us = ts, image_bytes = img, shard_bytes = sb)
        ok = d.guard_fraction <= gmax
        key = (ok, d.saving_factor, -d.engines)                       # within the guard target first, then the saving, then the smaller server
        (best === nothing || key > best[1]) && (best = (key, d))
    end
    d = best[2]; P = Plane(d.q); n = P.n; a = d.shards
    r4(x) = round(Float64(x); digits = 4)
    o(ps::Pair...) = Pair{String,Any}[String(k) => v for (k, v) in ps]
    pw = haskey(tech, "p_pi_mW") ? 2 * maximum(count_ones(r) for r in 0:d.q) * Float64(tech["p_pi_mW"]) : nothing
    verdict = Any[]
    haskey(targ, "switch_il_dB") && push!(verdict, o("target" => "switch_il_dB", "limit" => targ["switch_il_dB"], "value" => isnan(d.switch_il_dB) ? nothing : r4(d.switch_il_dB),
                                                     "met" => !isnan(d.switch_il_dB) && d.switch_il_dB <= targ["switch_il_dB"]))
    haskey(targ, "crosstalk_dB") && push!(verdict, o("target" => "crosstalk_dB", "limit" => targ["crosstalk_dB"], "value" => isnan(d.crosstalk_dB) ? nothing : r4(d.crosstalk_dB),
                                                     "met" => !isnan(d.crosstalk_dB) && d.crosstalk_dB <= targ["crosstalk_dB"]))
    haskey(targ, "guard_fraction") && push!(verdict, o("target" => "guard_fraction", "limit" => gmax, "value" => r4(d.guard_fraction), "met" => d.guard_fraction <= gmax))
    o("format" => SERVER_DESIGN_FORMAT, "name" => String(get(spec, "name", "llm-server")), "engine" => o("name" => eng.name, "weight_bytes" => eng.weight_bytes,
          "weight_GBs" => eng.weight_GBs, "state_GBs" => eng.state_GBs, "tok_s" => eng.tok_s),
      "plane" => o("q" => d.q, "points" => n, "lines" => n, "points_per_line" => d.q + 1, "difference_set" => P.D, "torus" => torus_dims(n),
                   "shard_moduli" => d.shard_moduli),
      "server" => o("engines" => n, "memory_modules" => n, "links_per_engine" => d.q + 1, "fibres_per_link_weights" => d.lanes_weight,
                    "fibres_per_link_state" => d.lanes_state, "fibres" => d.fibres, "switch_elements" => d.switch_elements, "selector_stages" => d.stages,
                    "tokens_per_s" => r4(d.tokens_per_s_total), "engine_to_engine_hops" => 2),
      "schedule" => o("shards" => a, "slots_per_token" => a, "slot_us" => r4(d.slot_us), "shifts" => d.shifts,
                      "rule" => "slot t: engine k <-> memory module (k + shifts[t+1]) mod n; module p holds shard p mod $(a); engine k reads shard (k + t) mod $(a)",
                      "checked" => schedule_check(P, a, d.shifts)),
      "switch" => o("il_dB" => isnan(d.switch_il_dB) ? nothing : r4(d.switch_il_dB), "crosstalk_dB" => isnan(d.crosstalk_dB) ? nothing : r4(d.crosstalk_dB),
                    "t_switch_us" => ts, "guard_fraction" => r4(d.guard_fraction), "heater_mW_per_link_worst" => pw === nothing ? nothing : r4(pw)),
      "memory" => o("weight_bytes_private_copies" => d.weight_bytes_dedicated, "weight_bytes_pooled" => d.weight_bytes_pooled,
                    "saving_factor" => d.saving_factor isa Integer ? d.saving_factor : r4(d.saving_factor), "largest_module_bytes" => d.module_bytes,
                    "module_GBs" => r4(d.module_GBs), "shards_from_engine_program" => plans !== nothing && haskey(plans, string(a))),
      "netlist" => o("engines" => [o("id" => k, "modules" => points_on_line(P, k)) for k in 0:n-1],
                     "modules" => [o("id" => p, "shard" => mod(p, a), "engines" => sort(lines_through(P, p))) for p in 0:n-1],
                     "handoff_rule" => "engines k1 != k2 share exactly one memory module: (k1 + d1) mod n with (d1, d2) the pair of D whose difference is (k2 - k1) mod n"),
      "targets" => verdict, "meets_targets" => !isempty(verdict) && all(t -> t[4].second, verdict))
end

end # module
