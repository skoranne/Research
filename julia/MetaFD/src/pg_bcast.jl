# PGBCAST: weights sent by light from one memory module to several LLM engines at once, on the plane of src/pg_llm.jl.
# Add-on file (not part of the MetaFD module):
#     include("../src/pgocs.jl"); include("../src/pg_llm.jl"); include("../src/pg_bcast.jl"); using .PGOCS, .PGLLM, .PGBCAST
#
# All engines of a server run the same step program, so they read the same weight words at the same time. Then one read can feed many.
# On PG(2,q) with a = shard modulus, D the difference set and d_r in D with d_r = r (mod a) (the shifts of PGLLM.tdma_shifts):
#   slot t:  engine k listens to module k + d_{(t - k) mod a}, whose class is t: every engine reads shard t.
#   Module p is heard by the engines p - d_r, r = 0 .. a-1: one engine of every class mod a, the same `a` engines in every slot.
# So in a slot n/a modules (for a square q a Baer subplane) feed all n engines, a each, instead of n modules feeding one each, and the splitter
# at a module is a fixed 1 x a: only the engine end switches. The same wiring has a second use: let class c hold the whole model c instead of
# shard c. Every engine reaches every model through its own selector, whatever the other engines chose.
module PGBCAST
using ..PGOCS, ..PGLLM
import ..PGOCS: clog2, tree_gain, ElementModel, Plane

export broadcast_attachment, module_listeners, broadcast_check, class_module, lost_engines, SELECTOR, OPTICS, broadcast_loss, max_fanout, selector_state,
       server_traffic, preload_us, stream_shards

"Module that engine k hears for class c (shard or model): k + d_r with r = (c - k) mod a."
class_module(P::Plane, shifts, k::Integer, c::Integer) = mod(k + shifts[mod(c - k, length(shifts))+1], P.n)
"Module of every engine in slot t."
broadcast_attachment(P::Plane, shifts, t::Integer) = [class_module(P, shifts, k, t) for k in 0:P.n-1]
"Engines wired to the splitter of module p; the same in every slot."
module_listeners(P::Plane, shifts, p::Integer) = sort!([mod(p - d, P.n) for d in shifts])

"""
    broadcast_check(P, shifts) -> Bool

True iff for every class c: every engine hears a module of class c on its own line, only modules of class c speak, each of them to exactly
its `a` fixed listeners.
"""
function broadcast_check(P::Plane, shifts)
    n = P.n; a = length(shifts); n % a == 0 || return false
    for c in 0:a-1
        att = broadcast_attachment(P, shifts, c)
        all(mod(att[k+1], a) == c && mod(att[k+1] - k, n) in P.D for k in 0:n-1) || return false
        for p in c:a:n-1
            [k for k in 0:n-1 if att[k+1] == p] == module_listeners(P, shifts, p) && length(module_listeners(P, shifts, p)) == a || return false
        end
    end
    true
end

"Engines that have no other module of the same class on their line when module p is dead."
lost_engines(P::Plane, shifts, p::Integer) =
    [k for k in module_listeners(P, shifts, p) if count(d -> mod(k + d, length(shifts)) == mod(p, length(shifts)), P.D) == 1]

# ---------------------------------------------------------------- light
"""Limits of the two transceivers, per lane, from the 100G Lambda MSA specifications (400G-FR4 rev 2.0, 400G-ER4-30 rev 1.0, tables 2-3 to 2-5):
channel loss (dB) allowed, least loss that keeps the receiver in range, largest average launch power and receiver damage threshold (dBm)."""
const OPTICS = (FR4 = (max_dB = 4.0, min_dB = 0.0, launch_max_dBm = 3.5, damage_dBm = 4.5),
                ER4_30 = (max_dB = 15.0, min_dB = 9.0, launch_max_dBm = 5.6, damage_dBm = -2.4))

"""Selector chips: loss per facet and per element (dB), extra loss for light of unknown polarisation (dB), settling time (us)."""
SELECTOR(; facet_dB, element_dB, pol_dB, settle_us) = (; facet_dB, element_dB, pol_dB, settle_us)

"""
    broadcast_loss(fanout, sel; ports, inputs, gate, excess_dB, connections, connection_dB) -> NamedTuple (dB)

Module -> fixed splitter (`ports` >= fanout equal outputs) -> fibre -> selector chip of the engine (`inputs` leaves) -> receiver. `sel = nothing`:
no selector.
"""
function broadcast_loss(fanout::Integer, sel; ports::Integer = fanout, inputs::Integer = fanout, gate::Bool = true, excess_dB = 1.0, connections::Integer = 3, connection_dB = 0.5)
    ports >= fanout || throw(ArgumentError("the splitter has fewer ports than listeners"))
    split = 10log10(ports); s = sel === nothing ? 0.0 : 2sel.facet_dB + (clog2(inputs) + gate) * sel.element_dB + sel.pol_dB
    (split = split, excess = float(excess_dB), connections = connections * connection_dB, selector = s, total = split + excess_dB + connections * connection_dB + s)
end

"Largest number of listeners of one fixed splitter within a channel loss of max_dB, without a selector."
max_fanout(max_dB; excess_dB = 1.0, connections = 2, connection_dB = 0.5) = floor(Int, 10^((max_dB - excess_dB - connections * connection_dB) / 10) + 1e-9)

"""
    selector_state(E, inputs; gate = true) -> worst (own light, sum of the other inputs / own light) in dB

A selector tree that all `inputs` leaves reach with equal power: every module keeps its laser on, since a laser cannot be started inside a slot.
`gate`: one more element at every input, closed unless the input is selected; without it the neighbour of the selected leaf leaks through one
element only, and light of the same wavelength from another laser beats with the signal.
"""
function selector_state(E::ElementModel, inputs::Integer; gate::Bool = true)
    d = clog2(inputs); own = Float64[]; x = Float64[]
    for s in 0:inputs-1
        g = [tree_gain(E, d, s, l) * (gate ? (l == s ? E.t[2] : E.leak[1]) : 1.0) for l in 0:inputs-1]; push!(own, g[s+1]); push!(x, (sum(g) - g[s+1]) / g[s+1])
    end
    (il_dB = -10log10(minimum(own)), xt_dB = 10log10(maximum(x)))
end

# ---------------------------------------------------------------- memory
"""
    stream_shards(shard_bytes, table_bytes, tables_in) -> bytes per shard with the look-up tables in shard 0 only

Embedding and position tables are read by token and by position: the words differ from engine to engine and cannot be broadcast. The module of
class 0 sends each listener its own rows before slot 0 (`preload_us`), the engine keeps them for the token, and no other shard needs a table.
`tables_in[s+1]` = bytes of tables inside shard s of the plan.
"""
function stream_shards(shard_bytes, table_bytes::Integer, tables_in)
    s = Int.(shard_bytes) .- Int.(tables_in); all(>=(0), s) || throw(ArgumentError("a shard is smaller than the tables said to be in it"))
    s[1] += table_bytes; s
end
"Time (us) for one module to send `a` listeners their own rows one after another."
preload_us(row_bytes, a::Integer, GBs) = a * row_bytes / (GBs * 1e3)

"""
    server_traffic(P, a; weight_GBs, state_GBs, image_bytes, unicast_shards, shards) -> Vector of NamedTuple

Four ways to give n engines their weights: private copies; the pool that serves one engine per module (PGLLM); the broadcast on the plane; and fixed stars,
n/a modules with the whole image and no switch. Read traffic (GB/s) is what the memory chips deliver.
"""
function server_traffic(P::Plane, a::Integer; weight_GBs, state_GBs, image_bytes, unicast_shards, shards)
    n = P.n; m = n ÷ a; st = n * state_GBs
    [(name = "private copies", modules = n, bytes = n * image_bytes, weight_read = n * weight_GBs, total = n * weight_GBs + st, duty = 1.0, selectors = 0),
     (name = "pool, one engine per module", modules = n, bytes = sum(Int(unicast_shards[mod(p, a)+1]) for p in 0:n-1), weight_read = n * weight_GBs, total = n * weight_GBs + st, duty = 1.0, selectors = 2n),
     (name = "broadcast on the plane", modules = n, bytes = sum(Int(shards[mod(p, a)+1]) for p in 0:n-1), weight_read = m * weight_GBs, total = m * weight_GBs + st, duty = 1 / a, selectors = n),
     (name = "fixed stars, no switch", modules = m, bytes = m * image_bytes, weight_read = m * weight_GBs, total = m * weight_GBs + st, duty = 1.0, selectors = 0)]
end
end # module
