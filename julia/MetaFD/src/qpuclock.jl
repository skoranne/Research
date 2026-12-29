# QPUClock: clocked controller of the one-way photonic processor (oneway.jl). Add-on: include qpu22.jl and oneway.jl first;  using .QPUClock
#
# It runs a program as the machine would: gate by gate, choosing every phase setting from the clicks seen so far, and writes each action with its clock cycle.
#   * A lane exists only from its first link to its readout, so the size of the simulation is the number of lanes alive at one time and not the number of qubits.
#   * The state is a list of nonzero amplitudes while that is short, and a plain vector otherwise.
#   * Measurements in mid-program, resets and `if (c == v)` work: the controller reads the classical bits.
#   * `replay` runs the event list alone, without the program: node by node, from the settings and the clicks. If it finds the same readout, the control signals are complete.
#
# Every click is drawn with the probability that the tile in use (ideal or from the field simulation) gives it for the state at that moment, so shots count equally. stats.weight = product of the total
# probabilities of the click patterns that the ideal tile can give (a pattern that it cannot give shows an error, and that run is thrown away): below 1 for lost light and such patterns; for the FDTD tiles it grows by 0.2 % per link try, which is the error of their power scale and not light.
#
# Clock numbers (Clock) are assumptions, not the design of real electronics.
module QPUClock
using LinearAlgebra, Random
import ..OneWay: OneWay, Tiles, ideal_tiles, euler, grid_round, apply1!, applyd!
export Clock, guarded, boosted_guarded, Noise, leaf_link, Op, Plan, plan, run_clocked, Event, replay, check_events, write_events, read_events, write_tsv, read_tsv, EVENT_NAMES, live_width, exec_order

include("qpuleaf.jl")
# ------------------------------------------------------------------ keys: one bit per live lane
struct Key{W}; w::NTuple{W,UInt64}; end
const Wide = Union{UInt64,UInt128}
kzero(::Type{T}) where {T<:Wide} = zero(T)
kzero(::Type{Key{W}}) where {W} = Key{W}(ntuple(_ -> UInt64(0), W))
bit(k::Wide, i) = (k >> i) & 1 == 1
bit(k::Key, i) = (k.w[(i>>6)+1] >> (i & 63)) & 1 == 1
flip(k::T, i) where {T<:Wide} = k ⊻ (one(T) << i)
flip(k::Key{W}, i) where {W} = Key{W}(Base.setindex(k.w, k.w[(i>>6)+1] ⊻ (UInt64(1) << (i & 63)), (i >> 6) + 1))
keytype_for(n) = n <= 64 ? UInt64 : n <= 128 ? UInt128 : Key{cld(n, 64)}

const MAX_DENSE = 26                # lanes in a plain vector (1 GB)
const MAX_TERMS = 1 << 22           # nonzero amplitudes in the list
struct TooEntangled <: Exception; lanes::Int; terms::Int; end
Base.showerror(io::IO, e::TooEntangled) = print(io, "too entangled: $(e.lanes) lanes alive with $(e.terms) nonzero amplitudes")

"State of the live lanes. slot[q] = bit position of lane q, -1 when it is not alive."
mutable struct Live{K}
    slot::Vector{Int}
    free::Vector{Bool}              # free bit positions of the list form
    keys::Vector{K}
    amps::Vector{ComplexF64}
    psi::Union{Nothing,Vector{ComplexF64}}      # plain form: positions 0 .. L-1 without gaps
    L::Int
    peak::Int
    cut::Float64                    # terms of the list with a smaller probability are left out ..
    dropped::Float64                # .. and this is their sum
end
Live(n; cut = 1e-26) = (K = keytype_for(n); Live{K}(fill(-1, n), fill(true, n), K[kzero(K)], ComplexF64[1], nothing, 0, 0, cut, 0.0))

function to_plain!(s::Live)
    order = sort!([(p, q) for (q, p) in enumerate(s.slot) if p >= 0]); psi = zeros(ComplexF64, 1 << s.L)
    for (k, a) in zip(s.keys, s.amps)
        i = 0; for (j, (p, _)) in enumerate(order); bit(k, p) && (i |= 1 << (j - 1)); end
        psi[i+1] = a
    end
    for (j, (_, q)) in enumerate(order); s.slot[q] = j - 1; end
    s.psi = psi; empty!(s.keys); empty!(s.amps); s
end
function to_list!(s::Live{K}) where {K}
    empty!(s.keys); empty!(s.amps)
    for i in eachindex(s.psi)
        a = s.psi[i]; if abs2(a) < s.cut; s.dropped += abs2(a); continue; end
        k = kzero(K); for p in 0:s.L-1; ((i - 1) >> p) & 1 == 1 && (k = flip(k, p)); end
        push!(s.keys, k); push!(s.amps, a)
    end
    s.psi = nothing; fill!(s.free, true); for p in s.slot; p >= 0 && (s.free[p+1] = false); end
    s
end
"Choose the cheaper form."
function settle!(s::Live)
    if s.psi === nothing
        length(s.keys) > MAX_TERMS && throw(TooEntangled(s.L, length(s.keys)))
        3 <= s.L <= MAX_DENSE && length(s.keys) * 8 > 1 << s.L && to_plain!(s)
    elseif s.L >= 14
        n = count(a -> abs2(a) >= s.cut, s.psi); n * 64 < 1 << s.L && to_list!(s)
    end
    s
end
"Bring lane q to life in the product state (v0, v1)."
function add!(s::Live, q, v0, v1)
    if s.psi !== nothing && s.L == MAX_DENSE
        n = count(a -> abs2(a) >= s.cut, s.psi); n * 2 > MAX_TERMS && throw(TooEntangled(s.L + 1, 2n)); to_list!(s)
    end
    if s.psi === nothing
        p = findfirst(s.free) - 1; s.free[p+1] = false; n = length(s.keys)
        if abs2(v0) < 1e-26
            s.keys .= flip.(s.keys, p); s.amps .*= v1
        else
            if abs2(v1) >= 1e-26; append!(s.keys, [flip(s.keys[i], p) for i in 1:n]); append!(s.amps, [s.amps[i] * v1 for i in 1:n]); end
            for i in 1:n; s.amps[i] *= v0; end
        end
    else
        p = s.L; s.psi = vcat(s.psi .* v0, s.psi .* v1)
    end
    s.slot[q] = p; s.L += 1; s.peak = max(s.peak, s.L); settle!(s)
end
function one!(s::Live{K}, q, U) where {K}
    p = s.slot[q]; s.psi === nothing || (apply1!(s.psi, p + 1, U); return s)
    if abs2(U[1, 2]) + abs2(U[2, 1]) < 1e-26
        for i in eachindex(s.keys); s.amps[i] *= bit(s.keys[i], p) ? U[2, 2] : U[1, 1]; end; return s
    elseif abs2(U[1, 1]) + abs2(U[2, 2]) < 1e-26
        for i in eachindex(s.keys); b = bit(s.keys[i], p); s.amps[i] *= b ? U[1, 2] : U[2, 1]; s.keys[i] = flip(s.keys[i], p); end; return s
    end
    at = Dict{K,Int}(); sizehint!(at, length(s.keys)); ks = K[]; lo = ComplexF64[]; hi = ComplexF64[]
    for i in eachindex(s.keys)
        k = s.keys[i]; b = bit(k, p); k0 = b ? flip(k, p) : k; j = get!(at, k0, length(ks) + 1)
        if j > length(ks); push!(ks, k0); push!(lo, 0); push!(hi, 0); end
        b ? (hi[j] = s.amps[i]) : (lo[j] = s.amps[i])
    end
    empty!(s.keys); empty!(s.amps)
    for j in eachindex(ks)
        a = U[1, 1] * lo[j] + U[1, 2] * hi[j]; b = U[2, 1] * lo[j] + U[2, 2] * hi[j]
        abs2(a) >= s.cut ? (push!(s.keys, ks[j]); push!(s.amps, a)) : (s.dropped += abs2(a)); abs2(b) >= s.cut ? (push!(s.keys, flip(ks[j], p)); push!(s.amps, b)) : (s.dropped += abs2(b))
    end
    settle!(s)
end
"Diagonal operator E[a, b] on lanes q and r."
function two!(s::Live, q, r, E)
    p, o = s.slot[q], s.slot[r]
    if s.psi === nothing; for i in eachindex(s.keys); s.amps[i] *= E[bit(s.keys[i], p)+1, bit(s.keys[i], o)+1]; end; else; applyd!(s.psi, p + 1, o + 1, E); end
    s
end
norm2(s::Live) = s.psi === nothing ? sum(abs2, s.amps) : sum(abs2, s.psi)
"Scale to norm 1; returns the norm squared found."
function unit!(s::Live); w = norm2(s); f = 1 / sqrt(w); s.psi === nothing ? (s.amps .*= f) : (s.psi .*= f); w; end
"Read lane q in the 0/1 basis and remove it. draw(p1) -> outcome. Returns (outcome, its probability)."
function take!(s::Live, q, draw)
    p = s.slot[q]; tot = norm2(s)
    if s.psi === nothing
        w1 = sum((abs2(a) for (k, a) in zip(s.keys, s.amps) if bit(k, p)); init = 0.0) / tot; b = draw(w1); pr = b == 1 ? w1 : 1 - w1; pr > 1e-14 || return (b, 0.0)
        keep = [i for i in eachindex(s.keys) if bit(s.keys[i], p) == (b == 1)]
        s.keys = b == 1 ? [flip(s.keys[i], p) for i in keep] : s.keys[keep]; s.amps = s.amps[keep]; s.free[p+1] = true
    else
        d = 1 << p; w1 = 0.0; for i in 0:length(s.psi)-1; (i >> p) & 1 == 1 && (w1 += abs2(s.psi[i+1])); end; w1 /= tot; b = draw(w1); pr = b == 1 ? w1 : 1 - w1; pr > 1e-14 || return (b, 0.0)
        h = Vector{ComplexF64}(undef, length(s.psi) >> 1); for i in 0:length(h)-1; h[i+1] = s.psi[(((i >> p) << (p + 1)) | (i & (d - 1)) | (b << p))+1]; end
        s.psi = h; for o in eachindex(s.slot); s.slot[o] > p && (s.slot[o] -= 1); end
    end
    s.slot[q] = -1; s.L -= 1; unit!(s); settle!(s); (b, pr)
end

# ------------------------------------------------------------------ programs
"""One operation: :u (2 x 2 matrix U on q), :cz (q, r), :measure (q into classical bits `cb`), :reset (q). Qubits and classical bits count from 1. `cond` = classical bits that must read `val` (first bit lowest), empty = always.
`id` numbers the measurements and resets of the program in its own order."""
struct Op; kind::Symbol; U::Matrix{ComplexF64}; q::Int; r::Int; cb::Int; cond::Vector{Int}; val::BigInt; id::Int; end
const I2 = ComplexF64[1 0; 0 1]
Op(kind, q; U = I2, r = 0, cb = 0, cond = Int[], val = 0, id = 0) = Op(kind, U, q, r, cb, cond, BigInt(val), id)
"Operations in the order of execution: every operation that is ready and needs no second lane first, then the controlled sign that keeps the fewest lanes alive. ends[k] = lanes whose last operation is k.
flush[k] = lanes whose waiting one-qubit gate is complete after k, because a controlled sign, a measurement or a reset comes next: the machine carries it out at once (this also keeps the lane out of a superposition it does not need)."
struct Plan; n::Int; nc::Int; ops::Vector{Op}; ends::Vector{Vector{Int}}; flush::Vector{Vector{Int}}; idle::Vector{Int}; dynamic::Bool; end
"""exec_order(n, nc, qs, cs) -> (order, ends) for operations k on qubits qs[k] and classical bits cs[k] (both from 1). Operations that share a qubit or a classical bit keep their order; the others may change places.
ends[j] = qubits whose last operation is the j-th executed."""
function exec_order(n, nc, qs, cs; reorder = true)
    res = [unique(vcat(q, n .+ c)) for (q, c) in zip(qs, cs)]; queue = [Int[] for _ in 1:n+nc]; for (k, r) in enumerate(res), c in r; push!(queue[c], k); end
    left = [count(k -> length(qs[k]) > 1, queue[q]) for q in 1:n]; head = ones(Int, n + nc); out = Int[]; alive = falses(n)      # left: operations on several qubits still to come
    if reorder
        todo = Int[]; pool = Int[]; queued = falses(length(qs)); ready(k) = all(c -> queue[c][head[c]] == k, res[k])
        look(c) = head[c] <= length(queue[c]) && (k = queue[c][head[c]]; !queued[k] && ready(k) && (queued[k] = true; push!(length(qs[k]) > 1 ? pool : todo, k)))
        foreach(look, 1:n+nc); cost(k) = (sum(q -> (!alive[q]) - (left[q] == 1), qs[k]), k)
        while !isempty(todo) || !isempty(pool)
            if !isempty(todo); k = popfirst!(todo)
            else; i = argmin([cost(k) for k in pool]); k = pool[i]; deleteat!(pool, i); for q in qs[k]; left[q] -= 1; alive[q] = left[q] > 0; end; end
            push!(out, k); for c in res[k]; head[c] += 1; end; foreach(look, res[k])
        end
        length(out) == length(qs) || error("exec_order: $(length(qs) - length(out)) operations never became ready")
    else; append!(out, eachindex(qs)); end
    fin = zeros(Int, n); for (j, k) in enumerate(out), q in qs[k]; fin[q] = j; end
    ends = [Int[] for _ in out]; for q in 1:n; fin[q] > 0 && push!(ends[fin[q]], q); end; (order = out, ends = ends, idle = findall(==(0), fin))
end
function plan(n, nc, ops::Vector{Op}; reorder = true)
    qs = [o.r > 0 ? [o.q, o.r] : [o.q] for o in ops]; cs = [o.cb > 0 ? vcat(o.cb, o.cond) : o.cond for o in ops]; h = exec_order(n, nc, qs, cs; reorder)
    seen = falses(n); dyn = false; for o in ops, q in (o.q, o.r); q == 0 && continue; seen[q] && (dyn = true); o.kind === :measure && (seen[q] = true); (!isempty(o.cond) || o.kind === :reset) && (dyn = true); end      # something happens after a measurement
    ops = ops[h.order]; fl = [Int[] for _ in ops]; next = fill(:end, n); for k in length(ops):-1:1, q in (ops[k].q, ops[k].r); q == 0 && continue; next[q] in (:cz, :measure, :reset) && push!(fl[k], q); next[q] = ops[k].kind; end
    Plan(n, nc, ops, h.ends, fl, h.idle, dyn)
end

# ------------------------------------------------------------------ clock and events
"""Assumed hardware numbers, in cycles unless noted. detect: photon at the detector to a decision in the controller. settle: new phase to a stable phase section. route: switches that bring a stored photon to a tile.
spare: a link that needs more tries than this has failed, and with it the run (stats.ok).
links, reads: number of link and read tiles (a link tile takes a new pair every cycle; a read tile is busy while its phase settles). spare: photons kept in a node for each link.
leaf: 0 = first design (each try spends photons of the node itself); m > 0 = guarded leaves of m photons (qpuleaf.jl), `spare` of them for each link and all tried at once."""
Base.@kwdef struct Clock; MHz::Float64 = 1000.0; detect::Int = 4; settle::Int = 3; route::Int = 1; links::Int = 8; reads::Int = 8; spare::Int = 10; leaf::Int = 0; boosted::Bool = false; merges::Int = 0; end
"The design for real photons: 6 leaves of 3 photons for each link."
guarded(; spare = 6, leaf = 3, kw...) = Clock(; spare, leaf, kw...)
"Upgraded PRAMATRA design: Grice 75%-success boosted fusion (requires PNR detection). Default `merges = spare` (5 merges/link end) models linear-optical GHZ-3 leaf assembly honestly; set `merges = 1` ONLY for deterministic spin-photon / emitter-generated resource states (zero optical factory merges)."
boosted_guarded(; spare = 5, leaf = 3, merges = spare, kw...) = Clock(; spare, leaf, boosted = true, merges, kw...)

"One control event, 40 bytes. lane, lane2, tile count from 0 (0xffff = none); node ids from 1. phase in rad; dac = phase as a 16-bit fraction of a turn."
struct Event
    cycle::UInt64; phase::Float64; node::UInt32; node2::UInt32; step::UInt32
    lane::UInt16; lane2::UInt16; tile::UInt16; try_::UInt16; dac::UInt16; type::UInt8; result::UInt8
end
const NONE = 0xffff
# NODE  a stored state is switched to `lane`             LINK   photons of node and node2 enter link tile        HERALD its clicks are decided: result = click pattern, + 128 for a link
# PHASE read tile set for `node`                         READ   photon of `node` enters the read tile           CLICK  its detector: result
# READZ photon of `node` goes straight to two detectors  CLICKZ its detector: result                             BIT    logical bit of the lane: result; node2 = classical bit from 1, 0 = none
# SPARE the photons that no link of `node` needed (count in try) have gone, together with the read photon, through fixed 50:50 couplers (READ) or straight to detectors (READZ): result = parity of the clicks (READ) or the common bit (READZ).
#       Left alone they would carry the node's value away and spoil its phase. An odd parity turns the click of the node over, so nothing has to wait for it. try of NODE = photons in the node: 1 + spare per link.
# With guarded leaves: NODE (try = photons) also for every leaf; BOND  leaf `node` is born with a controlled sign to `node2`;  LINK and HERALD act on two leaves, result 127 = a click is missing (photon lost);
#       READZ/CLICKZ cut a leaf off, PHASE/READ/CLICK use it;  GONE  `try` photons of the leaf were read or lost before the pair was given up.
# phase = angle a of the measurement H Z(a). The coupler of the tile adds -pi/2 by itself: the phase section is driven at a - pi/2, and that is what `dac` of PHASE and READ holds. On LINK it is the fixed setting of the link tile.
const EVENT_NAMES = ("NODE", "LINK", "HERALD", "PHASE", "READ", "CLICK", "READZ", "CLICKZ", "BIT", "SPARE", "BOND", "GONE")
const NODE, LINK, HERALD, PHASE, READ, CLICK, READZ, CLICKZ, BIT, SPARE, BOND, GONE = UInt8.(1:12)
dac16(x) = UInt16(mod(round(Int, mod(x, 2π) / 2π * 65536), 65536))
drive(type, phase) = type == PHASE || type == READ ? phase - π / 2 : phase

mutable struct Machine{S<:Live,R<:AbstractRNG}
    s::S; t::Tiles; rng::R; c::Clock; M::Int; trace::Bool; ev::Vector{Event}
    P::Vector{Matrix{ComplexF64}}; word::Vector{Vector{Float64}}                     # waiting one-qubit gate: matrix (M = 0) or phases a1, a2, ..: Z(a_end) H .. H Z(a1)
    alive::Vector{Bool}; fresh::Vector{Bool}; value::Vector{Int}                      # fresh: no gate since the lane was |value>
    x::Vector{Int}; phi::Vector{Float64}; used::Vector{Int}; node::Vector{Int}
    tl::Vector{Int}; tf::Vector{Int}; tx::Vector{Int}                                 # cycle from which the lane's node, its left-over phase phi, and its flip x are known
    lfree::Vector{Int}; rfree::Vector{Int}; cbit::Vector{Int}; tbit::Vector{Int}
    nodes::Int; links::Int; tries::Int; reads::Int; steps::Int; weight::Float64; logp::Float64; short::Int; id::Dict{Int,Int}
    deg::Vector{Int}; spent::Vector{Int}; photons::Int; ancilla_photons::Int; z::Noise; lost::Int; born::Vector{Int}                                # links and link photons of the lane's present node; photons of all nodes read so far
end
function Machine(n, nc, t, rng, c, M, trace, z = Noise())
    s = Live(n); m = Machine(s, t, rng, c, M, trace, Event[], [copy(I2) for _ in 1:n], [Float64[] for _ in 1:n], fill(false, n), fill(true, n), zeros(Int, n), zeros(Int, n), zeros(n), zeros(Int, n), zeros(Int, n),
        zeros(Int, n), zeros(Int, n), zeros(Int, n), zeros(Int, c.links), zeros(Int, c.reads), zeros(Int, nc), zeros(Int, nc), 0, 0, 0, 0, 0, 1.0, 0.0, 0, Dict{Int,Int}(), zeros(Int, n), zeros(Int, n), 0, 0, z, 0, zeros(Int, n))
    for q in 1:n; restart!(m, q, 0); end; m
end
emit!(m, cyc, type; lane = 0, lane2 = 0, node = 0, node2 = 0, tile = 0, try_ = 0, phase = 0.0, result = 0, dac = -1) =
    m.trace && (push!(m.ev, Event(cyc, phase, node, node2, m.steps, lane == 0 ? NONE : lane - 1, lane2 == 0 ? NONE : lane2 - 1, tile == 0 ? NONE : tile - 1, try_, dac < 0 ? dac16(drive(type, phase)) : UInt16(dac), type, result)); nothing)

const HAD = ComplexF64[1 1; 1 -1] / sqrt(2)
"A lane that holds the known bit b and no photon: a new node is |0> + |1>, so an H is waiting."
restart!(m, q, b) = (m.alive[q] = false; m.fresh[q] = true; m.value[q] = b; m.x[q] = 0; m.phi[q] = 0.0; m.used[q] = 0; m.deg[q] = 0; m.spent[q] = 0; m.P[q] = b == 1 ? ComplexF64[0 1; 1 0] * HAD : copy(HAD); m.word[q] = b == 1 ? [0.0, π, 0.0] : [0.0, 0.0]; nothing)
"H and phases of the grid mode: two H with nothing between cancel, and a phase is never added to another one across an H."
function word_h!(w); if w[end] == 0 && length(w) > 1; pop!(w); else; push!(w, 0.0); end; end
function word_z!(w, a, M); v = rem2pi(w[end] + grid_round(a, M), RoundNearest); w[end] = abs(v) < 1e-9 ? 0.0 : v; end
function gate!(m, q, U)
    m.fresh[q] = false; m.M == 0 && (m.P[q] = U * m.P[q]; return)
    w = m.word[q]; s2 = 1 / sqrt(2)
    if abs(U[1, 2]) + abs(U[2, 1]) < 1e-14; word_z!(w, angle(U[2, 2] / U[1, 1]), m.M)
    elseif norm(U - [s2 s2; s2 -s2]) < 1e-12; word_h!(w)
    elseif norm(U - [0 1; 1 0]) < 1e-12; word_h!(w); word_z!(w, Float64(π), m.M); word_h!(w)
    else; throw(ArgumentError("grid mode takes diagonal gates, H and X")); end
    nothing
end
"Phases of the H Z(a) steps that carry out the waiting gate; what is left on the lane is a phase."
function pending!(m, q)
    if m.M != 0; w = m.word[q]; a = w[1:end-1]; m.word[q] = [w[end]]; return a; end
    U = m.P[q]; a, b, c = euler(U); Z(x) = ComplexF64[1 0; 0 cis(x)]
    abs(rem2pi(b, RoundNearest)) < 1e-12 && (m.P[q] = Z(a + c); return Float64[])
    if abs(abs(U[1, 1]) - abs(U[2, 1])) < 1e-12; m.P[q] = Z(angle(U[2, 1] / U[1, 1])); return [angle(U[1, 2] / U[1, 1])]; end
    m.P[q] = Z(a); [c, b]
end

"rho[a, b] of one lane and the joint weights of two lanes in the 0/1 basis."
function rho(s::Live, q)
    p = s.slot[q]; w0 = w1 = 0.0; c = 0.0im
    if s.psi === nothing
        at = Dict(k => a for (k, a) in zip(s.keys, s.amps)); for (k, a) in at; if bit(k, p); w1 += abs2(a); else; w0 += abs2(a); c += a * conj(get(at, flip(k, p), 0.0im)); end; end
    else; for i in 0:length(s.psi)-1; (i >> p) & 1 == 1 && continue; a, b = s.psi[i+1], s.psi[i+1+(1<<p)]; w0 += abs2(a); w1 += abs2(b); c += a * conj(b); end; end
    ComplexF64[w0 c; conj(c) w1]
end
function joint(s::Live, q, r)
    p, o = s.slot[q], s.slot[r]; W = zeros(2, 2)
    if s.psi === nothing; for (k, a) in zip(s.keys, s.amps); W[bit(k, p)+1, bit(k, o)+1] += abs2(a); end
    else; for i in 0:length(s.psi)-1; W[((i>>p)&1)+1, ((i>>o)&1)+1] += abs2(s.psi[i+1]); end; end
    W
end
"""Link tries between the nodes of two lanes (or a lane and its next node) until one succeeds. W[a, b] = weights of the four 0/1 pairs before; each click pattern is drawn with the probability that the tile gives it for this state.
Returns (operator, phase a, phase b, cycle at which the success is known, tries)."""
function link!(m, q, r, na, nb, start, W)
    m.c.leaf > 0 && return leaves!(m, q, r, na, nb, start, W)
    E = ones(ComplexF64, 2, 2); pa = pb = 0.0; t = start; m.links += 1; k = 0
    while true
        k += 1; m.tries += 1; j = argmin(m.lfree); t = max(t, m.lfree[j]); m.lfree[j] = t + 1
        split_ = m.t.vis < 1 && rand(m.rng) > m.t.vis; fl = m.t.flip > 0 && rand(m.rng) < 2m.t.flip / 3 ? rand(m.rng, 1:2) : 0; side(e) = fl == 0 ? e : fl == 1 ? e[[2, 1], :] : e[:, [2, 1]]
        P(e) = sum(abs2(e[a, b]) * W[a, b] for a in 1:2, b in 1:2); n = length(m.t.links); C = split_ ? [side(i <= n ? m.t.links[i].X : m.t.links[i-n].Y) for i in 1:2n] : [side(l.E) for l in m.t.links]
        cum = cumsum(P.(C)); c = min(searchsortedfirst(cum, rand(m.rng) * cum[end]), length(cum)); i = mod1(c, n); l = m.t.links[i]; e = C[c] / sqrt(P(C[c]) / sum(W)); m.weight *= cum[end] / sum(W); W = W .* abs2.(e)
        emit!(m, t, LINK; lane = q, lane2 = r, node = na, node2 = nb, tile = j, try_ = k, phase = π / 2); t += m.c.detect
        emit!(m, t, HERALD; lane = q, lane2 = r, node = na, node2 = nb, tile = j, try_ = k, result = min(i - 1, 126) + 128 * l.link, dac = length(m.t.links) > 127 ? i : -1)
        E = E .* e; pa += l.pa; pb += l.pb; if l.link; k > m.c.spare && (m.short += 1); m.z.merge > 0 && (E = E .* signs(m)); return E, pa, pb, t, k; end
        t += m.c.route
    end
end
"Unseen sign errors on two nodes from the merges that built their photons for one link."
signs(m) = (u = rand(m.rng) < oddsign(m.z, m.c.spare); v = rand(m.rng) < oddsign(m.z, m.c.spare); [(-1.0)^(a * u + b * v) for a in 0:1, b in 0:1])
"The same with guarded leaves: all pairs at once. Writes the control signals of every leaf."
function leaves!(m, q, r, na, nb, start, W)
    c = m.c; g = leaf_link(m.rng, m.t, W, c.spare, c.leaf, m.z; detect = c.detect, settle = c.settle, fusion_photons = c.boosted ? 4 : 2, merges_per_link = c.merges); m.links += 1; m.tries += c.spare; c.boosted && (m.ancilla_photons += 2 * c.spare); m.weight *= g.weight; g.status === :lost && (m.lost += 1); g.status === :short && (m.short += 1)
    ts = map(1:c.spare) do _; jj = argmin(m.lfree); tt = max(start, m.lfree[jj]); m.lfree[jj] = tt + 1; (tt, jj); end; td = maximum(first, ts) + c.detect; t_end = td + c.detect
    leaf(l, parent, t) = (m.nodes += 1; emit!(m, t, NODE; lane = l, node = m.nodes, try_ = c.leaf); emit!(m, t, BOND; lane = l, node = m.nodes, node2 = parent); m.nodes)
    turn = 0
    for (k, x) in enumerate(g.pairs)
        t, j = ts[k]; a, b = leaf(q, na, max(t - c.route, 0)), leaf(r, nb, max(t - c.route, 0)); two_ = (; lane = q, lane2 = r, node = a, node2 = b, tile = j, try_ = k)
        emit!(m, t, LINK; two_..., phase = π / 2); emit!(m, t + c.detect, HERALD; two_..., result = x.kind === :lost ? 127 : min(x.id - 1, 126) + 128 * m.t.links[x.id].link, dac = (x.kind === :lost || length(m.t.links) <= 127) ? -1 : x.id)
        turned = x.kind in (:used, :broken); t0 = td + turn * c.detect; turned && (turn += 1)
        for (l, n, v, ph) in ((q, a, 1, x.id > 0 ? m.t.links[x.id].pa : 0.0), (r, b, 2, x.id > 0 ? m.t.links[x.id].pb : 0.0))
            if turned
                i = argmin(m.rfree); tp = max(t0, m.rfree[i]); last_ = tp + c.settle + (c.leaf > 2 ? c.detect * (x.kind === :used ? c.leaf - 2 : x.gone) : 0); m.rfree[i] = last_ + 1
                emit!(m, tp, PHASE; lane = l, node = n, tile = i, phase = rem2pi(-ph, RoundNearest))
                if x.kind === :used
                    emit!(m, last_, READ; lane = l, node = n, tile = i, phase = rem2pi(-ph, RoundNearest)); emit!(m, last_ + c.detect, SPARE; lane = l, node = n, try_ = c.leaf - 2, result = x.val[v] ⊻ x.val[v+2]); emit!(m, last_ + c.detect, CLICK; lane = l, node = n, tile = i, result = x.val[v+2])
                    t_end = max(t_end, last_ + c.detect); continue
                end
                emit!(m, last_, GONE; lane = l, node = n, try_ = x.gone, result = 1); t1 = last_
            else; t1 = max(td, t + c.detect); end
            n0 = c.leaf - 1 - x.gone; emit!(m, t1, READZ; lane = l, node = n); emit!(m, t1 + c.detect, SPARE; lane = l, node = n, try_ = max(n0 - 1, 0), result = x.val[v]); emit!(m, t1 + c.detect, CLICKZ; lane = l, node = n, result = x.val[v]); t_end = max(t_end, t1 + c.detect)
        end
    end
    g.E, g.pa, g.pb, t_end, c.spare * c.leaf
end
"Chance that the photons of the lane's node that are read last do not all arrive (first design: every photon of the node; guarded leaves: its only photon)."
function arrive!(m, q, n, t); m.z.loss + m.z.storage > 0 || return; p = 1.0; w = max(t - m.born[q], 0); for _ in 0:n; p *= 1 - gone(m.z, w); end; m.c.leaf == 0 && (p *= (1 - gone(m.z, 1))^m.spent[q]); rand(m.rng) < p || (m.lost += 1); nothing; end
newnode!(m, q, t) = (m.nodes += 1; emit!(m, t, NODE; lane = q, node = m.nodes); m.nodes)
"A lane whose gates left it as |0> + |1> has its node but was never linked."
wake!(m, q) = m.alive[q] || (add!(m.s, q, 1 / sqrt(2), 1 / sqrt(2)); m.alive[q] = true; m.node[q] = newnode!(m, q, m.tl[q]); m.born[q] = m.tl[q]; m.tl[q] += m.c.route; nothing)
"Photons left in the lane's node when its links are done; the node is closed and its photons counted."
function left!(m, q); n = m.c.leaf > 0 ? 0 : max(m.c.spare * m.deg[q] - m.spent[q], 0); m.photons += 1 + n + m.spent[q]; m.deg[q] = m.spent[q] = 0; n; end
"n spare photons read in the basis |0> +- |1> (read tile without phase). w = weights of the node's two values. Returns (parity, diagonal operator on the node)."
function spares!(m, n, w)
    R = m.t.read(0.0); d = ones(ComplexF64, 2); par = 0
    for _ in 1:n; p = [sum(abs2(R[s, a] * d[a]) * w[a] for a in 1:2) for s in 1:2]; s = rand(m.rng) * (p[1] + p[2]) < p[1] ? 1 : 2; d .*= R[s, :] .* sqrt(sum(abs2.(d) .* w) / p[s]); m.weight *= (p[1] + p[2]) / sum(abs2.(d) .* w); par ⊻= s - 1; end
    par, d
end
"Carry out the waiting one-qubit gate up to a phase."
function flush!(m, q)
    ph = pending!(m, q); isempty(ph) && return; K = copy(I2); born = m.alive[q]; R0 = born ? rho(m.s, q) : fill(0.5 + 0im, 2, 2); R0 ./= real(tr(R0))
    if !born; m.node[q] = newnode!(m, q, m.tl[q]); m.born[q] = m.tl[q]; m.tl[q] += m.c.route; end
    for a in ph
        m.steps += 1; old = m.node[q]; tb = max(m.tl[q] - m.c.route, 0); new = newnode!(m, q, tb); R = K * R0 * K'; E, pa, pb, t, k = link!(m, q, q, old, new, m.tl[q], [real(R[a, a]) * abs2(m.t.amps[b]) / 2 for a in 1:2, b in 1:2])
        th = rem2pi((-1)^m.x[q] * a - m.phi[q] - pa, RoundNearest); m.M > 0 && (th = grid_round(th, m.M)); j = argmin(m.rfree); t0 = max(t, m.tf[q], m.tx[q], m.rfree[j]); t1 = t0 + m.c.settle; m.rfree[j] = t1 + 1
        m.deg[q] += 1; m.spent[q] += k; arrive!(m, q, m.c.leaf > 0 ? 0 : max(m.c.spare * m.deg[q] - m.spent[q], 0), t1); m.born[q] = tb; ns = left!(m, q); m.deg[q] = 1; m.spent[q] = k; R1 = [real(R[a, a]) * sum(abs2(E[a, b]) for b in 1:2) for a in 1:2]; par, d = spares!(m, ns, R1)
        Ks = [Diagonal(m.t.amps / sqrt(2)) * transpose(E) * Diagonal(m.t.read(th)[s+1, :] .* d) * K for s in 0:1]; w = [real(tr(k * R0 * k')) for k in Ks]; s = rand(m.rng) * sum(w) < w[1] ? 0 : 1; m.weight *= sum(w); m.reads += 1; emit!(m, t0, PHASE; lane = q, node = old, tile = j, phase = th); emit!(m, t1, READ; lane = q, node = old, tile = j, phase = th); emit!(m, t1 + m.c.detect, SPARE; lane = q, node = old, try_ = ns, result = par); emit!(m, t1 + m.c.detect, CLICK; lane = q, node = old, tile = j, result = s)
        K = Ks[s+1] / sqrt(w[s+1]); s ⊻= par; m.phi[q] = π * m.x[q] + pb; m.x[q] = s; m.node[q] = new; m.tl[q] = t; m.tf[q] = max(m.tx[q], t); m.tx[q] = t1 + m.c.detect; m.used[q] = 1
    end
    if born; one!(m.s, q, K); else; v = K * ComplexF64[1, 1] / sqrt(2); add!(m.s, q, v[1], v[2]); m.alive[q] = true; end
    unit!(m.s); nothing
end
function cz!(m, q, r)
    for l in (q, r); m.fresh[l] = false; flush!(m, l); wake!(m, l); if m.used[l] > 4; idle!(m, l); end; m.used[l] += 1; end
    m.steps += 1; E, pa, pb, t, k = link!(m, q, r, m.node[q], m.node[r], max(m.tl[q], m.tl[r]), joint(m.s, q, r)); two!(m.s, q, r, E); unit!(m.s); for l in (q, r); m.deg[l] += 1; m.spent[l] += k; end
    xq, xr = m.x[q], m.x[r]; m.phi[q] += pa + π * xr; m.phi[r] += pb + π * xq; m.tl[q] = m.tl[r] = t; m.tf[q] = max(m.tf[q], m.tx[r], t); m.tf[r] = max(m.tf[r], m.tx[q], t); nothing
end
"Two idle steps: the lane moves to a new node, so that no node needs photons for more than four controlled signs."
function idle!(m, q)
    if m.M == 0; P = m.P[q]; m.P[q] = copy(HAD); flush!(m, q); m.P[q] = HAD * m.P[q]; flush!(m, q); m.P[q] = P * m.P[q]
    else; w = m.word[q]; m.word[q] = [0.0, 0.0, 0.0]; flush!(m, q); m.word[q] = w; end
end
"Read the lane in the 0/1 basis: logical bit = click, flipped when the lane carries a flip. force = logical outcome wanted (nothing: drawn)."
function read!(m, q, cb, force)
    if m.fresh[q] && !m.alive[q]; return m.value[q]; end
    flush!(m, q); wake!(m, q)
    k, p = take!(m.s, q, w -> force === nothing ? Int(rand(m.rng) < w) : force ⊻ m.x[q]); m.logp += log(p); b = k ⊻ m.x[q]; t = m.tl[q]; m.reads += 1; td = max(t + m.c.detect, m.tx[q])
    arrive!(m, q, m.c.leaf > 0 ? 0 : max(m.c.spare * m.deg[q] - m.spent[q], 0), t); ns = left!(m, q); emit!(m, t, READZ; lane = q, node = m.node[q]); emit!(m, t + m.c.detect, SPARE; lane = q, node = m.node[q], try_ = ns, result = k); emit!(m, t + m.c.detect, CLICKZ; lane = q, node = m.node[q], result = k); emit!(m, td, BIT; lane = q, node = m.node[q], node2 = cb, result = b)
    m.tl[q] = m.tf[q] = m.tx[q] = td; restart!(m, q, b); b
end

"Write the number of photons of each node into its NODE event: it follows from the links that the program gives the node."
function sizes!(ev, c); deg = Dict{UInt32,Int}(); for e in ev; e.type == HERALD && e.result >= 128 && for n in (e.node, e.node2); deg[n] = get(deg, n, 0) + 1; end; end
    for i in eachindex(ev); e = ev[i]; e.type == NODE && e.try_ == 0 && (ev[i] = Event(e.cycle, e.phase, e.node, e.node2, e.step, e.lane, e.lane2, e.tile, 1 + (c.leaf > 0 ? 0 : c.spare * get(deg, e.node, 0)), e.dac, e.type, e.result)); end; end

"""run_clocked(plan, tiles; clock, M, seed, trace, force) -> NamedTuple
bits: 0/1 readout of every qubit at the end (of its last measurement if nothing follows); cbits: classical register; logp: log of the probability of all recorded outcomes; ids: outcome of each measurement and reset by its number;
events (sorted by cycle, with trace = true); stats. stats.ok = false: a link ran out of spare photons or a photon that was needed is lost (noise = Noise(..)); both are seen, the real machine has to throw this run away. stats.photons: photons of all nodes; every one is detected, none may be lost. limit: seconds, then TooEntangled. cut: amplitudes with a smaller probability are left out of the list form (for imperfect tiles, which leave a little weight everywhere); stats.dropped is their sum. M = 0: exact phases; M >= 8: every phase of the program on the grid 2 pi / M, a nonzero phase never rounded to zero."""
function run_clocked(pl::Plan, t::Tiles = ideal_tiles(); clock = Clock(), M = 0, seed = 1, trace = false, force = nothing, limit = Inf, cut = 1e-26, noise = Noise())
    M == 0 || (M >= 8 && M % 4 == 0) || throw(ArgumentError("M must be 0 or a multiple of 4, at least 8")); m = Machine(pl.n, pl.nc, t, Xoshiro(seed), clock, M, trace, noise); m.s.cut = cut; bits = fill(-1, pl.n); want(id) = force === nothing ? nothing : force.ids[id]
    done!(q) = (bits[q] = read!(m, q, 0, force === nothing ? nothing : force.bits[q]); m.fresh[q] = true)
    t0 = time()
    for (k, o) in enumerate(pl.ops)
        time() - t0 > limit && throw(TooEntangled(m.s.L, m.s.psi === nothing ? length(m.s.keys) : length(m.s.psi))); go = true
        if !isempty(o.cond)
            go = all(i -> m.cbit[o.cond[i]] == Int((o.val >> (i - 1)) & 1), eachindex(o.cond)) && o.val < big(1) << length(o.cond); tb = maximum(m.tbit[c] for c in o.cond)
            for q in (o.q, o.r); q > 0 && (m.tl[q] = max(m.tl[q], tb); m.tf[q] = max(m.tf[q], tb); m.tx[q] = max(m.tx[q], tb)); end
        end
        if go
            if o.kind === :u; gate!(m, o.q, o.U)
            elseif o.kind === :cz; cz!(m, o.q, o.r)
            else
                b = read!(m, o.q, o.cb, want(o.id)); m.id[o.id] = b
                if o.kind === :measure; m.cbit[o.cb] = b; m.tbit[o.cb] = m.tf[o.q]; else; restart!(m, o.q, 0); end
            end
        elseif o.kind in (:measure, :reset); m.id[o.id] = -1; end
        for q in pl.flush[k]; m.alive[q] && flush!(m, q); end; foreach(done!, pl.ends[k])
    end
    foreach(done!, pl.idle); ev = m.ev; trace && sizes!(ev, clock); trace && sort!(ev; by = e -> e.cycle, alg = MergeSort); last_ = maximum(m.tx; init = 0)
    (bits = bits, cbits = copy(m.cbit), logp = m.logp, ids = m.id, events = ev, stats = (cycles = last_, steps = m.steps, nodes = m.nodes, links = m.links, tries = m.tries, reads = m.reads, peak_lanes = m.s.peak, short = m.short, lost = m.lost, ok = m.short == 0 && m.lost == 0, photons = m.photons, ancilla_photons = m.ancilla_photons, total_photons = m.photons + m.ancilla_photons, weight = m.weight, dropped = m.s.dropped))
end
"Largest number of lanes alive at one time (from the plan alone)."
function live_width(pl::Plan)
    a = falses(pl.n); w = 0; for (k, o) in enumerate(pl.ops); if o.kind === :cz; a[o.q] = a[o.r] = true; w = max(w, count(a)); end; for q in pl.ends[k]; a[q] = false; end; end; w
end

# ------------------------------------------------------------------ checks that use the events only
"""replay(events, n, tiles) -> (bits by lane, logp). Runs the machine from its control signals and clicks: every node is a qubit of its own, links act when their clicks are decided, reads use the phase that was set.
logp = log probability of the 0/1 readouts, given clicks of the read tiles that are 1/2 each (ideal tiles). Throws if a recorded logical bit does not follow from the clicks."""
function replay(ev::Vector{Event}, t::Tiles = ideal_tiles())
    N = Int(maximum(e.node for e in ev; init = 0)); N = max(N, Int(maximum(e.node2 for e in ev if e.type != BIT; init = 0))); born = Dict{Int,Int}(); s = Live(min(N, 4 * length(unique(e.lane for e in ev)) + 8)); free = collect(length(s.slot):-1:1); at = Dict{Int,Int}()
    frame = Dict{Int,Int}(); par = Dict{Int,Int}(); ph = Dict{Int,Float64}(); z = Dict{Int,Int}(); bits = Dict{Int,Int}(); logp = 0.0; nread = 0; wake(k) = haskey(at, k) || (at[k] = pop!(free); add!(s, at[k], 1 / sqrt(2), 1 / sqrt(2)))
    take_(k, draw) = (r = take!(s, at[k], draw); push!(free, at[k]); delete!(at, k); r)
    up = Dict{Int,Int}(); mate = Dict{Int,Int}(); act = Dict{Int,Any}(); fin = Dict{Int,Any}()                       # leaves: parent, partner, what the link tile did, how it was read
    function leaf_done(a)                                                                                              # a pair is worked out when both of its leaves have been read
        b = mate[a]; haskey(fin, b) || return; for x in (a, b); wake(x); wake(up[x]); two!(s, at[x], at[up[x]], ComplexF64[1 1; 1 -1]); end
        L = act[min(a, b)]; L === nothing || two!(s, at[min(a, b)], at[max(a, b)], L)
        for x in (a, b); f = fin[x]; f.phase === nothing || (f.par == 1 && two!(s, at[x], at[x], ComplexF64[1 1; 1 -1]); one!(s, at[x], t.read(f.phase))); _, p = take_(x, w -> f.click); logp += log(2p); end
    end
    for e in ev
        a, b = Int(e.node), Int(e.node2)
        if e.type == BOND; up[a] = b
        elseif e.type == HERALD && haskey(up, a)
            mate[a] = b; mate[b] = a; e.result == 127 ? (act[min(a, b)] = nothing) : (lid = e.dac > 0 ? Int(e.dac) : Int(e.result & 0x7f) + 1; l = t.links[lid]; l.link == (e.result >= 128) || error("replay: wrong success flag"); act[min(a, b)] = a < b ? l.E / sqrt(l.p) : permutedims(l.E) / sqrt(l.p)); e.lane == e.lane2 && (ph[-up[a]] = up[b])
        elseif e.type == CLICK && haskey(up, a); fin[a] = (phase = ph[a], par = Int(par[a]), click = Int(e.result)); leaf_done(a)
        elseif e.type == CLICKZ && haskey(up, a); par[a] == e.result || error("replay: photons of leaf $a disagree"); fin[a] = (phase = nothing, par = 0, click = Int(e.result)); leaf_done(a)
        elseif e.type == SPARE && haskey(up, a); par[a] = e.result
        elseif e.type == GONE
        elseif e.type == NODE; born[a] = e.cycle; frame[a] = get(frame, a, 0)
        elseif e.type == HERALD
            wake(a); wake(b); lid = e.dac > 0 ? Int(e.dac) : Int(e.result & 0x7f) + 1; l = t.links[lid]; l.link == (e.result >= 128) || error("replay: wrong success flag"); two!(s, at[a], at[b], l.E / sqrt(l.p)); e.lane == e.lane2 && (ph[-a] = b)
        elseif e.type == PHASE; ph[a] = e.phase
        elseif e.type == SPARE; par[a] = e.result; haskey(at, a) && haskey(ph, a) && e.result == 1 && two!(s, at[a], at[a], ComplexF64[1 1; 1 -1])
        elseif e.type == CLICK
            one!(s, at[a], t.read(ph[a])); _, p = take_(a, w -> Int(e.result)); logp += log(2p); nread += 1; frame[Int(ph[-a])] = e.result ⊻ par[a]
        elseif e.type == CLICKZ; wake(a); par[a] == e.result || error("replay: photons of node $a disagree"); _, p = take_(a, w -> Int(e.result)); logp += log(p); z[a] = e.result
        elseif e.type == BIT; b_ = z[a] ⊻ get(frame, a, 0); b_ == e.result || error("replay: logical bit of node $a does not follow from the clicks"); bits[Int(e.lane)+1] = b_
        end
    end
    s.L == 0 || error("replay: $(s.L) photons never read"); (bits = bits, logp = logp)
end
"""check_events(events, clock) -> list of broken rules (empty = good): the machine must not act on a click before it is known, use a tile twice at one time, move a photon before its node exists, read a node twice, use more tries than a link has photons, or leave a photon unread."""
function check_events(ev::Vector{Event}, c::Clock)
    bad = String[]; say(x) = length(bad) < 20 && push!(bad, x); issorted(e.cycle for e in ev) || say("events not in time order")
    born = Dict{Int,Int}(); read_ = Dict{Int,Int}(); fired = Dict{Tuple{Int,Int},Int}(); lastfail = Dict{Tuple{Int,Int},Int}(); set = Dict{Int,Tuple{Int,Float64,Int}}(); busy = Dict{Int,Int}(); seen = Dict{Int,Int}(); before = Dict{Int,Int}(); linked = Dict{Int,Int}(); other = Dict{Int,Vector{Int}}(); size_ = Dict{Int,Int}(); gone = Dict{Int,Int}(); rest = Dict{Int,Int}(); use(k, n) = (gone[k] = get(gone, k, 0) + n); up = Dict{Int,Int}(); leaves = Dict{Int,Vector{Int}}(); lostpair = Set{Int}()          # up: parent of a leaf; other: clicks of other lanes that a phase depends on, through a controlled sign
    for e in ev
        a, b, t = Int(e.node), Int(e.node2), Int(e.cycle)
        if e.type == NODE; haskey(born, a) && say("node $a made twice"); born[a] = t; size_[a] = e.try_
        elseif e.type == BOND; get(born, a, -1) == t || say("cycle $t: leaf $a joined after it was made"); haskey(read_, b) && say("cycle $t: leaf $a for node $b that is read already"); up[a] = b; push!(get!(leaves, b, Int[]), a)
        elseif e.type == GONE; use(a, e.try_)
        elseif e.type == LINK
            for k in (a, b); get(born, k, typemax(Int)) <= t || say("cycle $t: link before node $k exists"); haskey(read_, k) && say("cycle $t: node $k linked after its read"); end
            haskey(fired, (Int(e.tile), t)) && say("cycle $t: link tile $(e.tile) used twice"); fired[(Int(e.tile), t)] = 1; e.tile < c.links || say("link tile $(e.tile) does not exist"); use(a, 1); use(b, 1); e.try_ <= c.spare || say("cycle $t: try $(e.try_) of a link with $(c.spare) spare photons")
            e.try_ > 1 && (get(lastfail, (a, b), typemax(Int)) + c.route <= t || say("cycle $t: new try before the last one is known to have failed"))
        elseif e.type == HERALD; haskey(fired, (Int(e.tile), t - c.detect)) || say("cycle $t: decision without a link"); any(k -> haskey(set, k) || haskey(read_, k), (a, b)) && say("cycle $t: a link of nodes $a, $b is decided after the setting or read of one of them"); haskey(up, a) && (for x in (a, b); linked[x] = t; end; e.result == 127 && push!(lostpair, a, b); e.lane == e.lane2 && (before[up[b]] = up[a]); continue); e.result >= 128 ? (linked[a] = t; linked[b] = t; e.lane == e.lane2 ? (before[b] = a) : for (x, y) in ((a, b), (b, a)); haskey(before, y) && push!(get!(other, x, Int[]), before[y]); end) : (lastfail[(a, b)] = t)
        elseif e.type == PHASE
            a in lostpair && say("cycle $t: leaf $a is used although its partner's photon is missing"); all(l -> get(seen, l, typemax(Int)) <= t, get(leaves, a, Int[])) || say("cycle $t: phase of node $a set before all its leaves are read"); haskey(leaves, a) && (linked[a] = t)
            get(linked, a, typemax(Int)) <= t || say("cycle $t: phase of node $a set before its link is known"); haskey(before, a) && (get(seen, before[a], typemax(Int)) <= t || say("cycle $t: phase of node $a set before the click of node $(before[a])")); for y in get(other, a, Int[]); get(seen, y, typemax(Int)) <= t || say("cycle $t: phase of node $a set before the click of node $y"); end
            get(busy, Int(e.tile), -1) < t || say("cycle $t: read tile $(e.tile) still busy"); busy[Int(e.tile)] = t + c.settle; set[a] = (t, e.phase, Int(e.tile)); e.tile < c.reads || say("read tile $(e.tile) does not exist"); e.dac == dac16(drive(PHASE, e.phase)) || say("cycle $t: DAC word is not the phase")
        elseif e.type == READ; p = get(set, a, (typemax(Int) - c.settle, 0.0, -1)); (p[1] + c.settle <= t && p[2] == e.phase && p[3] == e.tile) || say("cycle $t: read of node $a before its phase is stable"); haskey(read_, a) && say("node $a read twice"); read_[a] = t
        elseif e.type == READZ; haskey(read_, a) && say("node $a read twice"); read_[a] = t; get(linked, a, get(born, a, typemax(Int))) <= t || say("cycle $t: node $a read before it is ready"); haskey(up, a) && !haskey(linked, a) && say("cycle $t: leaf $a cut off before its try is decided")
        elseif e.type == SPARE; use(a, e.try_); rest[a] = t; get(read_, a, typemax(Int) - c.detect) + c.detect == t || say("cycle $t: spare photons of node $a not read together with it")
        elseif e.type in (CLICK, CLICKZ); use(a, 1); haskey(rest, a) || say("cycle $t: spare photons of node $a not read"); get(read_, a, typemax(Int) - c.detect) + c.detect == t || say("cycle $t: click without a photon"); seen[a] = t
        elseif e.type == BIT; all(l -> get(seen, l, typemax(Int)) <= t, get(leaves, a, Int[])) || say("cycle $t: bit before the leaves of node $a are read"); get(seen, a, typemax(Int)) <= t || say("cycle $t: bit before the click"); haskey(before, a) && (get(seen, before[a], typemax(Int)) <= t || say("cycle $t: bit before the flip is known"))
        end
    end
    for k in keys(born); haskey(read_, k) || say("node $k never read"); get(gone, k, 0) == size_[k] || say("node $k has $(size_[k]) photons, $(get(gone, k, 0)) are used"); end; bad
end

# ------------------------------------------------------------------ files
const MAGIC = b"QPUEVT01"
"""write_events(file or io, events, lanes, clock; meta) : little-endian. Header 32 bytes: magic "QPUEVT01", u32 record size (40), u32 lanes, u64 records, u32 clock in MHz, u32 length of meta; then meta (JSON text, padded with blanks to a multiple of 8), then the
records: u64 cycle, f64 phase, u32 node, u32 node2, u32 step, u16 lane, u16 lane2, u16 tile, u16 try, u16 dac, u8 type, u8 result."""
function write_events(io::IO, ev, lanes, c::Clock; meta = "{}")
    b = collect(codeunits(meta)); append!(b, fill(UInt8(' '), mod(-length(b), 8))); write(io, MAGIC, htol(UInt32(sizeof(Event))), htol(UInt32(lanes)), htol(UInt64(length(ev))), htol(UInt32(round(Int, c.MHz))), htol(UInt32(length(b))), b)
    for e in ev, f in fieldnames(Event); x = getfield(e, f); write(io, htol(x)); end
end
write_events(file::AbstractString, a...; k...) = open(io -> write_events(io, a...; k...), file, "w")
function read_events(io::IO)
    read(io, 8) == MAGIC || error("not a QPU event file"); g(T) = ltoh(read(io, T)); g(UInt32) == sizeof(Event) || error("event record size"); lanes = Int(g(UInt32)); n = Int(g(UInt64)); mhz = Int(g(UInt32)); meta = String(read(io, Int(g(UInt32))))
    ev = [Event((g(T) for T in fieldtypes(Event))...) for _ in 1:n]; eof(io) || error("event file longer than its header says"); (events = ev, lanes = lanes, MHz = mhz, meta = strip(meta))
end
read_events(file::AbstractString) = open(read_events, file)
const TSV_HEAD = "cycle\ttime_ns\tevent\tlane\tlane2\tnode\tnode2\ttile\ttry\tphase_rad\tdac\tresult\tstep"
dash(x) = x == NONE ? "-" : string(x)
function write_tsv(io::IO, ev, lanes, c::Clock; meta = "{}")
    println(io, "# QPU control events; lanes ", lanes, "; clock_MHz ", round(Int, c.MHz)); println(io, "# meta ", replace(meta, '\n' => ' ', '\t' => ' ')); println(io, TSV_HEAD)
    for e in ev; println(io, join((e.cycle, round(1000 * e.cycle / c.MHz; digits = 3), EVENT_NAMES[e.type], dash(e.lane), dash(e.lane2), e.node, e.node2, dash(e.tile), e.try_, repr(e.phase), e.dac, e.result, e.step), '\t')); end
end
write_tsv(file::AbstractString, a...; k...) = open(io -> write_tsv(io, a...; k...), file, "w")
function read_tsv(io::IO)
    l1 = readline(io); m = match(r"lanes (\d+); clock_MHz (\d+)", l1); m === nothing && error("not a QPU event table"); meta = replace(readline(io), "# meta " => ""; count = 1); readline(io) == TSV_HEAD || error("event table: unknown columns"); u(x) = x == "-" ? NONE : parse(UInt16, x)
    ev = Event[]; for l in eachline(io); f = split(l, '\t'); push!(ev, Event(parse(UInt64, f[1]), parse(Float64, f[10]), parse(UInt32, f[6]), parse(UInt32, f[7]), parse(UInt32, f[13]), u(f[4]), u(f[5]), u(f[8]), parse(UInt16, f[9]), parse(UInt16, f[11]), findfirst(==(f[3]), EVENT_NAMES), parse(UInt8, f[12]))); end
    (events = ev, lanes = parse(Int, m[1]), MHz = parse(Int, m[2]), meta = meta)
end
read_tsv(file::AbstractString) = open(read_tsv, file)
end # module
