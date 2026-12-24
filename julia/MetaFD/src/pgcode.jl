# PGCode: CSS codes from the projective planes PG(2,2) and PG(2,4), their syndrome-extraction circuits, fault analysis, decoder, error-rate statistics, and an in-place state vector.
# Add-on file:  include pgocs.jl, then this file;  using .PGCode
#
# Code. The 21 lines of PG(2,4), each with one more coordinate common to all, are 21 words of length 22 and weight 6 that meet in 2 or 6 places. They span a space of
# dimension 10 and serve as X and as Z checks: a CSS code with 22 - 2*10 = 2 logical qubits and distance 6, [[22,2,6]]. The complements of the 7 lines of PG(2,2) give the
# Steane code [[7,1,3]] in the same way. No claim of novelty: the literature was not searched for this code.
# 22 data qubits and 10 ancillas, used for the X checks and again for the Z checks, make 32 qubits.
#
# Bit masks: qubit q (0-based) is bit q of an integer; data qubits first, ancilla j is qubit n + j.
#
# Noise (circuit level): a two-qubit Pauli error with probability p2 after every CNOT (15 kinds, equal), p1 after H (3 kinds), pp after a reset, pm on a measured bit, and
# pi (3 kinds) on every data qubit and every ancilla in use, in every CNOT layer.
module PGCode
using LinearAlgebra, Printf, Random
using KernelAbstractions
using ..PGOCS: Plane, points_on_line
export CSSCode, pg_code, code_distance, weight_enumerator, check_schedule, best_schedule, uniform_noise, mechanisms, failure_pairs, Circuit, memory_circuit, Noise, fault_table, min_faults, TableDecoder, decode, sample_memory, wilson,
       State, reset_state!, gate1!, cnot!, cz!, prob1, project!, measure!, pauli_expect, amplitude, encode!, unencode!, run_protocol, logical_target

const KA = KernelAbstractions
# ------------------------------------------------------------------ code
"CSS code with the same checks for X and Z: generators H (bit masks), logical operators LX, LZ with LX[i] and LZ[j] overlapping oddly only for i = j."
struct CSSCode
    n::Int; k::Int
    H::Vector{UInt32}
    LX::Vector{UInt32}; LZ::Vector{UInt32}
end
odd(x) = isodd(count_ones(x))
function reduce_basis(words)                                        # indices of a maximal independent subset, in order
    B = UInt32[]; keep = Int[]
    for (i, w) in enumerate(words); r = w; for b in B; r = min(r, r ⊻ b); end; r != 0 && (push!(B, r); push!(keep, i)); end
    keep
end
span_of(B) = (s = UInt32[0]; for b in B; append!(s, s .⊻ b); end; s)
"The code of the plane of order q = 2 (complements of lines, n = 7) or q = 4 (lines and one common coordinate, n = 22)."
function pg_code(q::Int)
    q in (2, 4) || throw(ArgumentError("pg_code: q must be 2 or 4")); P = Plane(q)
    line(k) = foldl(|, (UInt32(1) << i for i in points_on_line(P, k)))
    words = q == 2 ? [~line(k) & UInt32(0x7f) for k in 0:6] : [line(k) | UInt32(1) << 21 for k in 0:20]; n = q == 2 ? 7 : 22
    all(!odd(a & b) for a in words, b in words) || error("checks do not commute")
    H = words[reduce_basis(words)]; k = n - 2length(H)
    dual = [x for x in UInt32(1):(UInt32(1) << n)-UInt32(1) if !any(odd(x & h) for h in H)]
    sort!(dual; by = count_ones); L = dual[[i - length(H) for i in reduce_basis(vcat(H, dual)) if i > length(H)]]       # lightest logical words
    # pair them: G[i, j] = overlap of L[i] and L[j]; LZ = G^-1 L over GF(2)
    G = [odd(a & b) for a in L, b in L]; LZ = zeros(UInt32, k)
    for c in 0:(1<<k)-1, i in 1:k
        w = foldl(⊻, (L[j] for j in 1:k if c >> (j - 1) & 1 == 1); init = UInt32(0))
        all(odd(L[j] & w) == (i == j) for j in 1:k) && (LZ[i] = w)
    end
    CSSCode(n, k, H, L, LZ)
end
"Weights of the stabiliser words and of the logical words (dual minus stabiliser)."
function weight_enumerator(c::CSSCode)
    S = Set(span_of(c.H)); s = Dict{Int,Int}(); l = Dict{Int,Int}()
    for x in UInt32(0):(UInt32(1)<<c.n)-UInt32(1); any(h -> odd(x & h), c.H) && continue; d = x in S ? s : l; w = count_ones(x); d[w] = get(d, w, 0) + 1; end
    s, l
end
code_distance(c::CSSCode) = minimum(keys(weight_enumerator(c)[2]))
support(w) = [q for q in 0:31 if w >> q & 1 == 1]

"""check_schedule(c; tries, seed) -> layers, each a list of (check, data) pairs with no check and no data qubit twice. The number of layers is at least the largest degree (10 for the 22-qubit
code, whose common coordinate is in every generator). The order of the CNOTs decides how ancilla errors spread; `best_schedule` is the one to use."""
function check_schedule(c::CSSCode; seed::Int = 1)
    rng = Xoshiro(seed); E = [(j, d) for (j, h) in enumerate(c.H) for d in support(h)]
    deg = max(maximum(count_ones, c.H), maximum(count(h -> h >> d & 1 == 1, c.H) for d in 0:c.n-1))
    for _ in 1:20000                                                # random greedy edge colouring with `deg` colours, hardest edges first
        F = sort(shuffle(rng, E); by = e -> -count(h -> h >> e[2] & 1 == 1, c.H)); L = [Tuple{Int,Int}[] for _ in 1:deg]; ok = true
        for e in F
            t = findfirst(l -> all(x -> x[1] != e[1] && x[2] != e[2], L[l]), randperm(rng, deg)); t === nothing && (ok = false; break)
            free = [l for l in 1:deg if all(x -> x[1] != e[1] && x[2] != e[2], L[l])]; push!(L[rand(rng, free)], e)
        end
        ok && return L
    end
    error("no schedule found")
end

"Layers from an order of the data qubits per check, each CNOT as early as the orders allow, busiest data qubit first."
function order_layers(ord)
    r = length(ord); pos = ones(Int, r); L = Vector{Tuple{Int,Int}}[]; left = Dict{Int,Int}(); for o in ord, d in o; left[d] = get(left, d, 0) + 1; end
    while any(j -> pos[j] <= length(ord[j]), 1:r)
        l = Tuple{Int,Int}[]; used = Set{Int}()
        for j in sort([j for j in 1:r if pos[j] <= length(ord[j])]; by = j -> (-left[ord[j][pos[j]]], pos[j])); d = ord[j][pos[j]]; d in used || (push!(used, d); push!(l, (j, d))); end
        for (j, d) in l; pos[j] += 1; left[d] -= 1; end; push!(L, l)
    end
    L
end
# Order for the 22-qubit code from simulated annealing (6 runs, about 5000 orders each, two of them on other generators): the fewest pairs of two-fault sets that cannot be told apart. All runs ended at an effective
# circuit distance of 4; no order with 5 was found, which is not a proof that there is none.
const ORDER4 = [[21, 7, 12, 3, 14, 6], [7, 8, 4, 13, 21, 15], [9, 21, 14, 8, 5, 16], [15, 9, 6, 17, 10, 21], [16, 10, 18, 11, 7, 21], [12, 21, 17, 19, 11, 8], [9, 13, 20, 18, 12, 21], [13, 14, 0, 19, 21, 10],
                [20, 1, 11, 14, 21, 15], [15, 21, 16, 2, 0, 12]]
best_schedule(c::CSSCode) = c.n == 22 ? order_layers(ORDER4) : check_schedule(c)

# ------------------------------------------------------------------ circuit
Base.@kwdef struct Noise
    p2::Float64 = 0.0; p1::Float64 = 0.0; pp::Float64 = 0.0; pm::Float64 = 0.0; pi::Float64 = 0.0
end
uniform_noise(p) = Noise(p2 = p, p1 = p, pp = p, pm = p, pi = 0.0)
"One operation: kind (:R reset, :H, :C CNOT, :M measure, :I idle), qubits, index of the measured bit."
struct Op
    kind::Symbol; a::Int; b::Int; m::Int
end
struct Circuit
    code::CSSCode; rounds::Int; na::Int; ops::Vector{Op}; nmeas::Int
end
"""memory_circuit(c, rounds; lx, lz, na) -> Circuit: rounds of all X checks, then all Z checks, on the same `na` ancillas (default: one per check; fewer take the checks in batches, for tests on small
machines). Measurement index: (round, X or Z, check). lx, lz: CNOT layers of the two halves."""
function memory_circuit(c::CSSCode, rounds::Int; lx = best_schedule(c), lz = lx, na::Int = length(c.H))
    ops = Op[]; r = length(c.H); m = 0; an(j) = c.n + (j - 1) % na
    for _ in 1:rounds, half in 1:2, B in Iterators.partition(1:r, na)
        for j in B; push!(ops, Op(:R, an(j), 0, 0)); end
        half == 1 && for j in B; push!(ops, Op(:H, an(j), 0, 0)); end
        for l in (half == 1 ? lx : lz)
            for (j, d) in l; j in B && push!(ops, half == 1 ? Op(:C, an(j), d, 0) : Op(:C, d, an(j), 0)); end
            for d in Iterators.flatten((0:c.n-1, (an(j) for j in B))); push!(ops, Op(:I, d, 0, 0)); end
        end
        half == 1 && for j in B; push!(ops, Op(:H, an(j), 0, 0)); end
        for j in B; m += 1; push!(ops, Op(:M, an(j), 0, m)); end
    end
    Circuit(c, rounds, na, ops, m)
end
"Pauli frame: X and Z parts as bit masks, flips of the measured bits."
mutable struct Frame
    x::UInt32; z::UInt32; m::BitVector
end
@inline bit(v, q) = (v >> q) & UInt32(1)
function propagate!(f::Frame, o::Op)
    if o.kind === :H
        a = bit(f.x, o.a); b = bit(f.z, o.a); s = (a ⊻ b) << o.a; f.x ⊻= s; f.z ⊻= s
    elseif o.kind === :C
        f.x ⊻= bit(f.x, o.a) << o.b; f.z ⊻= bit(f.z, o.b) << o.a
    elseif o.kind === :M
        f.m[o.m] = bit(f.x, o.a) == 1
    elseif o.kind === :R
        k = ~(UInt32(1) << o.a); f.x &= k; f.z &= k
    end
    f
end
"Errors that may follow an operation: list of (x mask, z mask, flip of the measured bit)."
function choices(o::Op)
    P = ((1, 0), (1, 1), (0, 1)); A = UInt32(1) << o.a
    o.kind in (:H, :I) && return [(A * UInt32(x), A * UInt32(z), false) for (x, z) in P]
    o.kind === :R && return [(A, UInt32(0), false)]
    o.kind === :M && return [(UInt32(0), UInt32(0), true)]
    B = UInt32(1) << o.b; Q = ((0, 0), P...)
    [(A * UInt32(p[1]) | B * UInt32(q[1]), A * UInt32(p[2]) | B * UInt32(q[2]), false) for p in Q for q in Q if (p, q) != (Q[1], Q[1])]
end
rate(o::Op, n::Noise) = o.kind === :C ? n.p2 : o.kind === :H ? n.p1 : o.kind === :R ? n.pp : o.kind === :M ? n.pm : n.pi

"""fault_table(circ) -> per operation, the effect of each of its errors as (sx, lx, sz, lz): sz / lz are the detector and logical bits of the memory that keeps logical Z (sees X errors), sx / lx those for
logical X. Detectors: change of every check from one round to the next, first against 0, last against the checks of a final noiseless readout; bit (t-1) r + j for round t."""
function fault_table(circ::Circuit)
    c = circ.code; r = length(c.H); R = circ.rounds; r * (R + 1) <= 128 || throw(ArgumentError("too many detectors"))
    f = Frame(0, 0, falses(circ.nmeas)); T = Vector{Vector{NTuple{4,UInt128}}}(undef, length(circ.ops))
    synd(w) = (s = UInt128(0); for j in 1:r; s |= UInt128(odd(w & c.H[j])) << (j - 1); end; s)
    lg(w, L) = (s = UInt128(0); for j in 1:c.k; s |= UInt128(odd(w & L[j])) << (j - 1); end; s)
    dmask = (UInt32(1) << c.n) - UInt32(1)
    for i in eachindex(circ.ops)
        T[i] = map(choices(circ.ops[i])) do (x, z, flip)
            f.x = x; f.z = z; fill!(f.m, false); flip && (f.m[circ.ops[i].m] = true)
            for j in i+1:length(circ.ops); propagate!(f, circ.ops[j]); end
            rnd(half) = [(s = UInt128(0); for j in 1:r; s |= UInt128(f.m[(2(t-1)+half-1)*r+j]) << (j - 1); end; s) for t in 1:R]
            det(v, last) = (s = UInt128(0); p = UInt128(0); for t in 1:R; s |= (v[t] ⊻ p) << ((t - 1) * r); p = v[t]; end; s | (p ⊻ last) << (R * r))
            (det(rnd(1), synd(f.z & dmask)), lg(f.z & dmask, c.LX), det(rnd(2), synd(f.x & dmask)), lg(f.x & dmask, c.LZ))
        end
    end
    T
end
"Merge errors with the same effect on one memory (:z or :x): Dict (detectors, logicals) -> probability (first order in the rates)."
function mechanisms(circ::Circuit, T, n::Noise, basis::Symbol)
    D = Dict{Tuple{UInt128,UInt128},Float64}(); o = basis === :x ? 0 : 2
    for (op, t) in zip(circ.ops, T); p = rate(op, n) / length(t); p == 0 && continue
        for e in t; k = (e[1+o], e[2+o]); k == (0, 0) || (D[k] = get(D, k, 0.0) + p); end
    end
    D
end
"""min_faults(D; wmax = 6) -> smallest number of mechanisms that flips a logical bit and no detector (effective circuit distance), or wmax + 1. Exact: every set of up to three mechanisms is enumerated and
matched against every other (memory about 1.3 GB per 10^8 sets, refused above 3 10^7)."""
function min_faults(D; wmax::Int = 6)
    M = collect(keys(D)); n = length(M); any(m -> m[1] == 0, M) && return 1
    first1 = Dict{UInt128,UInt128}(); amb = Dict{UInt128,Int}()                     # detectors -> logical of the lightest set, ambiguous sets
    level = [Dict{UInt128,UInt8}() for _ in 1:3]                                    # detectors -> set (bit mask over logical values) reached with exactly w faults
    add!(d, s, l) = (d[s] = get(d, s, 0x00) | (0x01 << l))
    for (s, l) in M; add!(level[1], s, Int(l)); end
    function hit(a, b)                                                              # same detectors, different logicals, in level a and b
        (x, y) = length(a) < length(b) ? (a, b) : (b, a)
        for (s, u) in x; v = get(y, s, 0x00); v != 0 && (u != v || count_ones(u) > 1) && return true; end
        false
    end
    hit(level[1], level[1]) && return 2
    for i in 1:n, j in i+1:n; add!(level[2], M[i][1] ⊻ M[j][1], Int(M[i][2] ⊻ M[j][2])); end
    wmax >= 3 && hit(level[1], level[2]) && return 3
    wmax >= 4 && hit(level[2], level[2]) && return 4
    wmax >= 5 || return wmax + 1
    n * (n - 1) * (n - 2) ÷ 6 <= 3 * 10^7 || throw(ArgumentError("min_faults: too many mechanisms ($n) for sets of three"))
    for i in 1:n, j in i+1:n
        s = M[i][1] ⊻ M[j][1]; l = M[i][2] ⊻ M[j][2]
        for k in j+1:n; v = get(level[2], s ⊻ M[k][1], 0x00); v != 0 && v != 0x01 << Int(l ⊻ M[k][2]) && return 5; add!(level[3], s ⊻ M[k][1], Int(l ⊻ M[k][2])); end
    end
    wmax >= 6 && any(count_ones(u) > 1 for u in values(level[3])) ? 6 : 7
end

"For circuits that no single fault breaks. Failure probability of an ideal (most likely class) decoder to second order in the rates: the lighter classes of every two-fault detector pattern that no single fault explains, summed."
function failure_pairs(D)
    M = [(k[1], Int(k[2]), p) for (k, p) in D]; W = Dict{UInt128,NTuple{4,Float64}}(); one = Dict(m[1] => m[2] for m in M); f = 0.0
    for i in eachindex(M), j in 1:i-1
        s = M[i][1] ⊻ M[j][1]; l = M[i][2] ⊻ M[j][2]; p = M[i][3] * M[j][3]
        s == 0 || haskey(one, s) ? (l != get(one, s, 0) && (f += p)) : (w = get(W, s, (0.0, 0.0, 0.0, 0.0)); W[s] = Base.setindex(w, w[l+1] + p, l + 1))
    end
    f + sum(sum(w) - maximum(w) for w in values(W); init = 0.0)
end

# ------------------------------------------------------------------ decoder
"""TableDecoder(D; order = 2) : detectors -> most likely logical flip, from all sets of up to `order` mechanisms, the probabilities of sets with equal effect added. Detectors that are not in the table are
looked up again with one, then two mechanisms taken out, so sets of up to order + 2 faults are matched."""
struct TableDecoder
    table::Dict{UInt128,Tuple{UInt8,Float64}}; M::Vector{Tuple{UInt128,Int,Float64}}; order::Int
end
function TableDecoder(D::Dict; order::Int = 2)
    M = [(k[1], Int(k[2]), p / (1 - p)) for (k, p) in D]; sort!(M; by = m -> -m[3]); W = Dict{UInt128,NTuple{4,Float64}}(UInt128(0) => (1.0, 0.0, 0.0, 0.0)); n = length(M)
    order == 3 && sizehint!(W, n^3 ÷ 8)
    add(s, l, p) = (w = get(W, s, (0.0, 0.0, 0.0, 0.0)); W[s] = Base.setindex(w, w[l+1] + p, l + 1); nothing)
    for i in 1:n
        a = M[i]; add(a...); order >= 2 || continue
        for j in i+1:n
            b = M[j]; p = a[3] * b[3]; s = a[1] ⊻ b[1]; l = a[2] ⊻ b[2]; add(s, l, p); order >= 3 || continue
            for k in j+1:n; c = M[k]; add(s ⊻ c[1], l ⊻ c[2], p * c[3]); end
        end
    end
    TableDecoder(Dict(s => (UInt8(argmax(w) - 1), maximum(w)) for (s, w) in W), M, order)
end
"Predicted logical flip; `missing` when no set of up to order + 2 faults explains the detectors (counted as a failure)."
function decode(t::TableDecoder, s)
    v = get(t.table, s, nothing); v === nothing || return v[1]
    w = (0.0, 0.0, 0.0, 0.0)
    for m in t.M; v = get(t.table, s ⊻ m[1], nothing); v === nothing || (l = (Int(v[1]) ⊻ m[2]) + 1; w = Base.setindex(w, w[l] + v[2] * m[3], l)); end
    sum(w) > 0 && return UInt8(argmax(w) - 1)
    for i in eachindex(t.M), j in 1:i-1
        a, b = t.M[i], t.M[j]; v = get(t.table, s ⊻ a[1] ⊻ b[1], nothing); v === nothing || (l = (Int(v[1]) ⊻ a[2] ⊻ b[2]) + 1; w = Base.setindex(w, w[l] + v[2] * a[3] * b[3], l))
    end
    sum(w) > 0 ? UInt8(argmax(w) - 1) : missing
end

"""sample_memory(circ, T, noise, dx, dz; shots, seed) -> (failures, unmatched, shots): Pauli-frame Monte Carlo of the noisy rounds and a noiseless final readout. A shot fails if either memory (logical X or
logical Z, any of the k qubits) is decoded wrongly or its detectors are not in the table. Because the circuit is Clifford, the effects of errors add: only errors are drawn."""
function sample_memory(circ::Circuit, T, n::Noise, dx::TableDecoder, dz::TableDecoder; shots::Int, seed::Int = 1)
    G = Dict{Float64,Vector{Int}}(); for (i, o) in enumerate(circ.ops); p = rate(o, n); p > 0 && push!(get!(G, p, Int[]), i); end
    groups = collect(G); nt = max(1, min(64, shots ÷ 1000)); fail = zeros(Int, nt); miss = zeros(Int, nt)
    Threads.@threads for c in 1:nt
        rng = Xoshiro(hash((seed, c))); m = shots ÷ nt + (c <= shots % nt)
        for _ in 1:m
            a = b = d = e = UInt128(0)
            for (p, v) in groups
                L = log1p(-p); i = 0
                while true
                    i += 1 + floor(Int, min(log(rand(rng)) / L, 1e9)); i <= length(v) || break
                    t = T[v[i]]; x = t[rand(rng, 1:length(t))]; a ⊻= x[1]; b ⊻= x[2]; d ⊻= x[3]; e ⊻= x[4]
                end
            end
            u = decode(dx, a); w = decode(dz, d)
            if u === missing || w === missing; miss[c] += 1; fail[c] += 1; elseif u != b || w != e; fail[c] += 1; end
        end
    end
    (failures = sum(fail), unmatched = sum(miss), shots = shots)
end
"Wilson 95 % interval of a proportion."
function wilson(k, n; z = 1.959964)
    p = k / n; d = 1 + z^2 / n; c = (p + z^2 / 2n) / d; h = z / d * sqrt(p * (1 - p) / n + z^2 / 4n^2); (k == 0 ? 0.0 : c - h, c + h)
end

# ------------------------------------------------------------------ state vector, in place
"State of n qubits, 2^n amplitudes; qubit q is bit q of the index. Gates overwrite the array: no second copy."
struct State{A,B}
    n::Int; v::A; backend::B
end
function State(backend, n::Int; T = ComplexF32)
    v = KA.allocate(backend, T, Int64(1) << n); s = State(n, v, backend); reset_state!(s)
end
@kernel fill0!(v) = (i = @index(Global, NTuple); k = lin(i, Val(16)); @inbounds v[k+1] = k == 0 ? one(eltype(v)) : zero(eltype(v)))
@inline lin(i, ::Val{B}) where {B} = (Int64(i[2]) - 1) << B | (Int64(i[1]) - 1)       # two-dimensional ranges keep each extent below 2^31
grid(m) = m >= 16 ? (1 << 16, 1 << (m - 16)) : (1 << m, 1)
reset_state!(s::State) = (fill0!(s.backend)(s.v; ndrange = grid(s.n)); KA.synchronize(s.backend); s)
@inline spread(k, q) = ((k >> q) << (q + 1)) | (k & ((Int64(1) << q) - 1))            # insert a 0 bit at position q
@kernel function g1!(v, q, a, b, c, d)
    i = @index(Global, NTuple); k = spread(lin(i, Val(16)), q); l = k | (Int64(1) << q)
    @inbounds begin x = v[k+1]; y = v[l+1]; v[k+1] = a * x + b * y; v[l+1] = c * x + d * y; end
end
@kernel function gx!(v, q, lo, hi, c)                                                  # swap the target pair where the control bit is 1
    i = @index(Global, NTuple); k = spread(spread(lin(i, Val(16)), lo), hi) | (Int64(1) << c); l = k | (Int64(1) << q)
    @inbounds begin x = v[k+1]; v[k+1] = v[l+1]; v[l+1] = x; end
end
@kernel function gz!(v, lo, hi)
    i = @index(Global, NTuple); k = spread(spread(lin(i, Val(16)), lo), hi) | (Int64(1) << lo) | (Int64(1) << hi)
    @inbounds v[k+1] = -v[k+1]
end
@kernel function proj!(v, q, keep, f)
    i = @index(Global, NTuple); k = spread(lin(i, Val(16)), q); o = Int64(1) << q
    @inbounds begin v[(k|(keep*o))+1] *= f; v[(k|((1-keep)*o))+1] = zero(eltype(v)); end
end
"2 x 2 unitary U on qubit q."
function gate1!(s::State, U::AbstractMatrix, q)
    T = eltype(s.v); g1!(s.backend)(s.v, q, T(U[1, 1]), T(U[1, 2]), T(U[2, 1]), T(U[2, 2]); ndrange = grid(s.n - 1)); s
end
cnot!(s::State, c, t) = (gx!(s.backend)(s.v, t, minmax(c, t)..., c; ndrange = grid(s.n - 2)); s)
cz!(s::State, a, b) = (gz!(s.backend)(s.v, minmax(a, b)...; ndrange = grid(s.n - 2)); s)
const HG = [1 1; 1 -1] ./ sqrt(2); const XG = [0 1; 1 0]; const YG = [0 -im; im 0]; const ZG = [1 0; 0 -1]
rot(th, ph) = [cos(th / 2) -cis(-ph)*sin(th / 2); cis(ph)*sin(th / 2) cos(th / 2)]

# Sums over 2^n terms in single precision are taken in blocks of 2^14 and added in double precision.
@kernel function blocksum!(out, @Const(v), mode, a, b, q)
    j = @index(Global, Linear); s = 0.0; B = Int64(length(v)) ÷ length(out); base = (Int64(j) - 1) * B
    for t in Int64(0):B-1
        k = base + t
        if mode == 1                                                # weight of qubit q = 1
            (k >> q) & 1 == 1 && (@inbounds s += Float64(abs2(v[k+1])))
        elseif mode == 2                                            # norm
            @inbounds s += Float64(abs2(v[k+1]))
        else                                                        # Re or Im of <v| X^a Z^b |v>
            @inbounds w = conj(ComplexF64(v[(k⊻a)+1])) * ComplexF64(v[k+1]); w = isodd(count_ones(k & b)) ? -w : w; s += mode == 3 ? real(w) : imag(w)
        end
    end
    @inbounds out[j] = s
end
function total(s::State, mode, a = 0, b = 0, q = 0)
    out = KA.allocate(s.backend, Float64, 1 << max(0, s.n - 14)); blocksum!(s.backend)(out, s.v, mode, Int64(a), Int64(b), q; ndrange = length(out)); KA.synchronize(s.backend); sum(Array(out))
end
norm2(s::State) = total(s, 2)
prob1(s::State, q) = total(s, 1, 0, 0, q)
"Project qubit q on `bit`, whose probability is p, and normalise."
project!(s::State, q, b, p) = (proj!(s.backend)(s.v, q, Int64(b), real(eltype(s.v))(1 / sqrt(p)); ndrange = grid(s.n - 1)); s)
"Measure qubit q; the outcome is drawn with `rng`."
function measure!(s::State, q, rng)
    p = prob1(s, q); b = rand(rng) < p ? 1 : 0; project!(s, q, b, b == 1 ? p : 1 - p); b
end
"Expectation value of the Hermitian Pauli product with X part x and Z part z (Y where both)."
function pauli_expect(s::State, x, z)
    y = count_ones(x & z) % 4; r = total(s, 3, x, z); i = total(s, 4, x, z); real(complex(r, i) * im^y)
end
amplitude(s::State, k) = ComplexF64(Array(view(s.v, k+1:k+1))[1])

# ------------------------------------------------------------------ encoding
"CNOTs that spread seed qubits over the logical X words and pivots over the X checks: |psi> on the seeds, the rest 0 -> encoded |psi>."
function encoder(c::CSSCode)
    H = copy(c.H); piv = Int[]
    for i in eachindex(H)
        p = trailing_zeros(H[i]); push!(piv, p); for j in eachindex(H); j != i && bit(H[j], p) == 1 && (H[j] ⊻= H[i]); end
    end
    L = map(c.LX) do l; for (h, p) in zip(H, piv); bit(l, p) == 1 && (l ⊻= h); end; l; end
    L = copy(L); seeds = Int[]; mix = Tuple{Int,Int}[]                               # seeds: a private coordinate for every logical word
    for i in eachindex(L)
        q = findfirst(q -> bit(L[i], q) == 1 && all(j == i || bit(L[j], q) == 0 for j in eachindex(L)), 0:c.n-1); q === nothing && error("no private coordinate"); push!(seeds, q - 1)
    end
    (H = H, piv = piv, L = L, seeds = seeds)
end
function encode_ops(c::CSSCode)
    e = encoder(c); g = Tuple{Symbol,Int,Int}[]
    for (l, q) in zip(e.L, e.seeds), t in support(l); t != q && push!(g, (:C, q, t)); end
    for p in e.piv; push!(g, (:H, p, 0)); end
    for (h, p) in zip(e.H, e.piv), t in support(h); t != p && push!(g, (:C, p, t)); end
    g, e.seeds
end
apply!(s::State, g) = (for (k, a, b) in g; k === :H ? gate1!(s, HG, a) : cnot!(s, a, b); end; s)
"Encode the states with Bloch angles `ang` = [(theta, phi), ...] (one per logical qubit), starting from |0...0>, and entangle the logical qubits with a controlled phase of `chi` if k = 2 (not a Clifford state)."
function encode!(s::State, c::CSSCode, ang; chi = 0.0)
    g, q = encode_ops(c); for (a, t) in zip(ang, q); gate1!(s, rot(a...), t); end
    c.k == 2 && chi != 0 && cphase!(s, q..., chi); apply!(s, g)
end
function cphase!(s::State, a, b, chi)                                # exp(i chi) on |11> from Clifford + rotations
    P(x) = [1 0; 0 cis(x)]; gate1!(s, P(chi / 2), a); gate1!(s, P(chi / 2), b); cnot!(s, a, b); gate1!(s, P(-chi / 2), b); cnot!(s, a, b)
end
"Undo the encoding; the logical state is then on the seed qubits. Returns its 2^k amplitudes (all others vanish for a state in the code space with ancillas 0)."
function unencode!(s::State, c::CSSCode)
    g, q = encode_ops(c); apply!(s, reverse(g)); [amplitude(s, sum(Int64(1) << q[j] for j in 1:c.k if m >> (j - 1) & 1 == 1; init = Int64(0))) for m in 0:(1<<c.k)-1]
end
"The 2^k amplitudes that `encode!` puts on the logical qubits."
function logical_target(c::CSSCode, ang; chi = 0.0)
    v = ComplexF64[1]; for (t, p) in ang; v = kron([cos(t / 2), cis(p) * sin(t / 2)], v); end; c.k == 2 && (v[4] *= cis(chi)); v
end

"""run_protocol(s, circ, T, noise, dx, dz; ang, chi, rng, faults, log) -> NamedTuple. The whole protocol on the state vector: encode a non-Clifford state, run the noisy rounds gate by gate with real measurements, a noiseless
round for the final checks, decode, correct, undo the encoding, compare. `faults` = list of (operation, choice) replaces the random errors. Also returns what the Pauli-frame table predicts for the same errors."""
function run_protocol(s::State, circ::Circuit, T, n::Noise, dx, dz; ang, chi = 0.0, rng = Xoshiro(1), faults = nothing, log = nothing)
    c = circ.code; r = length(c.H); s.n >= c.n + circ.na || throw(ArgumentError("need $(c.n + circ.na) qubits")); reset_state!(s); encode!(s, c, ang; chi); gates = 0
    say(m) = log === nothing || log(m)
    M = zeros(Int, circ.nmeas); hit = faults === nothing ? Tuple{Int,Int}[] : collect(faults); byop = Dict(hit)
    pred = (UInt128(0), UInt128(0), UInt128(0), UInt128(0)); known = zeros(Int, s.n)                    # last measured value of each ancilla: reset by X
    function pauli!(x, z); for q in 0:c.n+circ.na-1; a, b = bit(x, q), bit(z, q); a + b == 0 || gate1!(s, a == 1 ? (b == 1 ? YG : XG) : ZG, q); end; end
    function doop!(o, i, noisy)
        ch = nothing
        if noisy
            if faults === nothing; rand(rng) < rate(o, n) && (k = rand(rng, 1:length(T[i])); push!(hit, (i, k)); ch = k); else; ch = get(byop, i, nothing); end
        end
        if o.kind === :H; gate1!(s, HG, o.a); gates += 1
        elseif o.kind === :C; cnot!(s, o.a, o.b); gates += 1
        elseif o.kind === :R; known[o.a+1] == 1 && gate1!(s, XG, o.a); known[o.a+1] = 0
        elseif o.kind === :M
            b = measure!(s, o.a, rng); known[o.a+1] = b; gates += 1
            noisy ? (M[o.m] = b) : (F[o.m] = b)
        end
        if ch !== nothing
            x, z, flip = choices(o)[ch]; flip ? (M[o.m] ⊻= 1) : pauli!(x, z); pred = map(⊻, pred, T[i][ch])
        end
    end
    F = zeros(Int, 2r)
    for (i, o) in enumerate(circ.ops); doop!(o, i, true); o.kind === :M && o.m % r == 0 && say(@sprintf("round %d, %s checks: %s", (o.m - 1) ÷ 2r + 1, isodd((o.m - 1) ÷ r) ? "Z" : "X", join(M[o.m-r+1:o.m]))); end
    clean = memory_circuit(c, 1; na = circ.na); for o in clean.ops; o.kind === :I || doop!(o, 0, false); end
    for j in 1:circ.na; o = c.n + j - 1; known[o+1] == 1 && gate1!(s, XG, o); end
    det(h) = (d = UInt128(0); p = zeros(Int, r); for t in 1:circ.rounds; v = M[(2(t-1)+h-1)*r .+ (1:r)]; for j in 1:r; d |= UInt128(v[j] ⊻ p[j]) << ((t - 1) * r + j - 1); end; p = v; end;
              for j in 1:r; d |= UInt128(p[j] ⊻ F[(h-1)*r+j]) << (circ.rounds * r + j - 1); end; d)
    sx, sz = det(1), det(2); ux = decode(dx, sx); uz = decode(dz, sz)
    # correction: any Pauli with the final syndrome, then the logical flip that the decoder adds to the one this Pauli implies
    ez = fix(c, F[1:r], ux === missing ? UInt8(0) : ux, c.LX, c.LZ); ex = fix(c, F[r+1:2r], uz === missing ? UInt8(0) : uz, c.LZ, c.LX); pauli!(ex, ez); say("decoded and corrected")
    amp = unencode!(s, c); tgt = logical_target(c, ang; chi); fid = abs2(dot(tgt, amp)); KA.synchronize(s.backend)
    (fidelity = fid, amplitudes = amp, target = tgt, detectors = (sx, sz), predicted = pred, matches = (sx, sz) == (pred[1], pred[3]), faults = hit, gates = gates,
     success_frame = ux !== missing && uz !== missing && ux == pred[2] && uz == pred[4])
end
"Data-qubit mask with syndrome `s` on the checks and logical bits `l` measured against `L` (partners `K`)."
function fix(c::CSSCode, s, l, L, K)
    w = solve_syndrome(c.H, s, c.n)
    for j in 1:c.k; odd(w & L[j]) != (l >> (j - 1) & 1 == 1) && (w ⊻= K[j]); end
    w
end
function solve_syndrome(H, s, n)
    A = [odd(h & (UInt32(1) << q)) for h in H, q in 0:n-1]; b = [x == 1 for x in s]; r = length(H); piv = zeros(Int, r); row = 1
    for q in 1:n
        row > r && break; p = findfirst(i -> A[i, q], row:r); p === nothing && continue; p += row - 1
        A[[row, p], :] = A[[p, row], :]; b[[row, p]] = b[[p, row]]
        for i in 1:r; i != row && A[i, q] && (A[i, :] .⊻= A[row, :]; b[i] ⊻= b[row]); end
        piv[row] = q; row += 1
    end
    foldl(|, (UInt32(1) << (piv[i] - 1) for i in 1:r if b[i]); init = UInt32(0))
end
end # module
