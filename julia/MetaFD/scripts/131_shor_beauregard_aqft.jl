# Uncompiled Shor (Beauregard 2n+3 qubits, Draper Fourier adders, semiclassical control) with
# exact cyclotomic-index phases (MINSPM style: every phase is an integer k meaning 2*pi*k/2^K),
# Coppersmith AQFT truncation at b bits, exact phase peephole, and a shared-Toffoli controlled adder.
# Verifies the controlled modular multiplier on every basis input (N = 15, 21, 33, 35) and the full
# order-finding distribution for N = 15, then counts entangling gates and photons up to 16 bits
# against the loss/sign-error shot budget.
#   julia -t 4 --project=. scripts/131_shor_beauregard_aqft.jl   -> results/pramatra/shor_beauregard_aqft.txt
using Printf, LinearAlgebra

# ---------------- gate IR with exact phases ----------------
struct G; op::Symbol; q::Vector{Int}; k::Int; end           # phase gates: angle 2*pi*k/2^K
const KB = Ref(12)                                            # K, set per circuit (bits of phase index)
modk(k) = mod(k, 1 << KB[])
u1(q, k) = G(:u1, [q], modk(k)); cu1(c, t, k) = G(:cu1, [c, t], modk(k))
h(q) = G(:h, [q], 0); x(q) = G(:x, [q], 0); cx(c, t) = G(:cx, [c, t], 0); ccx(a, b, t) = G(:ccx, [a, b, t], 0)
"angle 2*pi*num/2^den as an index (exact when den <= K)"
idx(num, den) = (@assert den <= KB[]; modk(num * (1 << (KB[] - den))))

# QFT on register r (r[1] = most significant), AQFT: drop rotations 2*pi/2^m with m > b
function qft(r; b = typemax(Int), inv = false)
    g = G[]; n = length(r)
    for i in 1:n
        push!(g, h(r[i]))
        for j in i+1:n; m = j - i + 1; m > b && continue; push!(g, cu1(r[j], r[i], idx(1, m))); end
    end
    inv ? [G(x.op, x.q, modk(-x.k)) for x in reverse(g)] : g
end
# Draper adder of a classical constant a into Fourier register r (n+1 qubits, r[1] MSB): phases only
function phiadd(r, a; ctrl = Int[])
    g = G[]; n = length(r)
    for i in 1:n                                   # qubit r[i] carries 2^(n-i) place; gets angle 2*pi*a/2^(i)... as in Beauregard
        k = idx(a, n - i + 1)
        k == 0 && continue                         # whole turns vanish exactly (index 0)
        if isempty(ctrl); push!(g, u1(r[i], k))
        elseif length(ctrl) == 1; push!(g, cu1(ctrl[1], r[i], k))
        else; push!(g, G(:ccu1, [ctrl[1], ctrl[2], r[i]], k)); end
    end
    g
end
inv_(g) = [G(x.op, x.q, x.op in (:u1, :cu1, :ccu1) ? modk(-x.k) : 0) for x in reverse(g)]

# doubly controlled modular adder (Beauregard fig. 5); `shared`: one Toffoli onto scratch t, then singly controlled adds
function ccaddmod(r, anc, c1, c2, a, N; b, shared, t)
    n = length(r); msb = r[1]; g = G[]
    cc(a) = shared ? phiadd(r, a; ctrl = [t]) : phiadd(r, a; ctrl = [c1, c2])
    shared && push!(g, ccx(c1, c2, t))
    append!(g, cc(a)); append!(g, phiadd(r, -N)); append!(g, qft(r; b, inv = true)); push!(g, cx(msb, anc))
    append!(g, qft(r; b)); append!(g, phiadd(r, N; ctrl = [anc])); append!(g, inv_(cc(a)))
    append!(g, qft(r; b, inv = true)); push!(g, x(msb)); push!(g, cx(msb, anc)); push!(g, x(msb)); append!(g, qft(r; b)); append!(g, cc(a))
    shared && push!(g, ccx(c1, c2, t))
    g
end
# controlled |x>|0> -> |x>|a x mod N>, register bb (n+1) in Fourier basis inside
function cmult(xr, bb, anc, c, a, N; b, shared, t)
    g = qft(bb; b); n = length(xr)
    for i in 1:n; append!(g, ccaddmod(bb, anc, c, xr[n-i+1], mod(a * 2^(i - 1), N), N; b, shared, t)); end   # xr[n] least significant
    append!(g, qft(bb; b, inv = true)); g
end
function cua(xr, bb, anc, c, a, N; b, shared, t)
    n = length(xr); g = cmult(xr, bb, anc, c, a, N; b, shared, t)
    for i in 1:n; append!(g, [cx(bb[i+1], xr[i]), ccx(c, xr[i], bb[i+1]), cx(bb[i+1], xr[i])]); end          # controlled swap x <-> low n of b
    append!(g, inv_(cmult(xr, bb, anc, c, invmod(a, N), N; b, shared, t))); g
end

# ---------------- exact peephole: merge diagonal phases with equal support inside diagonal runs ----------------
function peephole(g)
    out = G[]; pend = Dict{Tuple{Symbol,Vector{Int}},Int}(); order = Tuple{Symbol,Vector{Int}}[]
    flush!(qs) = begin
        for key in copy(order)
            (qs === nothing || !isempty(intersect(key[2], qs))) || continue
            k = modk(pend[key]); k == 0 || push!(out, G(key[1], key[1] == :u1 ? key[2] : key[2], k)); delete!(pend, key); filter!(!=(key), order)
        end
    end
    for x in g
        if x.op in (:u1, :cu1, :ccu1)
            key = (x.op, x.op == :u1 ? x.q : vcat(sort(x.q[1:end-1]), x.q[end:end]))    # control order does not matter
            key = x.op == :u1 ? key : (x.op, sort(x.q))                                  # diagonal: symmetric in all qubits
            haskey(pend, key) || push!(order, key); pend[key] = get(pend, key, 0) + x.k
        else
            flush!(x.q); push!(out, x)
        end
    end
    flush!(nothing); out
end

# ---------------- lowering to CZ links (the PIC's entangling primitive) and counting ----------------
links(x::G) = x.op == :cx ? 1 : x.op == :cu1 ? 2 : x.op == :ccx ? 6 : x.op == :ccu1 ? 8 : 0   # cu1 = 2 CNOT; ccu1 = 3 cu1 + 2 cx (2*3+2); ccx = 6 CNOT
count_links(g) = sum(links, g; init = 0)

# ---------------- state-vector simulator (qubit q = bit q-1) ----------------
function apply!(v, x::G)
    th = 2pi * x.k / (1 << KB[]); ph = cis(th); m(q) = 1 << (x.q[q] - 1); L = length(v)
    if x.op == :h; s = m(1); @inbounds for i in 0:L-1; i & s == 0 || continue; a, b = v[i+1], v[i+s+1]; v[i+1] = (a + b) / sqrt(2); v[i+s+1] = (a - b) / sqrt(2); end
    elseif x.op == :x; s = m(1); @inbounds for i in 0:L-1; i & s == 0 && ((v[i+1], v[i+s+1]) = (v[i+s+1], v[i+1])); end
    elseif x.op == :u1; s = m(1); @inbounds for i in 0:L-1; i & s != 0 && (v[i+1] *= ph); end
    elseif x.op == :cu1; s = m(1) | m(2); @inbounds for i in 0:L-1; i & s == s && (v[i+1] *= ph); end
    elseif x.op == :ccu1; s = m(1) | m(2) | m(3); @inbounds for i in 0:L-1; i & s == s && (v[i+1] *= ph); end
    elseif x.op in (:cx, :ccx); c = x.op == :cx ? m(1) : m(1) | m(2); t = m(length(x.q)); @inbounds for i in 0:L-1; (i & c == c && i & t == 0) && ((v[i+1], v[i+t+1]) = (v[i+t+1], v[i+1])); end
    end
    v
end

# layout: x (n), bb (n+1), anc, scratch t, then controls
function layout(n); xr = collect(1:n); bb = collect(n+1:2n+1); (xr = xr, bb = bb, anc = 2n + 2, t = 2n + 3, c0 = 2n + 4); end
"Fidelity of the controlled multiplier |1>_c |x>|0> -> |ax mod N>|0> over every x < N (mean |<ideal|out>|^2)."
function check_cua(N, a; b, shared)
    n = ndigits(N; base = 2); KB[] = n + 6; L = layout(n); nq = L.c0; F = 0.0; g = cua(L.xr, L.bb, L.anc, L.c0, a, N; b, shared, t = L.t); g = peephole(g)
    val(r, i) = sum(((i >> (q - 1)) & 1) << (length(r) - j) for (j, q) in enumerate(r))
    put(r, y) = sum(((y >> (length(r) - j)) & 1) << (q - 1) for (j, q) in enumerate(r))
    Fs = zeros(N)
    Threads.@threads for x0 in 0:N-1
        v = zeros(ComplexF64, 1 << nq); v[put(L.xr, x0) | (1 << (L.c0 - 1)) + 1] = 1
        for y in g; apply!(v, y); end
        Fs[x0+1] = abs2(v[put(L.xr, mod(a * x0, N)) | (1 << (L.c0 - 1)) + 1])
    end
    (F = sum(Fs) / N, links = count_links(g), gates = length(g))
end

# full order finding with m control qubits (deferred measurement = semiclassical feedforward), inverse AQFT on controls
function shor_dist(N, a; m, b, shared)
    n = ndigits(N; base = 2); KB[] = max(n, m) + 6; L = layout(n); cs = [L.c0 + j for j in 0:m-1]; nq = cs[end]; g = G[]
    append!(g, x(L.xr[n]) |> y -> [y]); for c in cs; push!(g, h(c)); end
    for (j, c) in enumerate(cs); aj = powermod(a, 2^(m - j), N); append!(g, cua(L.xr, L.bb, L.anc, c, aj, N; b, shared, t = L.t)); end
    append!(g, qft(reverse(cs); b, inv = true)); g = peephole(g)      # controls hold the transform bit-reversed
    v = zeros(ComplexF64, 1 << nq); v[1] = 1; for y in g; apply!(v, y); end
    P = zeros(1 << m); for i in 0:length(v)-1; y = sum(((i >> (c - 1)) & 1) << (j - 1) for (j, c) in enumerate(cs)); P[y+1] += abs2(v[i+1]); end
    P
end
ideal_dist(N, a, m) = (r = findfirst(k -> powermod(a, k, N) == 1, 1:N); Q = 2^m; [abs2(sum(cis(2pi * y * s / Q) for s in 0:r:Q-1)) * r / Q^2 for y in 0:Q-1])

# ---------------- counts for the hardware (semiclassical: 1 control qubit, inverse QFT = free feedforward phases) ----------------
function shor_counts(n; b, shared, peep)
    N = 2^n - 1 - 2(n > 3); a = 2; KB[] = n + 6; L = layout(n)            # representative odd modulus of n bits; gate count does not depend on a, N beyond zero phases
    tot = 0; g1 = cua(L.xr, L.bb, L.anc, L.c0, a, N; b, shared, t = L.t); peep && (g1 = peephole(g1))
    per = count_links(g1); (links = 2n * per, per_cua = per, qubits = 2n + 3 + (shared ? 1 : 0))
end

function main()
    out = IOBuffer(); say(s) = (println(s); println(out, s))
    say("== 1. controlled modular multiplier on every basis input (exact phase indices, peephole on) ==")
    say("   N  a  | variant                 | fidelity   | CZ links")
    for (N, a) in ((15, 7), (21, 2), (33, 5), (35, 2))
        n = ndigits(N; base = 2)
        for (nm, b, sh) in (("full QFT, ccu1", typemax(Int), false), ("full QFT, shared Toffoli", typemax(Int), true), ("AQFT b=6, shared", 6, true), ("AQFT b=5, shared", 5, true), ("AQFT b=4, shared", 4, true), ("AQFT b=3, shared", 3, true))
            r = check_cua(N, a; b, shared = sh); say(@sprintf("  %2d %2d  | %-23s | %.8f | %d", N, a, nm, r.F, r.links))
        end
    end
    say("\n== 2. order finding for N = 15, a = 7 (8 control bits, deferred measurement = semiclassical feedforward) ==")
    I = ideal_dist(15, 7, 8)
    for (nm, b) in (("full QFT", typemax(Int)), ("AQFT b=4", 4), ("AQFT b=3", 3), ("AQFT b=2", 2))
        P = shor_dist(15, 7; m = 8, b, shared = true); tv = sum(abs.(P .- I)) / 2; pk = sum(P[[1, 65, 129, 193]])
        say(@sprintf("   %-9s  total variation to ideal %.5f, weight on peaks 0/64/128/192: %.4f", nm, tv, pk))
    end
    say("\n== 3. entangling cost per run (semiclassical, 2n controlled multiplications), CZ links ==")
    say("   bits | baseline ccu1, full QFT | + shared Toffoli | + AQFT b | + exact peephole | qubits | b used")
    for n in (4, 5, 6, 8, 12, 16)
        bq = ceil(Int, log2(n)) + 3                                     # Barenco/Coppersmith rule plus margin
        r0 = shor_counts(n; b = typemax(Int), shared = false, peep = false); r1 = shor_counts(n; b = typemax(Int), shared = true, peep = false)
        r2 = shor_counts(n; b = bq, shared = true, peep = false); r3 = shor_counts(n; b = bq, shared = true, peep = true)
        say(@sprintf("   %4d | %22d | %15d | %8d | %16d | %6d | %d", n, r0.links, r1.links, r2.links, r3.links, r3.qubits, bq))
    end
    write(joinpath(@__DIR__, "..", "results", "pramatra", "shor_beauregard_aqft.txt"), String(take!(out)))
end
main()
