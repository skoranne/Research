# QPUQEC: which error-correcting codes suit the one-way photonic processor? Add-on, no dependencies.  using .QPUQEC
#
# Codes are CSS codes given by binary check matrices HX, HZ. The processor would run a code as a layered cluster state ("foliation"): every data qubit is a chain of nodes, every check a node linked to its data qubits in every second layer.
# Error model: photon loss ONLY, with probability eps per detected photon. A lost photon is seen (a click is missing), so its place is known: an erasure.
#   * A node |0..0> + |1..1> has one photon for its read and `spare` photons for each link. Every one of them is detected in the end (photons that no link needed are read too: an unseen one would spoil the phase). If one is lost the phase of the node is unknown: the node is erased.
#   * A link is tried until it succeeds (probability 1/2 each). If the partner's photon of one of those tries is lost, or if no try succeeds with the spare photons, the node is erased as well.
# Nodes of one kind (primal or dual) are only linked to nodes of the other kind, so their erasures are independent. An erased set is fatal if it holds a logical operator; that is decided exactly by linear algebra, so the decoder is the best possible.
# Second model (last section): guarded leaves (qpuleaf.jl) instead of spare photons on the node, and sign errors that nobody sees (photons that are not quite alike) on top of the losses. Then a decoder is needed: belief propagation, and
# ordered statistics where it does not settle (BP+OSD-0). It is not the best possible decoder, so these failure rates are upper bounds within the model.
# Not in the model: the failures of making the nodes and leaves, wrong clicks, errors that hit several nodes at once, loss while waiting.
module QPUQEC
using Random
export Code, fano_bicycle, fano_search, distance_bound, photons_per_round, projective, projective_even, surface, bicycle, hypergraph, k_logical, erased_node, logical_failure, difference_set, distance_upto, gf2rank, chip_partition, seam_links, guarded_link, guarded_node, sign_error, logical_failure_noisy, photons_guarded

const Bits = Vector{UInt64}
pack(M::AbstractMatrix) = [(v = zeros(UInt64, cld(size(M, 2), 64)); for j in axes(M, 2); isodd(M[i, j]) && (v[(j-1)>>6+1] |= UInt64(1) << ((j - 1) & 63)); end; v) for i in axes(M, 1)]
lead(v::Bits) = (for k in eachindex(v); v[k] != 0 && return 64(k - 1) + trailing_zeros(v[k]) + 1; end; 0)
"Reduce the rows against each other (in place); returns the independent rows with their leading columns."
function reduce!(rows::Vector{Bits}, piv = Dict{Int,Bits}())
    for v in rows; l = lead(v); while l > 0 && haskey(piv, l); v .⊻= piv[l]; l = lead(v); end; l > 0 && (piv[l] = v); end; piv
end
gf2rank(M) = length(reduce!(pack(M)))
"Basis of the vectors x with M x = 0, as rows of a 0/1 matrix."
function nullspace2(M)
    A = Matrix{Bool}(isodd.(M)); m, n = size(A); r = 0; pc = Int[]
    for j in 1:n; i = findfirst(view(A, r+1:m, j)); i === nothing && continue; i += r; r += 1; A[[r, i], :] = A[[i, r], :]; for t in 1:m; t != r && A[t, j] && (A[t, :] .⊻= A[r, :]); end; push!(pc, j); r == m && break; end
    fr = setdiff(1:n, pc); N = zeros(Bool, length(fr), n); for (a, j) in enumerate(fr); N[a, j] = true; for (i, p) in enumerate(pc); N[a, p] = A[i, j]; end; end; N
end
struct Code; name::String; HX::Matrix{Bool}; HZ::Matrix{Bool}; d::Int; end          # d: distance (proved or from the literature)
Base.length(c::Code) = size(c.HX, 2)
function Code(name, HX, HZ, d::Int, ::Val{:check}); any(isodd, Int.(HX) * Int.(HZ)') && error("$name: checks do not commute"); Code(name, Matrix{Bool}(HX), Matrix{Bool}(HZ), d); end
k_logical(c::Code) = length(c) - gf2rank(c.HX) - gf2rank(c.HZ)
"X-type logical operators modulo the X checks (rows): a Z-type error that violates no check does harm exactly when it shares an odd number of qubits with one of them."
function logicals(c::Code); piv = reduce!(pack(c.HX)); N = nullspace2(c.HZ); L = Int[]; for i in axes(N, 1); n0 = length(piv); reduce!(pack(N[i:i, :]), piv); length(piv) > n0 && push!(L, i); end; N[L, :]; end

# ---------------------------------------------------------------- codes from the projective plane
"Perfect difference set of order q = 2, 4, 8, 16: the points of one line of PG(2, q) when points are numbered along a Singer cycle."
function difference_set(q)
    s = Int(log2(q)); m = 3s; poly = Dict(3 => 0b1011, 6 => 0b1000011, 9 => 0b1000010001, 12 => 0b1000001010011)[m]; N = q^2 + q + 1; e = zeros(Int, 2^m - 1); x = 1; for i in eachindex(e); e[i] = x; x <<= 1; x >> m & 1 == 1 && (x ⊻= poly); end      # powers of a generator of GF(q^3)
    mul(a, b) = (r = 0; while b > 0; b & 1 == 1 && (r ⊻= a); a <<= 1; a >> m & 1 == 1 && (a ⊻= poly); b >>= 1; end; r); tr(a) = (t = a; u = a; for _ in 1:2; for _ in 1:s; u = mul(u, u); end; t ⊻= u; end; t)                               # trace to GF(q): its zeros are a line
    [i for i in 0:N-1 if tr(e[i+1]) == 0]
end
circulant(D, N) = [mod(j - i, N) in D for i in 0:N-1, j in 0:N-1]
"Lines of PG(2, q), q even, each with one extra common qubit. Two lines meet in one point, so with the extra qubit any two checks share two qubits: X and Z checks commute. n = q^2+q+2, distance q+2 (proof in the paper), check weight q+2."
function projective(q); D = difference_set(q); N = q^2 + q + 1; H = hcat(circulant(D, N), trues(N)); Code("PG(2,$q)", H, H, q + 2, Val(:check)); end
"The same plane without the extra qubit: checks are sums of two lines (weight 2q), cyclic shifts of one pattern. Distance q+1; q = 2 is the Steane code."
function projective_even(q); D = difference_set(q); N = q^2 + q + 1; A = circulant(D, N); H = A .⊻ circshift(A, (1, 0)); Code("PG(2,$q) even", H, H, q + 1, Val(:check)); end

# ---------------------------------------------------------------- codes to compare with
"Rotated surface code of odd distance d."
function surface(d)
    X = Vector{Int}[]; Z = Vector{Int}[]; id(i, j) = i * d + j + 1
    for i in 0:d, j in 0:d; p = [id(a, b) for (a, b) in ((i - 1, j - 1), (i - 1, j), (i, j - 1), (i, j)) if 0 <= a < d && 0 <= b < d]; x = isodd(i + j); (length(p) == 4 || (length(p) == 2 && ((i in (0, d)) == x))) && push!(x ? X : Z, p); end
    M(S) = [j in p for p in S, j in 1:d^2]; Code("surface d=$d", M(X), M(Z), d, Val(:check))
end
"Bivariate bicycle codes [[72,12,6]] and [[144,12,12]] of Bravyi et al. (2024)."
function bicycle(l, m, d); S(n) = [mod(i + 1, n) == j for i in 0:n-1, j in 0:n-1]; I_(n) = [i == j for i in 1:n, j in 1:n]; x = kron(S(l), I_(m)); y = kron(I_(l), S(m)); p(M, k) = isodd.(Int.(M)^k); A = p(x, 3) .⊻ p(y, 1) .⊻ p(y, 2); B = p(y, 3) .⊻ p(x, 1) .⊻ p(x, 2); Code("bicycle", hcat(A, B), hcat(B', A'), d, Val(:check)); end
"Hypergraph product of the plane's Levi graph with itself (all checks stay light when the code grows by taking larger products); d = distance of the classical code of the plane, q+2."
function hypergraph(q); D = difference_set(q); N = q^2 + q + 1; H = Int.(circulant(D, N)); E = [i == j ? 1 : 0 for i in 1:N, j in 1:N]; Code("PG(2,$q) product", isodd.(hcat(kron(H, E), kron(E, H'))), isodd.(hcat(kron(E, H), kron(H', E))), q + 2, Val(:check)); end

"""Lifted Fano plane: two circulant blocks of size N = 7m whose rows {0, a1, a2} and {0, b1, b2} are, modulo 7, lines of the Fano plane through the point 0. The check graph is then an m-fold cover of graphs made of the plane's point-line graph:
every check has 6 qubits and every qubit 3 checks of each kind whatever N, and the common factor 1 + x + x^3 of both polynomials gives at least 6 logical qubits. (A subfamily of the generalized bicycle codes.)"""
function fano_bicycle(N, a, b; d = 0); L = ((1, 3), (2, 6), (4, 5)); N % 7 == 0 || error("N must be a multiple of 7"); for p in (a, b); Tuple(sort([mod.(p, 7)...])) in L || error("$p is not a line through 0"); end
    A = circulant((0, a...), N); B = circulant((0, b...), N); Code("Fano x$(N ÷ 7) $a $b", hcat(A, B), hcat(B', A'), d, Val(:check)); end
"""Upper bound on the distance (both kinds) by random information sets: the lightest logical operator met in `tries` random reductions."""
function distance_bound(c::Code; tries = 200, seed = 1)
    rng = Xoshiro(seed); best = length(c); for (H, S) in ((c.HX, c.HZ), (c.HZ, c.HX)); piv = reduce!(pack(S)); K = nullspace2(H)
        for _ in 1:tries; p = randperm(rng, length(c)); R = rref(K[:, p]); for i in axes(R, 1); w = count(view(R, i, :)); 0 < w < best || continue; v = zeros(Bool, 1, length(c)); v[1, p] = R[i, :]; l = length(piv); length(reduce!(pack(v), copy(piv))) > l && (best = w); end; end; end; best
end
function rref(M); A = Matrix{Bool}(M); r = 0; for j in axes(A, 2); i = findfirst(view(A, r+1:size(A, 1), j)); i === nothing && continue; i += r; r += 1; if i != r; A[[r, i], :] = A[[i, r], :]; end; for t in axes(A, 1); t != r && A[t, j] && (A[t, :] .⊻= A[r, :]); end; r == size(A, 1) && break; end; A; end
"Search of the lifted Fano planes of block size N: `count` random pairs, the one with the largest distance bound (upper bound of the distance)."
function fano_search(N; count = 60, seed = 1, tries = 20)
    rng = Xoshiro(seed); L = ((1, 3), (2, 6), (4, 5)); pick() = (l = rand(rng, L); Tuple(l[i] + 7rand(rng, 0:N÷7-1) for i in 1:2)); C = [fano_bicycle(N, pick(), pick()) for _ in 1:count]; D = zeros(Int, count)
    Threads.@threads for i in 1:count; D[i] = distance_bound(C[i]; tries); end; i = argmax(D); c = C[i]; Code(c.name, c.HX, c.HZ, distance_bound(c; tries = 20tries))
end
"Photons read for one round of checks of both kinds (two layers of the cluster state), all spare photons included."
photons_per_round(c::Code; spare = 6) = sum(1 + spare * (2 + sum(view(H, :, j))) for H in (c.HX, c.HZ) for j in 1:length(c)) + sum(1 + spare * sum(view(H, i, :)) for H in (c.HX, c.HZ) for i in axes(H, 1))

# ---------------------------------------------------------------- loss
"Probability that a node with `links` links and `spare` photons for each is erased at a loss eps per photon."
function erased_node(eps, links; spare = 6); q = (1 - eps) / 2; 1 - (1 - eps)^(1 + spare * links) * sum(j -> q^j, 1:spare)^links; end
"""logical_failure(code, eps; T, N, rng) -> (chance that the block of T rounds loses any logical operator, mean number of lost logical qubits), for one of the two kinds of logical operators.
Unknowns: Z-type error of data qubit j in round t, wrong result of X check i between rounds t and t+1. Round 1 and T are bounded by perfect checks."""
function logical_failure(c::Code, eps; T = c.d, N = 1000, seed = 1, spare = 6, L = logicals(c))
    m, n = size(c.HX); cz = vec(sum(c.HZ; dims = 1)); wx = vec(sum(c.HX; dims = 2)); pd = [erased_node(eps, 2 + z; spare) for z in cz]; pm = [erased_node(eps, w; spare) for w in wx]; k = size(L, 1); col = [findall(view(c.HX, :, j)) for j in 1:n]; lg = [findall(view(L, :, j)) for j in 1:n]
    W = cld(m * T + k, 64); det(i, t) = (t - 1) * m + i; bad = zeros(Int, N)
    Threads.@threads for s in 1:N
        rng = Xoshiro(hash((seed, s))); rows = Bits[]; set!(v, b) = (v[(b-1)>>6+1] ⊻= UInt64(1) << ((b - 1) & 63))        # one vector per erased place: checks it violates, then logical operators it flips
        for t in 1:T, j in 1:n; rand(rng) < pd[j] || continue; v = zeros(UInt64, W); for i in col[j]; set!(v, det(i, t)); end; for l in lg[j]; set!(v, m * T + l); end; push!(rows, v); end
        for t in 1:T-1, i in 1:m; rand(rng) < pm[i] || continue; v = zeros(UInt64, W); set!(v, det(i, t)); set!(v, det(i, t + 1)); push!(rows, v); end
        bad[s] = count(>(m * T), keys(reduce!(rows)))                                                                   # combinations that violate no check but flip a logical operator
    end
    count(>(0), bad) / N, sum(bad) / N
end
"Smallest weight of a logical operator among all sets of up to w qubits (exhaustive, small codes only); 0 = none."
function distance_upto(c::Code, w)
    n = length(c); S = [reduce(⊻, (UInt128(1) << (i - 1) for i in axes(c.HX, 1) if c.HX[i, j]); init = UInt128(0)) for j in 1:n]; pz = reduce!(pack(c.HZ)); found(q) = (v = zeros(UInt64, cld(n, 64)); for j in q; v[(j-1)>>6+1] |= UInt64(1) << ((j - 1) & 63); end; length(reduce!([v], copy(pz))) > length(pz))
    go(q, a, s, left) = left == 0 ? (s == 0 && found(q)) : any(j -> go((q..., j), j + 1, s ⊻ S[j], left - 1), a:n-left+1); for k in 1:w; go((), 1, UInt128(0), k) && return k; end; 0
end

# ---------------------------------------------------------------- guarded leaves, sign errors
"""guarded_link(eps; k, m) -> chance that one end of a link comes out well: a pair of leaves made the link and every photon that this end needed arrived. k pairs of leaves of m photons; closed form of what leaf_link (qpuleaf.jl) draws."""
function guarded_link(eps; k = 8, m = 4)
    g = (1 - eps)^2 / 2; c = 1 - eps^(m - 1); b = 1 - (1 - eps)^2; f = sum(i -> (1 - b)^(i - 1) * b * (1 - eps^(m - 1 - i)), 1:m-2; init = 0.0); ok = 0.0; P = (1 - g)^k * c^k; tot = 0.0           # ok: this end is fine with n pairs that worked
    for n in 1:k; ok = (1 - b)^(m - 2) * (1 - eps) * c^(n - 1) + f * ok; tot += binomial(k, n) * g^n * (1 - g)^(k - n) * c^(k - n) * ok; end; tot
end
"""chip_partition(c; size) -> chip of every node: data qubits 1..n, then X checks, then Z checks. Chips of `size` nodes (lanes) are filled by breadth-first search over the Tanner graph, so that neighbours share a chip where they can.
For a surface code this gives compact blocks; for an algebraic code it shows how many links must leave a chip."""
function chip_partition(c::Code; size = 16)
    n = length(c); mx = size_(c.HX); N = n + mx + size_(c.HZ); nb = [Int[] for _ in 1:N]
    for (H, off) in ((c.HX, n), (c.HZ, n + mx)), i in axes(H, 1), j in findall(view(H, i, :)); push!(nb[j], off + i); push!(nb[off+i], j); end
    chip = zeros(Int, N); id = 0; fill_ = 0; q = Int[]
    while any(==(0), chip)
        isempty(q) && push!(q, findfirst(==(0), chip)); v = popfirst!(q); chip[v] == 0 || continue; fill_ == 0 && (id += 1); chip[v] = id; fill_ = (fill_ + 1) % size
        for w in nb[v]; chip[w] == 0 && push!(q, w); end; fill_ == 0 && empty!(q)
    end
    chip
end
size_(H) = size(H, 1)
"Links of each node that leave its chip, in the foliated layout of logical_failure_noisy: data qubit j (its Z-check links), X check i (its data links)."
function seam_links(c::Code, chip)
    n = length(c); mx = size_(c.HX); (data = [count(i -> c.HZ[i, j] && chip[n+mx+i] != chip[j], axes(c.HZ, 1)) for j in 1:n], xcheck = [count(j -> c.HX[i, j] && chip[j] != chip[n+i], 1:n) for i in 1:mx])
end
"Probability that a node with guarded links is erased (its own photon or any of its links)."
guarded_node(eps, links; k = 8, m = 4) = 1 - (1 - eps) * guarded_link(eps; k, m)^links
"Probability of an unseen sign error of a node: an odd number of errors in (k + m - 1) merges for each link."
sign_error(merge, links; k = 8, m = 4) = (1 - (1 - 2merge)^(links * (k + m - 1))) / 2
"Photons for one round of checks of both kinds with guarded leaves."
photons_guarded(c::Code; k = 8, m = 4) = sum(1 + k * m * (2 + sum(view(H, :, j))) for H in (c.HX, c.HZ) for j in 1:length(c)) + sum(1 + k * m * sum(view(H, i, :)) for H in (c.HX, c.HZ) for i in axes(H, 1))
"Min-sum belief propagation on checks `ch` (lists of places), then ordered statistics of order 0. prior: log((1-p)/p). Returns the set of places believed wrong."
function decode(ch, at, prior, syn; iters = 30)
    n = length(prior); M = [zeros(length(q)) for q in ch]; post = copy(prior); hard = falses(n)
    for _ in 1:iters
        for (i, q) in enumerate(ch)
            isempty(q) && continue; m1 = m2 = Inf; i1 = 0; sg = syn[i] ? -1.0 : 1.0; T = [post[j] - M[i][a] for (a, j) in enumerate(q)]; for (a, x) in enumerate(T); x < 0 && (sg = -sg); y = abs(x); y < m1 ? (m2 = m1; m1 = y; i1 = a) : y < m2 && (m2 = y); end
            for (a, j) in enumerate(q); new = 0.8 * min(a == i1 ? m2 : m1, 50.0) * (T[a] < 0 ? -sg : sg); M[i][a] = new; post[j] = T[a] + new; end
        end
        hard .= post .< 0; all(i -> isodd(count(j -> hard[j], ch[i])) == syn[i], eachindex(ch)) && return hard
    end
    W = cld(length(ch), 64) + 1; r = zeros(UInt64, W); for i in eachindex(ch); syn[i] && (r[(i-1)>>6+1] |= UInt64(1) << ((i - 1) & 63)); end                   # most suspicious places first; the first independent ones explain the syndrome
    piv = Dict{Int,Tuple{Bits,Vector{Int}}}(); fill!(hard, false)
    for j in sortperm(post)
        v = zeros(UInt64, W); for i in at[j]; v[(i-1)>>6+1] ⊻= UInt64(1) << ((i - 1) & 63); end; who = [j]; l = lead(v); while l > 0 && haskey(piv, l); v .⊻= piv[l][1]; append!(who, piv[l][2]); l = lead(v); end; l > 0 && (piv[l] = (v, who)); length(piv) == length(ch) && break
    end
    l = lead(r); while l > 0 && haskey(piv, l); r .⊻= piv[l][1]; for j in piv[l][2]; hard[j] ⊻= true; end; l = lead(r); end; hard
end
"""logical_failure_noisy(code, eps, merge; T, N, k, m, seed, part, seam_loss, seam_merge, flag) -> chance that a block of T rounds ends with a wrong logical operator (one kind): losses at known places, sign errors at unknown places,
BP+OSD decoder. An erased node has a random sign. part: chip of each node (chip_partition); a link between chips has the extra loss seam_loss (fibre) and an extra sign error seam_sign (the photon crossing to the other chip). flag: share of the sign errors that
the machine sees (they become erasures)."""
function logical_failure_noisy(c::Code, eps, merge; T = c.d, N = 400, k = 8, m = 4, seed = 1, L = logicals(c), part = nothing, seam_loss = 0.0, seam_sign = 0.0, flag = 0.0)
    mx, n = size(c.HX); cz = vec(sum(c.HZ; dims = 1)); wx = vec(sum(c.HX; dims = 2)); nq = n * T; tot = nq + mx * (T - 1); deg = vcat(repeat(2 .+ cz, T), repeat(wx, T - 1))
    sm = part === nothing ? zeros(Int, tot) : (s = seam_links(c, part); vcat(repeat(s.data, T), repeat(s.xcheck, T - 1)))
    es = 1 - (1 - eps) * (1 - seam_loss); pf(d, x) = 1 - (1 - merge * flag)^(d * (k + m - 1)) * (1 - seam_sign * flag)^x
    pe = [1 - (1 - eps) * guarded_link(eps; k, m)^(d - x) * guarded_link(es; k, m)^x * (1 - pf(d, x)) for (d, x) in zip(deg, sm)]
    ps = [(1 - (1 - 2merge * (1 - flag))^(d * (k + m - 1)) * (1 - 2seam_sign * (1 - flag))^x) / 2 for (d, x) in zip(deg, sm)]
    at = Vector{Int}[]; for t in 1:T, j in 1:n; push!(at, [(t - 1) * mx + i for i in 1:mx if c.HX[i, j]]); end; for t in 1:T-1, i in 1:mx; push!(at, [(t - 1) * mx + i, t * mx + i]); end
    ch = [Int[] for _ in 1:mx*T]; for (j, q) in enumerate(at), i in q; push!(ch[i], j); end; bad = zeros(Int, N)
    Threads.@threads for s in 1:N
        rng = Xoshiro(hash((seed, s))); prior = zeros(tot); err = falses(tot); for j in 1:tot; e = rand(rng) < pe[j]; p = e ? 0.5 : max(ps[j], 1e-9); prior[j] = log((1 - p) / p) + 1e-9j / tot; err[j] = rand(rng) < (e ? 0.5 : ps[j]); end
        syn = [isodd(count(j -> err[j], q)) for q in ch]; d = decode(ch, at, prior, syn) .⊻ err; bad[s] = any(l -> isodd(count(t -> L[l, mod1(t, n)] && d[t], 1:nq)), axes(L, 1))
    end
    sum(bad) / N
end
end
