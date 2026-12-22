# PGOCS: an optical circuit switch (OCS) fabric whose interconnect is a finite projective plane PG(2,q).
# Add-on file (not part of the MetaFD module): `include(joinpath(@__DIR__, "..", "src", "pgocs.jl")); using .PGOCS`.
#
# Source of the idea: Dhillon, Karmarkar, Ramakrishnan, "An overview of the compilation process for a new parallel
# architecture", Supercomputing Symposium '91 (memory modules <-> points, processors <-> lines, a binary operation
# on two memories runs on the unique processor whose line joins them; conflict-free connection patterns come from
# the cyclic automorphism of the plane). Target: a "Palomar-class" switch, i.e. the 136 x 136 strictly non-blocking
# MEMS OCS of Urata et al., "Mission Apollo", arXiv:2208.10041 (insertion loss typically < 2 dB, return loss -46 dB).
#
# Mapping used here (Sec. 4.2.1 of the first paper, with fibres in place of memories):
#   point i of PG(2,q)  <->  a group of g duplex ports (g input fibres and g output fibres)
#   line  k of PG(2,q)  <->  a hub: a small strictly non-blocking H x H switch, H = (q+1) g
#   incidence           <->  one dedicated waveguide from every input port of point i to every hub through i
#                            (a 1 x (q+1) selector tree per port), and the mirror image on the output side.
# Two distinct points lie on exactly one line, so a connection (input a -> output b) between different points has
# exactly ONE path, through the hub of that line: routing is a table lookup, hubs can never be over-subscribed
# (every hub terminal is dedicated to one port), and no existing connection is ever rearranged.
# The plane is cyclic (Singer): with a perfect difference set D (|D| = q+1, mod n = q^2+q+1), line k = k + D.
#
# All indices in the public API are 1-based (ports 1..N); residues mod n are 0-based internally.
module PGOCS
using Printf, Statistics

export Plane, singer_difference_set, is_perfect_difference_set, line_through, points_on_line, lines_through,
       Fabric, nports, route, compile, trace, verify, buckets, Program, Budget, path_metrics, il_matrix,
       downselect, monolithic_metrics, clos_metrics, monolithic_lengths, clos_lengths, element_counts, footprint,
       optimise_layout, longhaul_crossings

# ------------------------------------------------------------------ finite field GF(p^M) by a power table
"Prime factorisation as (prime, exponent) pairs."
function factorise(n::Int)
    f = Tuple{Int,Int}[]; p = 2
    while p * p <= n
        if n % p == 0
            e = 0
            while n % p == 0; n ÷= p; e += 1; end
            push!(f, (p, e))
        end
        p += 1
    end
    n > 1 && push!(f, (n, 1))
    f
end
function prime_power(q::Int)
    f = factorise(q)
    length(f) == 1 || throw(ArgumentError("q = $q is not a prime power: no projective plane PG(2,q) is constructed"))
    f[1]
end

"x * a in Z_p[x]/(f), f monic of degree M with low coefficients `f` (length M); `a` holds M coefficients."
function mulx!(a::Vector{Int}, f::Vector{Int}, p::Int)
    M = length(a); top = a[M]
    for i in M:-1:2; a[i] = a[i-1]; end
    a[1] = 0
    if top != 0
        for i in 1:M; a[i] = mod(a[i] - top * f[i], p); end
    end
    a
end

"Powers alpha^0 .. alpha^(p^M-2) of a primitive element of GF(p^M), each as an integer with base-p digits."
function power_table(p::Int, M::Int)
    N = p^M - 1
    enc(a) = foldr((c, acc) -> acc * p + c, a; init = 0)
    for code in 0:p^M-1                                    # low coefficients of a monic degree-M polynomial
        f = digits(code; base = p, pad = M)
        f[1] == 0 && continue                              # x divides f: reducible
        a = zeros(Int, M); M == 1 ? (a[1] = mod(-f[1], p)) : (a[2] = 1)   # the element x
        one = zeros(Int, M); one[1] = 1
        tab = Vector{Int}(undef, N); tab[1] = 1
        cur = copy(a); ok = true
        for i in 1:N-1
            cur == one && (ok = false; break)              # order of x is smaller than N
            tab[i+1] = enc(cur)
            mulx!(cur, f, p)
        end
        ok && cur == one && return tab                     # x has order exactly N: f is primitive
    end
    error("no primitive polynomial of degree $M over Z_$p found")
end

"""
    singer_difference_set(q) -> sorted D, a perfect difference set of size q+1 modulo n = q^2+q+1.

Singer's construction: alpha primitive in GF(q^3), D = { i mod n : Tr_{GF(q^3)/GF(q)}(alpha^i) = 0 }.
Every non-zero residue mod n is a difference d1 - d2 of exactly one ordered pair of elements of D.
"""
function singer_difference_set(q::Int)
    p, k = prime_power(q)
    M = 3k; N = q^3 - 1; n = q^2 + q + 1
    tab = power_table(p, M)
    addp(a, b) = (s = 0; m = 1; while a > 0 || b > 0
                      s += mod(a % p + b % p, p) * m; a ÷= p; b ÷= p; m *= p
                  end; s)
    D = Int[]
    for i in 0:n-1
        t = addp(addp(tab[i+1], tab[mod(i * q, N)+1]), tab[mod(i * q * q, N)+1])
        t == 0 && push!(D, i)
    end
    length(D) == q + 1 || error("Singer construction failed for q = $q (|D| = $(length(D)))")
    D
end

"True iff every non-zero residue mod n occurs exactly once as a difference of two elements of D."
function is_perfect_difference_set(D::AbstractVector{<:Integer}, n::Integer)
    cnt = zeros(Int, n)
    for a in D, b in D
        a == b || (cnt[mod(a - b, n)+1] += 1)
    end
    cnt[1] == 0 && all(==(1), @view cnt[2:end])
end

# ------------------------------------------------------------------ the plane
"Cyclic projective plane PG(2,q): points and lines are residues mod n, line k = { k + d : d in D }."
struct Plane
    q::Int
    n::Int
    D::Vector{Int}
    dpair::Vector{NTuple{2,Int}}     # delta = 1..n-1 -> the unique (d1, d2) in D x D with d1 - d2 = delta (mod n)
end
function Plane(q::Int, D::Vector{Int} = singer_difference_set(q))
    n = q^2 + q + 1
    D = sort(mod.(D, n))
    is_perfect_difference_set(D, n) || throw(ArgumentError("D is not a perfect difference set mod $n"))
    dp = Vector{NTuple{2,Int}}(undef, n - 1)
    for a in D, b in D
        a == b || (dp[mod(a - b, n)] = (a, b))
    end
    Plane(q, n, D, dp)
end
"Points (0-based residues, sorted) on line k."
points_on_line(P::Plane, k::Integer) = sort!(mod.(k .+ P.D, P.n))
"Lines (0-based residues) through point i, in the order of D."
lines_through(P::Plane, i::Integer) = mod.(i .- P.D, P.n)
"The unique line through two distinct points: one lookup in a table of n-1 entries."
function line_through(P::Plane, i::Integer, j::Integer)
    i == j && throw(ArgumentError("line_through needs two distinct points"))
    d1, _ = P.dpair[mod(i - j, P.n)]
    mod(i - d1, P.n)
end

# ------------------------------------------------------------------ the fabric
"""
    Fabric(q; g=1, hub=:sas, t=1, c=0)

OCS fabric on PG(2,q) with g ports per point: N = g (q^2+q+1) inputs and as many outputs. `hub` is the realisation
of the H x H hub switch, H = (q+1) g: `:sas` (switch-and-select: 1 x H tree, H^2 mesh, H x 1 tree), `:xbar`
(crossbar of 2 x 2 cells) or `:benes` (rearrangeable inside the hub; metrics only, no hub program is produced).

Layout (two-column model): points are placed in label order after the relabelling i -> t i (mod n), i.e. the plane
uses the difference set t D; hub k sits at position (k + c) mod n. `optimise_layout` picks (t, c).
"""
struct Fabric
    P::Plane
    g::Int
    N::Int
    H::Int
    hub::Symbol
    t::Int
    c::Int
    lpos::Vector{Int}              # position (0-based) of hub k (index k+1)
    slot::Matrix{Int}              # slot[k+1, i+1] = rank (0..q) of point i on line k (points sorted), -1 if not on it
    branch::Matrix{Int}            # branch[i+1, r+1] = hub k reached by branch r of point i (sorted by hub position)
    rank::Matrix{Int}              # rank[i+1, k+1] = branch index r of hub k at point i, -1 if not incident
    xlong::Matrix{Int}             # xlong[a, r+1] = waveguide crossings of the long-haul link (port a, branch r)
    dlong::Matrix{Int}             # |left - right| terminal index offset of that link
    dmax::Int                      # largest entry of dlong
end
function Fabric(q::Int; g::Int = 1, hub::Symbol = :sas, t::Int = 1, c::Int = 0, D0 = singer_difference_set(q))
    hub in (:sas, :xbar, :benes) || throw(ArgumentError("hub must be :sas, :xbar or :benes"))
    n = q^2 + q + 1
    gcd(t, n) == 1 || throw(ArgumentError("t must be a unit mod n"))
    P = Plane(q, sort(mod.(t .* D0, n)))
    lpos = [mod(k + c, n) for k in 0:n-1]
    slot = fill(-1, n, n); branch = zeros(Int, n, q + 1); rank = fill(-1, n, n)
    for k in 0:n-1, (s, i) in enumerate(points_on_line(P, k))
        slot[k+1, i+1] = s - 1
    end
    for i in 0:n-1
        ks = sort(lines_through(P, i); by = k -> lpos[k+1])
        for (r, k) in enumerate(ks)
            branch[i+1, r] = k; rank[i+1, k+1] = r - 1
        end
    end
    N = n * g
    F0 = Fabric(P, g, N, (q + 1) * g, hub, t, c, lpos, slot, branch, rank, zeros(Int, 0, 0), zeros(Int, 0, 0), 1)
    xl, dl = longhaul_crossings(F0)
    Fabric(P, g, N, (q + 1) * g, hub, t, c, lpos, slot, branch, rank, xl, dl, max(maximum(dl), 1))
end
nports(F::Fabric) = F.N
point_of(F::Fabric, a::Integer) = (a - 1) ÷ F.g          # 0-based point of port a (1-based)
member_of(F::Fabric, a::Integer) = (a - 1) % F.g
"Hub terminal (0-based) of port a on hub k."
terminal(F::Fabric, k::Integer, a::Integer) = F.slot[k+1, point_of(F, a)+1] * F.g + member_of(F, a)

"Crossings of every edge of a two-column drawing: edges (l[e], r[e]) with distinct l and distinct r (0-based ranks)."
function bipartite_crossings(l::Vector{Int}, r::Vector{Int})
    E = length(l); x = zeros(Int, E)
    ord = sortperm(l)
    m = maximum(r) + 1; bit = zeros(Int, m)
    add(i) = (i += 1; while i <= m; bit[i] += 1; i += i & -i; end)
    pre(i) = (s = 0; while i > 0; s += bit[i]; i -= i & -i; end; s)   # number of inserted values < i
    rs = sort(r); below(v) = searchsortedfirst(rs, v) - 1              # edges with r < v over all edges
    for (cnt, e) in enumerate(ord)
        lt = pre(r[e])                                                 # earlier edges (smaller l) with smaller r
        x[e] = (cnt - 1 - lt) + (below(r[e]) - lt)                     # earlier with larger r + later with smaller r
        add(r[e])
    end
    x
end

"""
    longhaul_crossings(F) -> (x, d), both N x (q+1)

Crossings of each long-haul link (port a, branch r) in the two-column layout: left terminals ordered by
(port, branch), right terminals by (hub position, slot, member). `d` is the terminal-index offset |left - right|.
The output side is the mirror image, so the same tables serve both sides.
"""
function longhaul_crossings(F::Fabric)
    q1 = F.P.q + 1; E = F.N * q1
    l = Vector{Int}(undef, E); r = Vector{Int}(undef, E)
    for a in 1:F.N, b in 0:q1-1
        e = (a - 1) * q1 + b + 1
        k = F.branch[point_of(F, a)+1, b+1]
        l[e] = e - 1
        r[e] = F.lpos[k+1] * F.H + terminal(F, k, a)
    end
    x = bipartite_crossings(l, r)
    permutedims(reshape(x, q1, F.N)), permutedims(reshape(abs.(l .- r), q1, F.N))
end

"""
    optimise_layout(q; g=1, hub=:sas, objective=:max) -> Fabric

Search the relabellings i -> t i (t a unit mod n) and hub offsets c for the layout with the smallest worst-link
(`:max`) or total (`:sum`) long-haul crossing count. The search runs at g = 1 (bundles scale the counts).
"""
function optimise_layout(q::Int; g::Int = 1, hub::Symbol = :sas, objective::Symbol = :max, D0 = singer_difference_set(q))
    n = q^2 + q + 1
    best = (typemax(Int), typemax(Int), 1, 0)
    seen = Set{Vector{Int}}()
    for t in 1:n-1
        gcd(t, n) == 1 || continue
        Dt = sort(mod.(t .* D0, n))
        key = minimum(sort(mod.(Dt .- d, n)) for d in Dt)   # canonical translate
        key in seen && continue                             # a translate of D only shifts the hub labels (same as c)
        push!(seen, key)
        for c in 0:n-1
            F = Fabric(q; g = 1, hub = hub, t = t, c = c, D0 = D0)
            v = objective == :max ? (maximum(F.xlong), sum(F.xlong)) : (sum(F.xlong), maximum(F.xlong))
            v < best[1:2] && (best = (v..., t, c))
        end
    end
    Fabric(q; g = g, hub = hub, t = best[3], c = best[4], D0 = D0)
end

# ------------------------------------------------------------------ routing (the "compiler")
"""
    route(F, a, b; avoid=()) -> (k, r_in, r_out, t_in, t_out)

Path of the connection input a -> output b: hub (line) k, selector branches at the two ports, hub terminals.
Different points: the unique line (table lookup). Same point: any of the q+1 lines through it; the one with the
fewest crossings that is not listed in `avoid` (failed hubs) is taken.
"""
function route(F::Fabric, a::Integer, b::Integer; avoid = ())
    i = point_of(F, a); j = point_of(F, b)
    if i != j
        k = line_through(F.P, i, j)
        k in avoid && return nothing
    else
        ks = [k for k in lines_through(F.P, i) if !(k in avoid)]
        isempty(ks) && return nothing
        k = ks[argmin([F.xlong[a, F.rank[i+1, k+1]+1] + F.xlong[b, F.rank[i+1, k+1]+1] for k in ks])]
    end
    (k, F.rank[i+1, k+1], F.rank[j+1, k+1], terminal(F, k, a), terminal(F, k, b))
end

"""
Element programs of one switch configuration (the analogue of the per-element instruction sequences of the paper):
`sel_in[a]` / `sel_out[b]`: branch (0..q) selected by the 1 x (q+1) tree of each port, -1 = idle;
`hub[k+1, t_in+1]` = output terminal the hub connects to input terminal t_in, -1 = idle.
"""
struct Program
    sel_in::Vector{Int}
    sel_out::Vector{Int}
    hub::Matrix{Int}
end

"""
    compile(F, perm; avoid=()) -> Program

`perm[a]` = output port of input a (0 = unconnected); the non-zero entries must be distinct. Each connection is
placed independently of all others (no search, no rearrangement): strict-sense non-blocking by the geometry.
"""
function compile(F::Fabric, perm::AbstractVector{<:Integer}; avoid = ())
    length(perm) == F.N || throw(ArgumentError("perm must have length N = $(F.N)"))
    used = falses(F.N)
    pr = Program(fill(-1, F.N), fill(-1, F.N), fill(-1, F.P.n, F.H))
    for a in 1:F.N
        b = perm[a]; b == 0 && continue
        1 <= b <= F.N || throw(ArgumentError("perm[$a] = $b is not a port"))
        used[b] && throw(ArgumentError("output $b is requested twice"))
        used[b] = true
        rt = route(F, a, b; avoid = avoid)
        rt === nothing && throw(ArgumentError("connection $a -> $b needs a hub listed in `avoid`"))
        k, ri, ro, ti, to = rt
        pr.hub[k+1, ti+1] == -1 || error("hub input terminal used twice: geometry violated")   # cannot happen
        pr.sel_in[a] = ri; pr.sel_out[b] = ro; pr.hub[k+1, ti+1] = to
    end
    pr
end

"Follow the light from input a through the element states: returns the output port reached, or 0."
function trace(F::Fabric, pr::Program, a::Integer)
    r = pr.sel_in[a]; r < 0 && return 0
    i = point_of(F, a); k = F.branch[i+1, r+1]
    to = pr.hub[k+1, terminal(F, k, a)+1]; to < 0 && return 0
    j = points_on_line(F.P, k)[to ÷ F.g + 1]
    b = j * F.g + to % F.g + 1
    (pr.sel_out[b] >= 0 && F.branch[j+1, pr.sel_out[b]+1] == k) ? b : 0     # the output tree must listen to hub k
end

"Check a program against the requested permutation: every connection made, no hub output terminal driven twice."
function verify(F::Fabric, pr::Program, perm::AbstractVector{<:Integer})
    all(trace(F, pr, a) == perm[a] for a in 1:F.N) || return false
    for k in 1:F.P.n
        outs = filter(>=(0), pr.hub[k, :])
        allunique(outs) || return false
    end
    true
end

"""
    buckets(F, perm) -> Dict{(d1, d2) => Vector of input ports}

Conflict-free buckets (Sec. 4.3 of the paper): the connections whose (input point, output point) are
(k + d1, k + d2) for some line k. With one port per point (g = 1) the hubs inside a bucket are distinct and all
elements receive the SAME instruction (input branch d1, hub cross-point d1 -> d2, output branch d2), so a bucket can
be switched as one SIMD step. Same-point connections go into the bucket (d, d) of the hub chosen by `route`.
"""
function buckets(F::Fabric, perm::AbstractVector{<:Integer})
    B = Dict{NTuple{2,Int},Vector{Int}}()
    for a in 1:F.N
        b = perm[a]; b == 0 && continue
        k = route(F, a, b)[1]
        d1 = mod(point_of(F, a) - k, F.P.n); d2 = mod(point_of(F, b) - k, F.P.n)
        push!(get!(B, (d1, d2), Int[]), a)
    end
    B
end

# ------------------------------------------------------------------ path metrics and loss budget
clog2(x::Integer) = x <= 1 ? 0 : ceil(Int, log2(x))

"Benes network on H' = 2^m >= H: (2 x 2 stages, worst-path crossings, mean-path crossings) of the usual recursive layout."
function benes_counts(H::Integer)
    m = max(clog2(H), 1)
    worst = 2 * sum(2^(j - 1) - 1 for j in 2:m; init = 0)
    (2m - 1, worst, worst / 2)
end

"""
    path_metrics(F, a, b) -> (mzi, x_hub, x_long, d_long, d_hub)

For the connection a -> b: MZI stages traversed, waveguide crossings inside the hub and on the two long-haul
links, and the terminal-index offsets that set the link lengths (long-haul, hub mesh).
"""
function path_metrics(F::Fabric, a::Integer, b::Integer)
    k, ri, ro, ti, to = route(F, a, b)
    q1 = F.P.q + 1; H = F.H
    xl = F.xlong[a, ri+1] + F.xlong[b, ro+1]
    dl = F.dlong[a, ri+1] + F.dlong[b, ro+1]
    tree = 2 * clog2(q1)
    if F.hub == :sas
        (tree + 2 * clog2(H), ti * (H - 1 - to) + (H - 1 - ti) * to, xl, dl, abs(ti - to) * (H - 1))
    elseif F.hub == :xbar
        (tree + to + (H - 1 - ti) + 1, 0, xl, dl, 0)
    else
        st, xw, _ = benes_counts(H)
        (tree + st, xw, xl, dl, 0)
    end
end

"""
Loss budget (dB). `il_mzi`: per switch stage traversed; `il_x_hub` / `il_x_long`: per waveguide crossing inside a hub
/ on a long-haul link (different numbers when the long-haul wiring is on separate layers); `il_via`: per layer
transition, `n_via` of them per connection; `alpha_dev`, `alpha_long`: propagation loss (dB/cm) in the switch stages
and on the long-haul links; `il_fiber`: per facet. Geometry (see `footprint`): `l_stage` x `w_cell` (um) is the
area of one switch element, `fill` the fraction of the chip area the switch elements occupy.
"""
Base.@kwdef struct Budget
    il_fiber::Float64 = 1.0
    il_mzi::Float64 = 0.1
    il_x_hub::Float64 = 0.02
    il_x_long::Float64 = 0.02
    il_via::Float64 = 0.0
    n_via::Int = 0
    alpha_dev::Float64 = 1.5
    alpha_long::Float64 = 1.5
    l_stage::Float64 = 400.0
    w_cell::Float64 = 25.0
    fill::Float64 = 0.5
end

"""
    footprint(F, B) -> (area_mm2, side_mm, hub_side_mm)

Block floorplan: the chip is a square whose area is (number of switch elements) x l_stage x w_cell / fill, and
every hub is a square block sized the same way from its own elements. A single column of hubs is not a floorplan:
the last level of a 1 x H tree alone is H/2 elements wide, so the hubs must be folded into two dimensions.
"""
function footprint(F::Fabric, B::Budget)
    ec = element_counts(F); a1 = B.l_stage * B.w_cell * 1e-6          # mm^2 per switch element
    (area_mm2 = ec.total * a1 / B.fill, side_mm = sqrt(ec.total * a1 / B.fill), hub_side_mm = sqrt(ec.hub_each * a1 / B.fill))
end

"""
Physical path length (cm) split into (switch stages, routing: long-haul links + hub mesh), on the block floorplan
of `footprint`. A long-haul link runs half a chip side plus a share of a full side that grows with its offset in
the two-column order (so 0.5 to 1.5 sides); a mesh link of a switch-and-select hub does the same on the hub block.
These are estimates of scale, not a routed layout.
"""
function path_lengths(F::Fabric, B::Budget, m)
    mzi, _, _, dl, dh = m
    fp = footprint(F, B)
    llong = fp.side_mm * (1 + dl / F.dmax)                 # two links, each side * (1/2 + offset / largest offset)
    lhub = F.hub == :sas ? fp.hub_side_mm * (0.5 + dh / (F.H - 1)^2) : 0.0
    (mzi * B.l_stage * 1e-4, (llong + lhub) * 0.1)
end

"Insertion loss (dB) of the connection a -> b, fibre to fibre."
function path_il(F::Fabric, B::Budget, a::Integer, b::Integer)
    m = path_metrics(F, a, b)
    ld, ll = path_lengths(F, B, m)
    2 * B.il_fiber + m[1] * B.il_mzi + m[2] * B.il_x_hub + m[3] * B.il_x_long + B.n_via * B.il_via +
    ld * B.alpha_dev + ll * B.alpha_long
end
"N x N matrix of fibre-to-fibre insertion loss (dB)."
il_matrix(F::Fabric, B::Budget) = [path_il(F, B, a, b) for a in 1:F.N, b in 1:F.N]

"""
    downselect(IL, m) -> (inputs, outputs)

Keep the m inputs and m outputs with the best worst-case loss by greedily dropping the port whose row/column holds
the current worst element (the analogue of Palomar's 176 -> 136 mirror down-selection).
"""
function downselect(IL::AbstractMatrix, m::Integer)
    rows = collect(1:size(IL, 1)); cols = collect(1:size(IL, 2))
    while length(rows) > m || length(cols) > m
        sub = @view IL[rows, cols]
        rmax = vec(maximum(sub; dims = 2)); cmax = vec(maximum(sub; dims = 1))
        rmean = vec(mean(sub; dims = 2)); cmean = vec(mean(sub; dims = 1))
        ir = argmax(collect(zip(rmax, rmean))); ic = argmax(collect(zip(cmax, cmean)))
        droprow = length(rows) > m && (length(cols) <= m || (rmax[ir], rmean[ir]) >= (cmax[ic], cmean[ic]))
        droprow ? deleteat!(rows, ir) : deleteat!(cols, ic)
    end
    rows, cols
end

"""
    monolithic_metrics(N, kind) -> (; stages_worst, stages_mean, x_worst, x_mean, switches, strict)

Reference single-stage-of-design fabrics without the projective-plane factorisation: `:xbar` (N^2 2 x 2 cells),
`:sas` (switch-and-select: 2N trees and an N^2 mesh), `:benes` (rearrangeable, on 2^m >= N ports).
"""
function monolithic_metrics(N::Integer, kind::Symbol)
    if kind == :xbar
        (stages_worst = 2N - 1, stages_mean = float(N), x_worst = 0, x_mean = 0.0, switches = N^2, strict = true)
    elseif kind == :sas
        (stages_worst = 2 * clog2(N), stages_mean = float(2 * clog2(N)), x_worst = (N - 1)^2, x_mean = (N - 1)^2 / 2,
         switches = 2N * (N - 1), strict = true)
    elseif kind == :benes
        st, xw, xm = benes_counts(N); Np = 2^max(clog2(N), 1)
        (stages_worst = st, stages_mean = float(st), x_worst = xw, x_mean = xm, switches = st * Np ÷ 2, strict = false)
    else
        throw(ArgumentError("kind must be :xbar, :sas or :benes"))
    end
end

"Rectangular a x b element switch: (stages worst, stages mean, crossings worst, crossings mean, switches)."
function rect_switch(a::Integer, b::Integer, kind::Symbol)
    kind == :sas && return (clog2(a) + clog2(b), float(clog2(a) + clog2(b)), (a - 1) * (b - 1), (a - 1) * (b - 1) / 2,
                            a * (b - 1) + b * (a - 1))
    kind == :xbar && return (a + b - 1, (a + b) / 2, 0, 0.0, a * b)
    throw(ArgumentError("kind must be :sas or :xbar"))
end

"""
    clos_metrics(N, n1; kind=:sas) -> NamedTuple

Strict-sense non-blocking three-stage Clos network (m = 2 n1 - 1 middle switches of size r x r, r = ceil(N / n1)
ingress switches n1 x m) in the same two-column layout model: `x_dev_*` are crossings inside the element switches,
`x_long_*` on the two complete-bipartite inter-stage wirings K(r, m).
"""
function clos_metrics(N::Integer, n1::Integer; kind::Symbol = :sas)
    r = cld(N, n1); m = 2n1 - 1
    i = rect_switch(n1, m, kind); c = rect_switch(r, r, kind)
    (stages_worst = 2i[1] + c[1], stages_mean = 2i[2] + c[2], x_dev_worst = 2i[3] + c[3], x_dev_mean = 2i[4] + c[4],
     x_long_worst = 2 * (r - 1) * (m - 1), x_long_mean = float((r - 1) * (m - 1)), switches = 2r * i[5] + m * c[5],
     longhaul = 2r * m, r = r, m = m, strict = true)
end

"Side (mm) of the square block that holds `nel` switch elements on the floorplan of `footprint`."
block_side(nel, B::Budget) = sqrt(nel * B.l_stage * B.w_cell * 1e-6 / B.fill)

"""
    monolithic_lengths(N, kind, B) -> (dev_worst, dev_mean, route_worst, route_mean, side_mm), lengths in cm

Path lengths of a reference fabric on the same block floorplan as `path_lengths`: `dev` = switch stages x l_stage;
`route`: a mesh link of a switch-and-select fabric runs 0.5 to 1.5 chip sides (mean 5/6: the mean offset of a
uniform pair is 1/3); a crossbar has no routing links; in the recursive Benes layout the wiring of recursion level
j spans half a block of side S / 2^j, on both halves of the network (worst case, the mean is half of it).
"""
function monolithic_lengths(N::Integer, kind::Symbol, B::Budget)
    m = monolithic_metrics(N, kind); S = block_side(m.switches, B); ls = B.l_stage * 1e-4
    rw, rm = kind == :xbar ? (0.0, 0.0) : kind == :sas ? (1.5S, 5S / 6) :
             (w = 2 * sum(S / 2^j / 2 for j in 0:max(clog2(N), 1)-2; init = 0.0); (w, w / 2))
    (dev_worst = m.stages_worst * ls, dev_mean = m.stages_mean * ls, route_worst = 0.1rw, route_mean = 0.1rm, side_mm = S)
end

"""
    clos_lengths(N, n1, B; kind=:sas) -> (dev_worst, dev_mean, route_worst, route_mean, side_mm), lengths in cm

As `monolithic_lengths` for the Clos network of `clos_metrics`: two inter-stage links of 0.5 to 1.5 chip sides
(mean 5/6) and, for switch-and-select element switches, a mesh link of 0.5 to 1.5 block sides in each of the three
switches on the path.
"""
function clos_lengths(N::Integer, n1::Integer, B::Budget; kind::Symbol = :sas)
    c = clos_metrics(N, n1; kind = kind); S = block_side(c.switches, B); ls = B.l_stage * 1e-4
    i = rect_switch(n1, c.m, kind); mid = rect_switch(c.r, c.r, kind)
    blk = kind == :sas ? 2 * block_side(i[5], B) + block_side(mid[5], B) : 0.0
    (dev_worst = c.stages_worst * ls, dev_mean = c.stages_mean * ls, route_worst = 0.1 * 1.5 * (2S + blk),
     route_mean = 0.1 * (5 / 6) * (2S + blk), side_mm = S)
end

"Number of 1 x 2 / 2 x 2 switch elements and of long-haul waveguides of the fabric."
function element_counts(F::Fabric)
    q = F.P.q; n = F.P.n; H = F.H
    sel = 2 * F.N * q                                           # a 1 x (q+1) tree has q elements
    hub = F.hub == :sas ? 2H * (H - 1) : F.hub == :xbar ? H^2 : monolithic_metrics(H, :benes).switches
    (selectors = sel, hub_each = hub, hubs = n, total = sel + n * hub, longhaul = 2 * F.N * (q + 1))
end

end # module
