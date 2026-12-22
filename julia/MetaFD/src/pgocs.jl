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
       optimise_layout, longhaul_crossings, ElementModel, tree_gain, transfer_matrix, crosstalk, worst_crosstalk,
       polarisation_diversity, modular_metrics, clos_of_modules, element_il, torus_dims, torus_coords, torus_index,
       ring_offset, baer_cosets, line_profile, is_blocking_set, is_subplane, point_on, incidence_metrics, incidence_transfer,
       incidence_crosstalk, torus_network_metrics, fold_position, torus_layout, il_matrix_layout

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

# ------------------------------------------------------------------ crosstalk through the switch elements
"""
    ElementModel(kappa; il_dc_dB = 0, floor_dB = -40)

Power model of a 1 x 2 Mach-Zehnder element made of two couplers of cross-coupling `kappa`. State 0 ("bar",
arm phase pi) leaks `floor` into child 1 (the leak vanishes for identical couplers; `floor_dB` stands for their
mismatch) and sends the rest to child 0. State 1 ("cross", phase 0) leaks (1 - 2 kappa)^2, at least `floor`,
into child 0 and sends the rest, 4 kappa (1 - kappa), to child 1. Both are multiplied by a = 10^(-2 il_dc_dB / 10),
so an element passes on the fraction a of its input in either state. Used backwards (2 x 1) the same numbers hold
by reciprocity.
"""
struct ElementModel
    t::NTuple{2,Float64}
    leak::NTuple{2,Float64}
end
function ElementModel(kappa::Real; il_dc_dB::Real = 0.0, floor_dB::Real = -40.0)
    0 < kappa < 1 || throw(ArgumentError("kappa must be between 0 and 1"))
    a = 10^(-2il_dc_dB / 10); fl = 10^(floor_dB / 10); l1 = max((1 - 2kappa)^2, fl)
    ElementModel((a * (1 - fl), a * (1 - l1)), (a * fl, a * l1))
end

"""
    tree_gain(E, depth, sel, leaf) -> power fraction between the trunk and `leaf` of a binary tree of elements

`sel` is the selected leaf (its bits, most significant first, are the element states on the path) or -1 for an
idle tree; elements off the selected path are in state 0. The same value holds trunk -> leaf (1 x m tree) and
leaf -> trunk (m x 1 tree).
"""
function tree_gain(E::ElementModel, depth::Integer, sel::Integer, leaf::Integer)
    g = 1.0; onpath = sel >= 0
    for l in depth-1:-1:0
        bl = (leaf >> l) & 1
        st = onpath ? (sel >> l) & 1 : 0
        g *= bl == st ? E.t[st+1] : E.leak[st+1]
        onpath = onpath && bl == st
    end
    g
end

"""
    transfer_matrix(F, perm, E) -> X

X[a, b] is the fraction of the power of input a that reaches output b through the switch elements when the
connections `perm` are set up (switch-and-select hubs). Every waveguide of the fabric is followed: the selector
tree of a, the demultiplexer tree of its terminal on each hub through its point, the mesh link, the multiplexer
tree of the output terminal and the selector tree of b. Crossings, facets and propagation are not included.
Rows of idle inputs are zero; idle outputs receive the light that leaks towards them.
"""
function transfer_matrix(F::Fabric, perm::AbstractVector{<:Integer}, E::ElementModel)
    F.hub == :sas || throw(ArgumentError("transfer_matrix needs switch-and-select hubs"))
    length(perm) == F.N || throw(ArgumentError("perm must have length N = $(F.N)"))
    P = F.P; N = F.N; ds = clog2(P.q + 1); dh = clog2(F.H)
    sin_ = fill(-1, N); sout = fill(-1, N); fwd = fill(-1, P.n, F.H); bwd = fill(-1, P.n, F.H)
    for a in 1:N
        b = perm[a]; b == 0 && continue
        k, ri, ro, ti, to = route(F, a, b)
        sin_[a] = ri; sout[b] = ro; fwd[k+1, ti+1] = to; bwd[k+1, to+1] = ti
    end
    X = zeros(N, N)
    for a in 1:N
        perm[a] == 0 && continue
        i = point_of(F, a)
        for b in 1:N
            j = point_of(F, b)
            for k in (i == j ? lines_through(P, i) : (line_through(P, i, j),))
                u = terminal(F, k, a); v = terminal(F, k, b)
                X[a, b] += tree_gain(E, ds, sin_[a], F.rank[i+1, k+1]) * tree_gain(E, dh, fwd[k+1, u+1], v) *
                           tree_gain(E, dh, bwd[k+1, v+1], u) * tree_gain(E, ds, sout[b], F.rank[j+1, k+1])
            end
        end
    end
    X
end

"""
    crosstalk(F, perm, E) -> (; outputs, xt_dB, coherent_dB, il_dB, worst_dB, worst_coherent_dB)

Crosstalk at every active output: the summed power of all other inputs relative to the signal (`xt_dB`), and the
same with the aggressor amplitudes added in phase (`coherent_dB`). `il_dB` is the loss of the signal in the switch
elements alone.
"""
function crosstalk(F::Fabric, perm::AbstractVector{<:Integer}, E::ElementModel)
    X = transfer_matrix(F, perm, E)
    outs = Int[]; xt = Float64[]; co = Float64[]; il = Float64[]
    for a in 1:F.N
        b = perm[a]; b == 0 && continue
        sig = X[a, b]; p = 0.0; am = 0.0
        for a2 in 1:F.N
            a2 == a && continue
            p += X[a2, b]; am += sqrt(X[a2, b])
        end
        push!(outs, b); push!(xt, 10log10(max(p / sig, 1e-30))); push!(co, 10log10(max(am^2 / sig, 1e-30))); push!(il, -10log10(sig))
    end
    (outputs = outs, xt_dB = xt, coherent_dB = co, il_dB = il, worst_dB = maximum(xt; init = -Inf),
     worst_coherent_dB = maximum(co; init = -Inf))
end

"""
    worst_crosstalk(F, E, ports_in, ports_out; restarts = 4, sweeps = 2, seed = 1) -> (perm, worst_dB)

Search for a bad configuration among the full permutations of the used ports: random starts, then pairwise
exchanges of outputs that raise the worst crosstalk. The result is a lower bound on the true worst case.
"""
function worst_crosstalk(F::Fabric, E::ElementModel, ports_in::AbstractVector{<:Integer}, ports_out::AbstractVector{<:Integer};
                         restarts::Integer = 4, sweeps::Integer = 2, seed::Integer = 1)
    length(ports_in) == length(ports_out) || throw(ArgumentError("as many inputs as outputs are needed"))
    m = length(ports_in); st = UInt64(seed) * 0x9E3779B97F4A7C15 + 0x1234567
    rnd(k) = (st = st * 6364136223846793005 + 1442695040888963407; Int((st >> 33) % UInt64(k)) + 1)
    best = (zeros(Int, F.N), -Inf)
    for _ in 1:restarts
        o = collect(ports_out)
        for i in m:-1:2; j = rnd(i); o[i], o[j] = o[j], o[i]; end
        perm = zeros(Int, F.N); perm[ports_in] .= o
        cur = crosstalk(F, perm, E).worst_dB
        for _ in 1:sweeps, _ in 1:m
            x = ports_in[rnd(m)]; y = ports_in[rnd(m)]; x == y && continue
            perm[x], perm[y] = perm[y], perm[x]
            c = crosstalk(F, perm, E).worst_dB
            c > cur ? (cur = c) : ((perm[x], perm[y]) = (perm[y], perm[x]))
        end
        cur > best[2] && (best = (copy(perm), cur))
    end
    best
end

"""
    element_il(F, E, a, b) -> loss (dB) of the connection a -> b in its switch elements

The element states along the path are the bits of the selector branches and of the hub terminals, so the loss
depends on the connection: a path with many elements in the lossier state loses more.
"""
function element_il(F::Fabric, E::ElementModel, a::Integer, b::Integer)
    F.hub == :sas || throw(ArgumentError("element_il needs switch-and-select hubs"))
    _, ri, ro, ti, to = route(F, a, b); ds = clog2(F.P.q + 1); dh = clog2(F.H)
    -10log10(tree_gain(E, ds, ri, ri) * tree_gain(E, dh, to, to) * tree_gain(E, dh, ti, ti) * tree_gain(E, ds, ro, ro))
end
"Insertion-loss matrix with the stage term `s il_mzi` of the budget replaced by the state-dependent `element_il`."
function il_matrix(F::Fabric, B::Budget, E::ElementModel)
    [path_il(F, B, a, b) - path_metrics(F, a, b)[1] * B.il_mzi + element_il(F, E, a, b) for a in 1:F.N, b in 1:F.N]
end

# ------------------------------------------------------------------ polarisation diversity and scale-out
"""
    polarisation_diversity(il_fabric; il_pbs_te, il_pbs_tm, leak_te_dB, leak_tm_dB, il_rot, cascade = 1, cascade_te = cascade)

Two identical fabrics, one per polarisation. At each input a polarisation beam splitter (a coupler that crosses TM
and leaves TE in the bar guide) sends the TE part to fabric 1 and the TM part, after a rotator, to fabric 2; each
output recombines them through the mirror image. The TM (cross) arm passes `cascade` splitters in series and the
TE (bar) arm `cascade_te`, each taking the same port again, which multiplies the leak of the unwanted polarisation
and adds the loss of the wanted one. `il_pbs_te` / `il_pbs_tm`: loss of the wanted polarisation per splitter;
`leak_te_dB`: TE found in the TM port; `leak_tm_dB`: TM left in the TE port. Returns the loss of the two
polarisations, the polarisation-dependent loss, and the level (dB) of the light that reaches an output through the
wrong fabric after being suppressed at both ends.
"""
function polarisation_diversity(il_fabric::Real; il_pbs_te::Real, il_pbs_tm::Real, leak_te_dB::Real, leak_tm_dB::Real,
                                il_rot::Real, cascade::Integer = 1, cascade_te::Integer = cascade)
    (cascade >= 1 && cascade_te >= 1) || throw(ArgumentError("cascade and cascade_te must be at least 1"))
    te = il_fabric + 2cascade_te * il_pbs_te; tm = il_fabric + 2cascade * il_pbs_tm + 2il_rot
    (il_te = te, il_tm = tm, pdl = abs(te - tm), il_worst = max(te, tm), wrong_path_te_dB = 2cascade * leak_te_dB,
     wrong_path_tm_dB = 2cascade_te * leak_tm_dB)
end

"""
    modular_metrics(q, radix; il_hub, il_selector) -> NamedTuple

The same geometry one level up: every hub is a whole `radix` x `radix` optical circuit switch (a line of
PG(2,q)), every point holds g = floor(radix / (q+1)) fibre ports, and each port reaches its q+1 hubs through a
1 x (q+1) selector. The fabric is strict-sense non-blocking with one hub on every path.
"""
function modular_metrics(q::Integer, radix::Integer; il_hub::Real, il_selector::Real)
    prime_power(q); n = q^2 + q + 1; g = radix ÷ (q + 1)
    g >= 1 || throw(ArgumentError("a hub of radix $radix cannot serve the $(q + 1) points of a line of PG(2,$q)"))
    (q = q, g = g, ports = n * g, hubs = n, hub_ports_used = (q + 1) * g, selectors = 2n * g, selector_ways = q + 1,
     il = il_hub + 2il_selector, hub_hops = 1, ports_per_hub = g)
end

"""
    clos_of_modules(radix; il_hub) -> NamedTuple

Largest strict-sense non-blocking three-stage Clos network made of `radix` x `radix` switches: ingress switches
use n1 inputs and m = 2 n1 - 1 outputs, r = radix of them, so N = n1 radix ports and three hubs on every path.
"""
function clos_of_modules(radix::Integer; il_hub::Real)
    n1 = (radix + 1) ÷ 2; m = 2n1 - 1; r = radix
    (ports = n1 * r, hubs = 2r + m, il = 3il_hub, hub_hops = 3, ports_per_hub = n1 * r / (2r + m))
end

# ------------------------------------------------------------------ the plane on a torus; Baer subplanes
"""
    torus_dims(n) -> the prime-power factors of n, ascending

Z_n is isomorphic to the product of the Z_m over these factors (Chinese remainder theorem), so the cyclic plane
lives on a discrete torus of these side lengths: 21 = 3 x 7, 91 = 7 x 13, 273 = 3 x 7 x 13; a prime n gives a ring.
"""
torus_dims(n::Integer) = sort!([p^e for (p, e) in factorise(Int(n))])
"Torus coordinates (0-based) of residue i."
torus_coords(i::Integer, dims) = map(m -> mod(i, m), Tuple(dims))
"Residue with the given torus coordinates."
function torus_index(c, dims)
    n = prod(dims)
    for i in 0:n-1
        all(mod(i, m) == x for (x, m) in zip(c, dims)) && return i
    end
    throw(ArgumentError("coordinates $c are not on the torus $dims"))
end
"Shortest signed offset of residue d along a ring of length m."
ring_offset(d::Integer, m::Integer) = (r = mod(d, m); r > m ÷ 2 ? r - m : r)

"""
    baer_cosets(P) -> the q - sqrt(q) + 1 cosets c + a Z, a = q - sqrt(q) + 1, of the points of PG(2,q), q a square

n = (q - sqrt(q) + 1)(q + sqrt(q) + 1) and the two factors are coprime, so the points form a torus Z_a x Z_b whose
rows (fixed residue mod a) are these cosets. Each coset is an orbit of the subgroup of order b of the Singer group
and is a Baer subplane PG(2, sqrt(q)): every line meets it in 1 or sqrt(q) + 1 points.
"""
function baer_cosets(P::Plane)
    r = isqrt(P.q); r * r == P.q || throw(ArgumentError("Baer subplanes need a square order; q = $(P.q)"))
    a = P.q - r + 1; b = P.q + r + 1
    [[mod(c + a * t, P.n) for t in 0:b-1] for c in 0:a-1]
end
"Sorted intersection sizes of the point set S with every line of the plane."
line_profile(P::Plane, S) = (T = Set(S); sort!([count(in(T), points_on_line(P, k)) for k in 0:P.n-1]))
"True iff S meets every line."
is_blocking_set(P::Plane, S) = line_profile(P, S)[1] >= 1
"True iff S is a subplane of order m: any two of its points lie on a line that meets S in exactly m + 1 points."
function is_subplane(P::Plane, S, m::Integer)
    T = Set(S); length(T) == m^2 + m + 1 || return false
    v = collect(T)
    all(count(in(T), points_on_line(P, line_through(P, v[x], v[y]))) == m + 1 for x in eachindex(v) for y in x+1:lastindex(v))
end
"The unique point on two distinct lines (the dual of `line_through`)."
function point_on(P::Plane, k1::Integer, k2::Integer)
    k1 == k2 && throw(ArgumentError("point_on needs two distinct lines"))
    d1, _ = P.dpair[mod(k2 - k1, P.n)]
    mod(k1 + d1, P.n)
end

# ------------------------------------------------------------------ the incidence switch of the parallel machine
"""
    incidence_metrics(q; lanes = 1) -> NamedTuple

The switch of the Dhillon-Karmarkar machine itself: n processors (lines) and n memory modules (points), each with
a 1 x (q+1) selector tree per fibre lane towards its q+1 partners; a processor and a memory module are joined by
`lanes` fibres when they are incident. There are no hubs: a path is two selector trees.
"""
function incidence_metrics(q::Integer; lanes::Integer = 1)
    prime_power(q); n = q^2 + q + 1
    (n = n, degree = q + 1, fibres = n * (q + 1) * lanes, elements = 2n * q * lanes, stages = 2 * clog2(q + 1),
     matchings = q + 1, bipartite_moore = 2 * (1 + q + q^2), nodes = 2n, diameter = 3)
end

"""
    incidence_transfer(P, attach, E) -> X (n x n, lines x points)

`attach[k+1]` is the point processor k is connected to (a point of its line) or -1. X[k+1, p+1] is the power
fraction that reaches memory module p from processor k through the two selector trees, for every incident pair;
a module listens to the processor attached to it and is idle otherwise. A module may serve one processor.
"""
function incidence_transfer(P::Plane, attach::AbstractVector{<:Integer}, E::ElementModel)
    n = P.n; length(attach) == n || throw(ArgumentError("attach must have length n = $n"))
    d = clog2(P.q + 1); owner = fill(-1, n)
    for k in 0:n-1
        p = attach[k+1]; p < 0 && continue
        mod(p - k, n) in P.D || throw(ArgumentError("processor $k is not incident with memory module $p"))
        owner[p+1] == -1 || throw(ArgumentError("memory module $p is requested by two processors"))
        owner[p+1] = k
    end
    rk(k, p) = searchsortedfirst(points_on_line(P, k), p) - 1                 # leaf of p in the tree of processor k
    rp(p, k) = searchsortedfirst(sort(lines_through(P, p)), k) - 1            # leaf of k in the tree of module p
    X = zeros(n, n)
    for k in 0:n-1
        attach[k+1] < 0 && continue
        sk = rk(k, attach[k+1])
        for p in points_on_line(P, k)
            sp = owner[p+1] < 0 ? -1 : rp(p, owner[p+1])
            X[k+1, p+1] = tree_gain(E, d, sk, rk(k, p)) * tree_gain(E, d, sp, rp(p, k))
        end
    end
    X
end
"Worst crosstalk (dB) at a memory module, and the loss (dB) of the worst connection, for `incidence_transfer`."
function incidence_crosstalk(P::Plane, attach::AbstractVector{<:Integer}, E::ElementModel)
    X = incidence_transfer(P, attach, E); w = -Inf; il = 0.0
    for k in 0:P.n-1
        p = attach[k+1]; p < 0 && continue
        sig = X[k+1, p+1]; il = max(il, -10log10(sig))
        w = max(w, 10log10(max((sum(@view X[:, p+1]) - sig) / sig, 1e-30)))
    end
    (worst_dB = w, il_max_dB = il)
end

"k-ary d-cube (torus) network: nodes, degree, diameter."
torus_network_metrics(k::Integer, d::Integer) = (nodes = k^d, degree = k == 2 ? d : 2d, diameter = d * (k ÷ 2))

# ------------------------------------------------------------------ folded-torus floorplan of the fabric
"Position of logical coordinate x on a folded ring of length m: 0, 2, 4, ..., 5, 3, 1 (neighbours are two apart)."
fold_position(x::Integer, m::Integer) = x < cld(m, 2) ? 2x : 2 * (m - 1 - x) + 1

"""
    torus_layout(F; dims = Tuple(torus_dims(n)), fold = true) -> (x, len), both N x (q+1)

Two-dimensional floorplan on the torus Z_a x Z_b of the plane (n = a b, coprime): cell (i mod a, i mod b) holds the
port group of point i and the hub at position i. Each long-haul link is routed as an L (first along the row, then
along the column) on two wiring layers, on the folded torus so that no wire wraps around. `x` is the number of
perpendicular wires met by the link in the cells it traverses (end cells included: an upper estimate), `len` its
length in cell pitches. The output side is the mirror image and shares the same cells and layers.
"""
function torus_layout(F::Fabric; dims = Tuple(torus_dims(F.P.n)), fold::Bool = true)
    length(dims) == 2 || throw(ArgumentError("torus_layout needs n = a b with two coprime factors; n = $(F.P.n) gives $(dims)"))
    a, b = dims; P = F.P; n = P.n; q1 = P.q + 1
    a * b == n && gcd(a, b) == 1 || throw(ArgumentError("dims must be coprime with product n"))
    px(x) = fold ? fold_position(x, a) : x; py(y) = fold ? fold_position(y, b) : y
    cell(i) = (px(mod(i, a)) + 1, py(mod(i, b)) + 1)
    H = zeros(Int, a, b); V = zeros(Int, a, b); w = 2 * F.g                 # wires per incidence: g in, g out
    runs = Dict{NTuple{2,Int},Tuple{Vector{NTuple{2,Int}},Vector{NTuple{2,Int}}}}()
    for i in 0:n-1, k in lines_through(P, i)
        (x1, y1) = cell(i); (x2, y2) = cell(F.lpos[k+1])
        hr = [(x, y1) for x in min(x1, x2):max(x1, x2)]; vr = [(x2, y) for y in min(y1, y2):max(y1, y2)]
        for c in hr; H[c...] += w; end
        for c in vr; V[c...] += w; end
        runs[(i, k)] = (hr, vr)
    end
    x = zeros(Int, F.N, q1); len = zeros(Float64, F.N, q1)
    for p in 1:F.N, r in 0:q1-1
        i = point_of(F, p); k = F.branch[i+1, r+1]; hr, vr = runs[(i, k)]
        x[p, r+1] = sum(V[c...] for c in hr) + sum(H[c...] for c in vr) - 2w      # its own bundle at the corner cell
        len[p, r+1] = length(hr) + length(vr) - 1
    end
    x, len
end

"""
    il_matrix_layout(F, B, Es, x, len_mm) -> N x N insertion loss (dB), worst wavelength

As `il_matrix(F, B, E)` but with the crossings `x` and lengths `len_mm` (mm) of the long-haul links taken from a
floorplan such as `torus_layout` instead of the two-column tables.
"""
function il_matrix_layout(F::Fabric, B::Budget, Es, x::AbstractMatrix, len_mm::AbstractMatrix)
    fp = footprint(F, B)
    map(Iterators.product(1:F.N, 1:F.N)) do (a, b)
        _, ri, ro, ti, to = route(F, a, b); m = path_metrics(F, a, b)
        hub = F.hub == :sas ? fp.hub_side_mm * (0.5 + abs(ti - to) / (F.H - 1)) : 0.0
        el = Es === nothing ? m[1] * B.il_mzi : maximum(element_il(F, E, a, b) for E in Es)
        2B.il_fiber + el + m[2] * B.il_x_hub + (x[a, ri+1] + x[b, ro+1]) * B.il_x_long + B.n_via * B.il_via +
        m[1] * B.l_stage * 1e-4 * B.alpha_dev + 0.1 * (len_mm[a, ri+1] + len_mm[b, ro+1] + hub) * B.alpha_long
    end
end

"Number of 1 x 2 / 2 x 2 switch elements and of long-haul waveguides of the fabric."
function element_counts(F::Fabric)
    q = F.P.q; n = F.P.n; H = F.H
    sel = 2 * F.N * q                                           # a 1 x (q+1) tree has q elements
    hub = F.hub == :sas ? 2H * (H - 1) : F.hub == :xbar ? H^2 : monolithic_metrics(H, :benes).switches
    (selectors = sel, hub_each = hub, hubs = n, total = sel + n * hub, longhaul = 2 * F.N * (q + 1))
end

end # module
