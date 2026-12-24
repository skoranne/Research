# OCSRouter: the optical circuit switch as a router that is programmed by a protocol, and the mathematics behind it.
# Add-on to src/pgocs.jl and src/ocs_cad.jl (include both first):
#     include("../src/pgocs.jl"); include("../src/ocs_cad.jl"); include("../src/ocs_router.jl"); using .OCSRouter
#
# 1. Incidence (Gruenbaum, Configurations of Points and Lines): a cyclic configuration C_n(B) has the points Z_n and the
#    lines k + B. It is a configuration (two points on at most one line) exactly when the differences of B are
#    distinct, and a projective plane when they are also all of Z_n \ {0}. `Config` holds any of them, routes on
#    them (one line when two points are collinear, a chain of lines otherwise) and reports what a smaller base block
#    costs: fewer links per point, more hops.
# 2. Representation theory: the incidence matrix of C_n(B) is a sum of powers of the cyclic shift, so the characters
#    of Z_n diagonalise it. `character_spectrum` gives |chi_j(B)|^2; it is flat (= k - 1) exactly for a plane. The
#    second eigenvalue bounds the edge expansion, the bisection width and the number of waveguide crossings of ANY
#    drawing of the incidence graph (`expansion_bounds`); `levi_drawing_crossings` counts those of the two-column
#    drawing for comparison.
# 3. Group theory: the multipliers of B (`multipliers`; Hall's theorem puts p among them for a Singer set) and the
#    translations generate the automorphisms the designer can use. A connection pattern that is the action of a
#    group element (`group_round`) loads every hub alike; the N - 1 translations of Z_n x Z_g are a round-robin
#    schedule in which every ordered pair of ports is connected exactly once (`round_robin`).
# 4. A lower bound: the longest path of a single-path fabric of 1 x 2 elements has ceil(2 log2 N) stages or more
#    (`stage_lower_bound`); `linear_space_stage_minimum` gives the fewest stages of fabrics with complete trees over
#    the admissible parameters of all 2-(v, k, 1) designs.
# 5. The protocol compiler: `compile_protocol` turns an `ocs-protocol/1` object (frames of connect / release /
#    group-pattern operations) into an `ocs-timeline/1` object: for every frame the circuits set and cleared with
#    their element settings, the circuits left untouched (the fabric is strict-sense non-blocking: none is ever
#    moved), hub load, loss, and a check of the whole state by tracing the light.
module OCSRouter

using ..PGOCS
using ..PGOCS: clog2, point_of, member_of, terminal
using ..OCSCAD: json_parse, json_string, dget

export Config, cyclic_config, plane_config, is_configuration, config_params, config_route, config_diameter, levi_girth,
       character_spectrum, expansion_bounds, levi_drawing_crossings, multipliers, group_round, round_robin, hub_load,
       stage_lower_bound, linear_space_stage_minimum, compile_protocol, example_protocol, symmetry_report,
       ProtectedFabric, protected_route, protection_report,
       PROTOCOL_FORMAT, TIMELINE_FORMAT

const PROTOCOL_FORMAT = "ocs-protocol/1"
const TIMELINE_FORMAT = "ocs-timeline/1"
const Obj = Vector{Pair{String,Any}}
obj(ps::Pair...) = Pair{String,Any}[String(k) => v for (k, v) in ps]
r4(x) = round(Float64(x); digits = 4)

# ------------------------------------------------------------------ incidence
"""
    Config

A cyclic configuration C_n(B): points 0..n-1, line k = k + B (mod n). `joint[i+1, j+1]` is the line through the
points i and j, or -1 when they are not collinear.
"""
struct Config
    n::Int
    base::Vector{Int}
    joint::Matrix{Int}
end

"True when the differences of `base` modulo n are distinct: two points then lie on at most one line."
function is_configuration(n::Integer, base::AbstractVector{<:Integer})
    b = mod.(base, n); allunique(b) || return false
    seen = falses(n)
    for x in b, y in b
        x == y && continue
        d = mod(x - y, n); seen[d+1] && return false
        seen[d+1] = true
    end
    true
end

"""
    cyclic_config(n, base) -> Config

Gruenbaum's cyclic configuration (n_k), k = length(base). Throws unless the differences of `base` are distinct.
"""
function cyclic_config(n::Integer, base::AbstractVector{<:Integer})
    is_configuration(n, base) || throw(ArgumentError("base $(collect(base)) mod $n is not a configuration: a difference repeats"))
    b = sort(mod.(base, n)); J = fill(-1, n, n)
    for k in 0:n-1, x in b, y in b
        x == y || (J[mod(k + x, n)+1, mod(k + y, n)+1] = k)
    end
    Config(Int(n), b, J)
end
"The plane PG(2, q) as a configuration: its Singer difference set."
plane_config(q::Integer) = cyclic_config(q^2 + q + 1, singer_difference_set(q))
line_points(C::Config, k::Integer) = sort([mod(k + b, C.n) for b in C.base])
point_lines(C::Config, i::Integer) = sort([mod(i - b, C.n) for b in C.base])

"""
    config_params(C) -> NamedTuple

(n_k) parameters: k points per line and lines per point, the number of points collinear with a given point, the
`deficiency` n - 1 - k(k-1) (points NOT collinear with it; 0 for a projective plane), and `linear_space`.
"""
function config_params(C::Config)
    k = length(C.base); col = k * (k - 1)
    (n = C.n, k = k, collinear_with_a_point = col, deficiency = C.n - 1 - col, linear_space = col == C.n - 1, flags = C.n * k)
end

"""
    config_route(C, i, j) -> Vector of (line, from, to)

Route between two points: the one line through both when they are collinear, otherwise a shortest chain of lines
(breadth first over the points, the smaller relay point first). Empty for i == j.
"""
function config_route(C::Config, i::Integer, j::Integer)
    (0 <= i < C.n && 0 <= j < C.n) || throw(ArgumentError("points are 0..$(C.n - 1)"))
    i == j && return NTuple{3,Int}[]
    C.joint[i+1, j+1] >= 0 && return [(C.joint[i+1, j+1], Int(i), Int(j))]
    prev = fill(-1, C.n); prev[i+1] = i; fr = [Int(i)]
    while !isempty(fr) && prev[j+1] < 0
        nx = Int[]
        for u in fr, v in 0:C.n-1
            (prev[v+1] < 0 && C.joint[u+1, v+1] >= 0) && (prev[v+1] = u; push!(nx, v))
        end
        fr = nx
    end
    prev[j+1] < 0 && throw(ArgumentError("points $i and $j are not connected"))
    path = NTuple{3,Int}[]; v = Int(j)
    while v != i
        u = prev[v+1]; pushfirst!(path, (C.joint[u+1, v+1], u, v)); v = u
    end
    path
end
"Largest number of lines on a route between two points (1 for a linear space)."
config_diameter(C::Config) = maximum(length(config_route(C, 0, j)) for j in 1:C.n-1)       # the translations act transitively

"Girth of the incidence (Levi) graph: 6 for a plane, at least 6 for every configuration."
function levi_girth(C::Config)
    n = C.n; adj(v) = v < n ? [n + k for k in point_lines(C, v)] : line_points(C, v - n)
    best = typemax(Int); dist = fill(-1, 2n); par = fill(-1, 2n)
    fill!(dist, -1); dist[1] = 0; fr = [0]                                  # vertex-transitive on the points: one root suffices
    while !isempty(fr)
        nx = Int[]
        for u in fr, w in adj(u)
            if dist[w+1] < 0
                dist[w+1] = dist[u+1] + 1; par[w+1] = u; push!(nx, w)
            elseif par[u+1] != w
                best = min(best, dist[u+1] + dist[w+1] + 1)
            end
        end
        fr = nx
    end
    best
end

# ------------------------------------------------------------------ characters
"""
    character_spectrum(n, base) -> Vector, j = 1..n-1

|chi_j(B)|^2 with chi_j(B) = sum over b in B of exp(2 pi i j b / n): the non-trivial eigenvalues of N N^T, N the
incidence matrix of the cyclic configuration. They sum to n k - k^2, and all equal k - 1 exactly when B is a
perfect difference set (a projective plane).
"""
character_spectrum(n::Integer, base::AbstractVector{<:Integer}) = [abs2(sum(cis(2π * j * b / n) for b in base)) for j in 1:n-1]

"""
    expansion_bounds(n, base) -> NamedTuple

From the second eigenvalue lambda = max |chi_j(B)| of the incidence graph (2n vertices, degree k): every set S of
vertices has at least (k - lambda) |S| |V - S| / 2n edges leaving it, so every cut into parts of at least a third
of the vertices has at least `bisection` = 2 (k - lambda) 2n / 9 edges. Pach, Shahrokhi and Szegedy's inequality
b <= 10 sqrt(cr) + 2 sqrt(sum of squared degrees) turns that into `crossings_spectral`, a lower bound on the
crossings of any drawing; `crossings_lemma` is the crossing-lemma bound E^3 / (64 V^2) (valid for E >= 4 V).
"""
function expansion_bounds(n::Integer, base::AbstractVector{<:Integer})
    k = length(base); lam = sqrt(maximum(character_spectrum(n, base))); V = 2n; E = n * k
    bis = 2 * (k - lam) * V / 9; ssq = V * k^2
    (degree = k, lambda = lam, gap = k - lam, bisection = bis, crossings_spectral = bis > 2sqrt(ssq) ? ((bis - 2sqrt(ssq)) / 10)^2 : 0.0,
     crossings_lemma = E >= 4V ? E^3 / (64 * V^2) : 0.0, edges = E, vertices = V)
end

"""
    levi_drawing_crossings(C; t=1, c=0) -> Int

Crossings of the two-column drawing of the incidence graph: points in the order of t i, lines in the order of
k + c, each vertex fanning its k links out in the order of their far ends.
"""
function levi_drawing_crossings(C::Config; t::Integer = 1, c::Integer = 0)
    gcd(t, C.n) == 1 || throw(ArgumentError("t must be a unit mod n"))
    n = C.n; k = length(C.base); ppos(i) = mod(t * i, n); lpos(l) = mod(l + c, n)
    L = Int[]; R = Int[]
    for l in 0:n-1
        ps = sort(line_points(C, l); by = ppos)
        for (s, p) in enumerate(ps)
            ls = sort(point_lines(C, p); by = lpos)
            push!(L, lpos(l) * k + s - 1); push!(R, ppos(p) * k + findfirst(==(l), ls) - 1)
        end
    end
    sum(PGOCS.bipartite_crossings(L, R)) ÷ 2
end

# ------------------------------------------------------------------ groups
"""
    multipliers(n, base) -> Vector of (t, c)

The units t of Z_n with t B = B + c: together with the translations they are automorphisms x -> t x + s of the
cyclic configuration. For the Singer difference set of PG(2, p^e) the powers of p are among them (Hall).
"""
function multipliers(n::Integer, base::AbstractVector{<:Integer})
    b = sort(mod.(base, n)); out = NTuple{2,Int}[]
    for t in 1:n-1
        gcd(t, n) == 1 || continue
        tb = mod.(t .* b, n)
        for c in 0:n-1
            sort(mod.(b .+ c, n)) == sort(tb) && (push!(out, (t, c)); break)
        end
    end
    out
end

"""
    group_round(F; d=0, e=0, t=1) -> perm

The connection pattern of a group element on the ports of the fabric: the port (point i, member s) is sent to
(t i + d mod n, s + e mod g). `t = 1`: a translation of Z_n x Z_g. Ports sent to themselves are left unconnected.
"""
function group_round(F::Fabric; d::Integer = 0, e::Integer = 0, t::Integer = 1)
    n = F.P.n; gcd(t, n) == 1 || throw(ArgumentError("t must be a unit mod n"))
    perm = zeros(Int, F.N)
    for a in 1:F.N
        i = point_of(F, a); s = member_of(F, a)
        b = mod(t * i + d, n) * F.g + mod(s + e, F.g) + 1
        b == a || (perm[a] = b)
    end
    perm
end

"The N - 1 non-trivial translations (d, e) of Z_n x Z_g: in these rounds every ordered pair of distinct ports is connected exactly once."
round_robin(F::Fabric) = [(d, e) for d in 0:F.P.n-1 for e in 0:F.g-1 if (d, e) != (0, 0)]

"Circuits carried by each hub for the connection pattern `perm`."
function hub_load(F::Fabric, perm::AbstractVector{<:Integer})
    load = zeros(Int, F.P.n)
    for a in 1:F.N
        perm[a] == 0 && continue
        load[route(F, a, perm[a])[1]+1] += 1
    end
    load
end

"""
    symmetry_report(F) -> Obj

What the automorphisms leave to design: the translations are transitive on the points and on the hubs, so there is
one hub and one port group up to position, and the links fall into q + 1 classes (one per element of D).
"""
function symmetry_report(F::Fabric)
    P = F.P; m = multipliers(P.n, P.D)
    obj("translations" => P.n, "multipliers" => [x[1] for x in m], "automorphisms_used" => P.n * length(m),
        "hub_classes" => 1, "port_group_classes" => 1, "link_classes" => P.q + 1,
        "distinct_designs" => obj("hub" => 1, "selector" => 1, "link" => P.q + 1),
        "instances" => obj("hubs" => P.n, "selectors" => 2 * F.N, "links" => 2 * P.n * (P.q + 1) * F.g))
end

# ------------------------------------------------------------------ a lower bound on the stages
"""
    stage_lower_bound(N) -> Int

Elements on the longest path of ANY single-path fabric of 1 x 2 and 2 x 1 elements with N ports: ceil(2 log2 N).
(The paths of one input to the N outputs form a binary tree, so they hold N log2 N splitting elements or more in
all; the same for the combining elements into one output; hence the mean over all connections is at least
2 log2 N.) Trees of equal depth, as in `linear_space_stage_minimum`, need 2 ceil(log2 N) when N is not a power of 2.
"""
stage_lower_bound(N::Integer) = ceil(Int, 2 * log2(N) - 1e-12)

"""
    linear_space_stage_minimum(N; vmax=4N) -> (stages, designs)

Fewest stages 2 ceil(log2 r) + 2 ceil(log2 k g) (complete binary trees) of a fabric with ports on the points of a 2-(v, k, 1) design (r
blocks through a point, g = ceil(N / v) ports per point, a k g x k g switch-and-select hub per block), over all
parameters that pass the divisibility conditions and Fisher's inequality. Admissible parameters need not belong
to a design, so this is a lower bound for the family; `designs` lists the parameters that attain it.
"""
function linear_space_stage_minimum(N::Integer; vmax::Integer = 4N)
    best = typemax(Int); list = NTuple{4,Int}[]
    for v in 2:vmax, k in 2:v
        (v - 1) % (k - 1) == 0 || continue
        r = (v - 1) ÷ (k - 1); (v * r) % k == 0 || continue
        b = v * r ÷ k; (k == v || b >= v) || continue
        g = cld(N, v); st = 2 * clog2(r) + 2 * clog2(k * g)
        st < best && (best = st; empty!(list))
        st == best && push!(list, (v, k, r, g))
    end
    best, list
end

# ------------------------------------------------------------------ the protocol compiler
"Bits (most significant first) that steer a binary tree of `depth` levels to leaf `r`."
bits(r::Integer, depth::Integer) = depth == 0 ? "" : string(r; base = 2, pad = depth)

"""
    compile_protocol(F, proto; loss=nothing, ports_in=1:N, ports_out=1:N, t_switch_us=nothing) -> Obj

Compile an `ocs-protocol/1` object for the fabric `F`. The protocol is a list of frames; a frame holds operations
that are applied in order to the state of the switch:

    {"op": "connect", "pairs": [[input, output], ...]}        new circuits; both ports must be free
    {"op": "release", "inputs": [input, ...]}                 clear the circuits of these inputs
    {"op": "release_all"}
    {"op": "pattern", "kind": "translation", "d": 3, "e": 0}  the action of a group element on all free ports:
    {"op": "pattern", "kind": "multiplier", "t": 5, "d": 0}   (point i, member s) -> (t i + d, s + e)
    {"op": "pattern", "kind": "round_robin", "round": 17}     round 1 .. N-1 of the all-to-all schedule

The result (`ocs-timeline/1`) lists for every frame the circuits set (hub, selector branches and tree bits, hub
terminals, loss) and cleared, how many circuits were left untouched, the hub load, the worst loss among the
circuits that are up, and whether the traced state equals the requested one. `loss[a, b]` is the fibre-to-fibre
loss matrix in dB. A connect that needs a busy port is an error of the protocol, not of the switch.
"""
function compile_protocol(F::Fabric, proto::AbstractDict; loss = nothing, ports_in = 1:F.N, ports_out = 1:F.N, t_switch_us = nothing)
    get(proto, "format", "") == PROTOCOL_FORMAT || throw(ArgumentError("protocol format must be \"$PROTOCOL_FORMAT\""))
    frames = get(proto, "frames", nothing); frames isa AbstractVector || throw(ArgumentError("protocol needs \"frames\""))
    ins = Set(Int.(collect(ports_in))); outs = Set(Int.(collect(ports_out)))
    perm = zeros(Int, F.N); busy = falses(F.N)                       # busy[b]: output b carries a circuit
    ds = clog2(F.P.q + 1); dh = F.hub == :sas ? clog2(F.H) : 0; rr = round_robin(F)
    slot_us = get(proto, "slot_us", nothing); out = Any[]; peak = 0; worst = 0.0; allok = true; nset = 0; nclr = 0
    function row(a, b)
        k, ri, ro, ti, to = route(F, a, b)
        r = obj("input" => a, "output" => b, "hub" => k, "input_tree_bits" => bits(ri, ds), "hub_in" => ti, "hub_out" => to,
                "hub_demux_bits" => bits(to, dh), "hub_mux_bits" => bits(ti, dh), "output_tree_bits" => bits(ro, ds))
        loss === nothing || push!(r, "il_dB" => r4(loss[a, b]))
        r
    end
    for (fi, fr) in enumerate(frames)
        fr isa AbstractDict || throw(ArgumentError("frame $fi is not an object"))
        before = copy(perm); set = Tuple{Int,Int}[]; cleared = Int[]
        function connect!(a, b)
            a in ins || throw(ArgumentError("frame $fi: input $a is not a port of this switch"))
            b in outs || throw(ArgumentError("frame $fi: output $b is not a port of this switch"))
            perm[a] == 0 || throw(ArgumentError("frame $fi: input $a already carries a circuit"))
            busy[b] && throw(ArgumentError("frame $fi: output $b already carries a circuit"))
            perm[a] = b; busy[b] = true
        end
        release!(a) = (b = perm[a]; b == 0 || (perm[a] = 0; busy[b] = false))
        for (oi, op) in enumerate(get(fr, "ops", Any[]))
            kind = get(op, "op", "")
            if kind == "connect"
                for c in get(op, "pairs", Any[])
                    (c isa AbstractVector && length(c) == 2 && all(x -> x isa Integer, c)) || throw(ArgumentError("frame $fi: a pair is [input, output]"))
                    connect!(Int(c[1]), Int(c[2]))
                end
            elseif kind == "release"
                for a in get(op, "inputs", Any[])
                    (a isa Integer && 1 <= a <= F.N) || throw(ArgumentError("frame $fi: release of $a, not a port"))
                    release!(Int(a))
                end
            elseif kind == "release_all"
                foreach(release!, 1:F.N)
            elseif kind == "pattern"
                pk = get(op, "kind", "")
                pp = pk == "translation" ? group_round(F; d = Int(get(op, "d", 0)), e = Int(get(op, "e", 0))) :
                     pk == "multiplier" ? group_round(F; t = Int(op["t"]), d = Int(get(op, "d", 0)), e = Int(get(op, "e", 0))) :
                     pk == "round_robin" ? (1 <= Int(op["round"]) <= length(rr) || throw(ArgumentError("frame $fi: round must be 1..$(length(rr))"));
                                            group_round(F; d = rr[Int(op["round"])][1], e = rr[Int(op["round"])][2])) :
                     throw(ArgumentError("frame $fi: unknown pattern \"$pk\""))
                for a in 1:F.N                                           # on the ports of this switch that are free
                    b = pp[a]
                    (b != 0 && a in ins && b in outs && perm[a] == 0 && !busy[b]) && connect!(a, b)
                end
            else
                throw(ArgumentError("frame $fi, operation $oi: unknown op \"$kind\""))
            end
        end
        for a in 1:F.N
            before[a] == perm[a] && continue
            before[a] != 0 && push!(cleared, a)
            perm[a] != 0 && push!(set, (a, perm[a]))
        end
        pr = compile(F, perm); ok = verify(F, pr, perm); allok &= ok
        up = count(!=(0), perm); peak = max(peak, up); load = hub_load(F, perm)
        il = (loss === nothing || up == 0) ? nothing : maximum(loss[a, perm[a]] for a in 1:F.N if perm[a] != 0)
        il === nothing || (worst = max(worst, il))
        untouched = count(a -> before[a] != 0 && before[a] == perm[a], 1:F.N)
        nset += length(set); nclr += length(cleared)
        f = obj("slot" => get(fr, "slot", fi - 1), "set" => [row(a, b) for (a, b) in set], "cleared" => cleared, "circuits_up" => up,
                "circuits_untouched" => untouched, "elements_reprogrammed" => (length(set) + length(cleared)) * (2ds + 2dh),
                "hub_load_max" => maximum(load), "hubs_in_use" => count(>(0), load), "il_max_dB" => il === nothing ? nothing : r4(il), "verified" => ok)
        t_switch_us === nothing || push!(f, "guard_us" => (isempty(set) && isempty(cleared)) ? 0.0 : Float64(t_switch_us))
        push!(out, f)
    end
    res = obj("format" => TIMELINE_FORMAT, "fabric" => obj("q" => F.P.q, "ports_per_point" => F.g, "ports" => F.N, "hub" => String(F.hub)),
              "frames" => out, "summary" => obj("frames" => length(out), "circuits_set" => nset, "circuits_cleared" => nclr, "circuits_peak" => peak,
              "il_max_dB" => loss === nothing ? nothing : r4(worst), "stages_per_circuit" => 2ds + 2dh, "rearrangements" => 0, "verified" => allok))
    if slot_us !== nothing && t_switch_us !== nothing
        push!(res[end].second, "slot_us" => Float64(slot_us)); push!(res[end].second, "guard_fraction" => r4(t_switch_us / slot_us))
    end
    res
end

"""
    example_protocol(F; ports_in, ports_out, slot_us=1000.0) -> Dict

A protocol that exercises every operation on the ports given: a few explicit circuits, a release, three rounds of
the all-to-all schedule with a full release between them, and a multiplier pattern.
"""
function example_protocol(F::Fabric; ports_in = 1:F.N, ports_out = 1:F.N, slot_us = 1000.0)
    pi_ = sort(collect(ports_in)); po = sort(collect(ports_out)); m = multipliers(F.P.n, F.P.D)
    t = length(m) > 1 ? m[2][1] : 1; d = length(m) > 1 ? m[2][2] : 1
    pairs = Any[Any[pi_[1], po[end]], Any[pi_[2], po[end-1]], Any[pi_[end], po[1]]]
    fr(s, ops...) = Dict{String,Any}("slot" => s, "ops" => Any[ops...])
    op(k; kw...) = Dict{String,Any}("op" => k, (String(a) => b for (a, b) in kw)...)
    Dict{String,Any}("format" => PROTOCOL_FORMAT, "slot_us" => slot_us, "frames" => Any[
        fr(0, op("connect"; pairs = pairs)),
        fr(1, op("release"; inputs = Any[pi_[2]]), op("connect"; pairs = Any[Any[pi_[3], po[end-1]]])),
        fr(2, op("release_all"), op("pattern"; kind = "round_robin", round = 1)),
        fr(3, op("release_all"), op("pattern"; kind = "round_robin", round = F.g + 1)),
        fr(4, op("release_all"), op("pattern"; kind = "translation", d = 1, e = 0)),
        fr(5, op("release_all"), op("pattern"; kind = "multiplier", t = t, d = d))])
end

# ------------------------------------------------------------------ protection
"""
    ProtectedFabric(q; g=1, hub=:sas, t2=nothing)

Two fabrics on the same ports: the working plane with the lines k + D and a protection plane with the lines
k + t2 D, where t2 is a unit that is not a multiplier of D (so no line of one plane is a line of the other). Two
ports on different points then have two paths, through two different hubs and over different links: the failure
of any one hub, or of any set of hubs of one plane, blocks no connection. A port has one 1 x 2(q+1) selector
(one more stage per side than the single plane); `t2 = nothing` takes the smallest admissible unit.
"""
struct ProtectedFabric
    work::Fabric
    prot::Fabric
    t2::Int
end
function ProtectedFabric(q::Integer; g::Integer = 1, hub::Symbol = :sas, t2 = nothing)
    W = Fabric(q; g = g, hub = hub); n = W.P.n; mult = Set(first.(multipliers(n, W.P.D)))
    cand = [t for t in 2:n-1 if gcd(t, n) == 1 && !(t in mult)]
    isempty(cand) && throw(ArgumentError("PG(2,$q): every unit is a multiplier, no second plane"))
    t = t2 === nothing ? first(cand) : Int(t2)
    t in cand || throw(ArgumentError("t2 = $t is a multiplier of D or not a unit: the second plane would be the first"))
    ProtectedFabric(W, Fabric(q; g = g, hub = hub, t = t), t)
end

"""
    protected_route(PF, a, b; failed=()) -> (plane, hub, r_in, r_out, t_in, t_out) or nothing

Route a -> b on the working plane (plane 1) unless its hub is in `failed`, a collection of (plane, hub) pairs;
then on the protection plane (plane 2). `nothing` when both hubs have failed.
"""
function protected_route(PF::ProtectedFabric, a::Integer, b::Integer; failed = ())
    for (pl, F) in ((1, PF.work), (2, PF.prot))
        r = route(F, a, b; avoid = [h for (p, h) in failed if p == pl])
        r === nothing || return (pl, r...)
    end
    nothing
end

"""
    protection_report(PF) -> NamedTuple

Stages on a path, hubs and elements against the single plane, and what failures the pair of planes survives:
connections lost for the worst single hub failure and for the worst pair of hub failures (one in each plane).
"""
function protection_report(PF::ProtectedFabric)
    F = PF.work; n = F.P.n; q = F.P.q; ds1 = clog2(q + 1); ds2 = clog2(2 * (q + 1)); dh = F.hub == :sas ? clog2(F.H) : 0
    el(d, leaves) = leaves - 1                                         # 1 x 2 elements of a tree
    sel1 = 2 * F.N * el(ds1, q + 1); sel2 = 2 * F.N * el(ds2, 2 * (q + 1)); hub1 = n * 2 * F.H * (F.H - 1)
    # worst pair of failures: hub h1 of plane 1 and hub h2 of plane 2 share at most one point pair? count the pairs of points on both
    worst2 = 0
    for h2 in 0:n-1
        c = length(intersect(points_on_line(PF.work.P, 0), points_on_line(PF.prot.P, h2)))
        worst2 = max(worst2, c * (c - 1) * F.g^2 + (c >= 1 ? 0 : 0))
    end
    (stages_single = 2ds1 + 2dh, stages_protected = 2ds2 + 2dh, hubs_single = n, hubs_protected = 2n, elements_single = sel1 + hub1,
     elements_protected = sel2 + 2hub1, lost_single_failure = 0, lost_worst_double_failure = worst2,
     connections = F.N * (F.N - 1))
end

end # module
