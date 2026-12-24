# Maze router of the photonic interposer: metal 2 vertical, metal 3 horizontal, one wire per grid line (wire 4 um, via pad 8 um, grid 12 um: any two
# neighbours are legal).   julia route_metal.jl in.json out.json
# in:  metal (rectangles with their net), terms: net -> rectangles [x0 y0 x1 y1 layer] that the net has to join. "VSS#12" = that pad has to reach any metal of VSS.
import JSON
const J = JSON.parsefile(ARGS[1]); const G = Float64(J["grid"]); const NX = J["nx"]; const NY = J["ny"]
base(n) = String(split(n, '#')[1]); const IDS = Dict{String,Int32}(); id(n) = get!(IDS, base(n), Int32(length(IDS) + 1))
const OWN = zeros(Int32, NX, NY, 2)                                  # who may use a node: 0 anyone, n net n, -1 nobody
idx(c0, c1, n) = max(1, ceil(Int, c0 / G)):min(n, floor(Int, c1 / G))
function block!(l, x0, y0, x1, y1, n)                               # a node is blocked when an 8 um pad on it would come within 4 um of this metal
    for i in idx(x0 - 7.99, x1 + 7.99, NX), j in idx(y0 - 7.99, y1 + 7.99, NY); OWN[i, j, l] = (OWN[i, j, l] == 0 || OWN[i, j, l] == n) ? n : -1; end
end
for (l, k) in ((1, "M2"), (2, "M3")), r in J["metal"][k]; block!(l, Float64.(r[1:4])..., id(r[5])); end
let e = ceil(Int, J["edge"] / G) + 1; OWN[1:e, :, :] .= -1; OWN[NX-e:NX, :, :] .= -1; OWN[:, 1:e, :] .= -1; OWN[:, NY-e:NY, :] .= -1; end
const NOVIA = falses(NX, NY)                                          # a routed via here would be closer than 4 um to a fixed one
for r in J["vias"], i in idx(r[1] - 5.99, r[3] + 5.99, NX), j in idx(r[2] - 5.99, r[4] + 5.99, NY); NOVIA[i, j] = true; end
nodes(t) = (l = t[5] == "M2" ? 1 : 2; [(i, j, l) for i in idx(t[1], t[3], NX) for j in idx(t[2], t[4], NY)])
const DIST = fill(typemax(Int32), NX, NY, 2); const PREV = zeros(Int8, NX, NY, 2); const TOUCH = CartesianIndex{3}[]
"Cheapest path from the set S to the set T (bucket queue, A* with the distance to the box of T)."
function search(S, T, n)
    for c in TOUCH; DIST[c] = typemax(Int32); PREV[c] = 0; end; empty!(TOUCH); Tset = Set(T)
    x0, x1 = extrema(t -> t[1], T); y0, y1 = extrema(t -> t[2], T); h(i, j) = max(x0 - i, i - x1, 0) + max(y0 - j, j - y1, 0)
    Q = Dict{Int,Vector{NTuple{3,Int}}}(); f0 = typemax(Int)
    put(i, j, l, d, p) = if (OWN[i, j, l] == 0 || OWN[i, j, l] == n) && d < DIST[i, j, l]
        DIST[i, j, l] = d; PREV[i, j, l] = p; push!(TOUCH, CartesianIndex(i, j, l)); push!(get!(Q, d + h(i, j), NTuple{3,Int}[]), (i, j, l)); f0 = min(f0, d + h(i, j)); end
    for s in S; put(s..., 0, 9); end
    while !isempty(Q)
        while !haskey(Q, f0); f0 += 1; end; b = Q[f0]
        if isempty(b); delete!(Q, f0); isempty(Q) && return nothing; f0 = minimum(keys(Q)); continue; end
        i, j, l = pop!(b); d = Int(DIST[i, j, l]); d + h(i, j) < f0 && continue
        (i, j, l) in Tset && return (i, j, l)
        if l == 1; j < NY && put(i, j + 1, 1, d + 1, 1); j > 1 && put(i, j - 1, 1, d + 1, 2); NOVIA[i, j] || put(i, j, 2, d + 8, 5)
        else; i < NX && put(i + 1, j, 2, d + 1, 3); i > 1 && put(i - 1, j, 2, d + 1, 4); NOVIA[i, j] || put(i, j, 1, d + 8, 6); end
    end
    nothing
end
function back(e)
    p = [e]; (i, j, l) = e
    while PREV[i, j, l] != 9
        c = PREV[i, j, l]; c == 1 ? (j -= 1) : c == 2 ? (j += 1) : c == 3 ? (i -= 1) : c == 4 ? (i += 1) : c == 5 ? (l = 1) : (l = 2); push!(p, (i, j, l))
    end
    p
end
const RECTS = Any[]; const LEN = Dict{String,Float64}()
function emit!(p, net, S1, T1)
    n = id(net); b = base(net); xy(q) = (q[1] * G, q[2] * G)
    for (i, j, l) in p; OWN[i, j, l] = n; end
    k = 1
    while k < length(p)
        m = k; while m < length(p) && p[m+1][3] == p[k][3]; m += 1; end
        (a, c) = (xy(p[k]), xy(p[m])); push!(RECTS, Any[p[k][3] == 1 ? "M2" : "M3", min(a[1], c[1]) - 2, min(a[2], c[2]) - 2, max(a[1], c[1]) + 2, max(a[2], c[2]) + 2, b])
        LEN[b] = get(LEN, b, 0.0) + abs(a[1] - c[1]) + abs(a[2] - c[2])
        if m < length(p); (x, y) = xy(p[m]); push!(RECTS, Any["VIA2", x - 2, y - 2, x + 2, y + 2, b]); for l in ("M2", "M3"); push!(RECTS, Any[l, x - 4, y - 4, x + 4, y + 4, b]); end; end
        k = m + 1
    end
    for (q, m1) in ((p[end], S1), (p[1], T1)); m1 || continue                # an end on an electrode: via to metal 1
        (x, y) = xy(q); push!(RECTS, Any["VIA1", x - 2, y - 2, x + 2, y + 2, b], Any["M2", x - 4, y - 4, x + 4, y + 4, b]); end
end
T = J["terms"]; for (n, ts) in T, t in ts; t[5] == "M3" && id(n); end
span(ts) = isempty(ts) ? 0.0 : maximum(t -> t[1], ts) - minimum(t -> t[1], ts) + maximum(t -> t[2], ts) - minimum(t -> t[2], ts)
order = sort(collect(keys(T)); by = n -> (occursin('#', n), startswith(n, "pd") ? 0 : 1, span(T[n]), n)); failed = String[]
for net in order
    ts = T[net]; n = id(net)
    if occursin('#', net)                                                     # a supply bump: to the nearest metal of its net that is not its own pad
        S = nodes(ts[1]); own = Set((i, j) for i in idx(ts[1][1] - 20, ts[1][3] + 20, NX) for j in idx(ts[1][2] - 20, ts[1][4] + 20, NY))
        goal = [(i, j, l) for (l, k) in ((1, "M2"), (2, "M3")) for r in J["metal"][k] if r[5] == base(net) && r[3] - r[1] + r[4] - r[2] > 500 for i in idx(r[1] + 4, r[3] - 4, NX) for j in idx(r[2] + 4, r[4] - 4, NY) if !((i, j) in own)]
        e = search(S, goal, n); e === nothing ? push!(failed, net) : emit!(back(e), net, false, false); continue
    end
    comp = nodes(ts[1]); rest = collect(2:length(ts)); isempty(comp) && push!(failed, net * " terminal"); isM1(k) = ts[k][5] == "M2"
    used1 = isM1(1)
    while !isempty(rest)
        k = argmin(k -> abs(ts[k][1] - ts[1][1]) + abs(ts[k][2] - ts[1][2]), rest); goal = nodes(ts[k]); e = search(comp, goal, n)
        if e === nothing; push!(failed, net); break; end
        p = back(e); emit!(p, net, used1, isM1(k)); used1 = false; append!(comp, p); isM1(k) || append!(comp, goal); filter!(!=(k), rest)
    end
    length(ts) < 2 && push!(failed, net * " has one terminal")
end
open(io -> JSON.print(io, Dict("rects" => RECTS, "length_um" => LEN, "failed" => failed)), ARGS[2], "w")
println("routed ", length(order) - length(failed), " of ", length(order), " connections, ", round(sum(values(LEN)) / 1000), " mm")
