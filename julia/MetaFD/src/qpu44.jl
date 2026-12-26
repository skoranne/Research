# PRAMATRA 4x4: a chip of 16 qubit sites on a square grid. Needs qpuopt.jl (and the studio's QASM reader), QPUClock, TileTune.
#
# Hardware model. Each site is one lane: a delay loop that holds the photon of its present node, a GHZ source that makes the node's photons (and leaves, qpuleaf.jl), a read tile and detectors. A link tile sits on each of the 24 edges of
# the grid, so a controlled sign is possible only between neighbours; anything else needs SWAPs (three controlled signs each). The grid of link tiles is planar, but the photons of the four inner sites must cross a link guide on
# their way to the edge (fibre and detectors sit at the edge).
# Loss of one photon is the product of its parts (published numbers, arXiv 2404.17570, unless noted): see `loss_budget`.
using LinearAlgebra
"Grid of rows x cols sites, numbered row by row from 0; edges between neighbours."
struct Grid; rows::Int; cols::Int; end
sites(g::Grid) = g.rows * g.cols
xy(g::Grid, s) = (s ÷ g.cols, s % g.cols)
adjacent(g::Grid, a, b) = (p = xy(g, a); q = xy(g, b); abs(p[1] - q[1]) + abs(p[2] - q[2]) == 1)
edges(g::Grid) = [(a, b) for a in 0:sites(g)-1 for b in a+1:sites(g)-1 if adjacent(g, a, b)]
inner(g::Grid, s) = (p = xy(g, s); 0 < p[1] < g.rows - 1 && 0 < p[2] < g.cols - 1)
"Next site on a shortest path from a to b (rows first)."
step_to(g::Grid, a, b) = (p = xy(g, a); q = xy(g, b); p[1] != q[1] ? a + g.cols * sign(q[1] - p[1]) : a + sign(q[2] - p[2]))

"""Loss of one photon from source to detector, by part (fractions). mm: guide length on the chip; delay_ns: time it waits in fibre (1e-5 per ns, from 0.2 dB/km); fast: it passes a fast electro-optic phase shifter (read tile).
Parts: chip-fibre crossings (out and back in for each delay: 120 mdB each), detector (median 93.4 %), couplers (0.5 mdB per column passed, 7 columns for a tunable link tile), crossings (1.6 mdB), SiN guide 0.39 dB/m (multimode),
barium titanate shifter 100 mdB."""
function loss_budget(; inner_site = false, delays = 1, delay_ns = 40.0, mm = 10.0, fast = true, fibre_mdB = 120.0, detector = 0.934, coupler_mdB = 0.5, columns = 7 + 3, crossing_mdB = 1.6, guide_dB_m = 0.39, eo_mdB = 100.0)
    dB = Dict("chip-fibre" => 2delays * fibre_mdB / 1000, "couplers" => columns * coupler_mdB / 1000, "crossings" => (inner_site ? 2 : 0) * crossing_mdB / 1000, "guides" => guide_dB_m * mm / 1000, "fast shifter" => fast ? eo_mdB / 1000 : 0.0)
    part = Dict(k => 1 - 10^(-v / 10) for (k, v) in dB); part["detector"] = 1 - detector; part["fibre delay"] = 1 - (1 - 1e-5)^(delays * delay_ns)
    (total = 1 - prod(1 - v for v in values(part)), parts = sort(collect(part); by = x -> -x[2]))
end

"""route_qasm(src, g; place) -> (qasm, info): the program on the sites of the grid. Gates are lowered to one-qubit gates and cx/cz; a two-qubit gate between sites that are not neighbours moves its first qubit along a shortest path
with SWAPs (three cx each) until they are. Measurements go to the same classical bits, so the readout distribution does not change. place[q+1] = site of logical qubit q at the start (default: greedy by interaction)."""
function route_qasm(src, g::Grid; place = nothing)
    raw = Any[]; c = qc_parse(src; maxq = sites(g), ops = raw); n = c.n; n <= sites(g) || throw(ApiError(400, "$n qubits do not fit on $(g.rows) x $(g.cols) sites")); ops = QOP[]
    for o in raw
        x = (kind = o[1], g = nothing, q = o[1] == "gate" ? -1 : Int(o[2]), c = o[1] == "measure" ? Int(o[3]) : -1, cond = o[end-1], val = BigInt(o[end])); o[1] == "gate" || (push!(ops, x); continue)
        for l in qc_lower(c.gates[o[2]]); push!(ops, (; x..., g = l)); end
    end
    pos = place === nothing ? greedy_place(ops, n, g) : copy(place); out = QOP[]; swaps = 0
    for o in ops
        if o.kind != "gate"; push!(out, (; o..., q = pos[o.q+1])); continue; end
        q = o.g.qubits
        if length(q) == 2
            hops = 0
            while !adjacent(g, pos[q[1]+1], pos[q[2]+1])
                (hops += 1) > g.rows + g.cols && error("route_qasm: no path between sites $(pos[q[1]+1]) and $(pos[q[2]+1]) (qubits $q, places $pos)"); a = pos[q[1]+1]; b = step_to(g, a, pos[q[2]+1]); for (u, v) in ((a, b), (b, a), (a, b)); push!(out, qo_gate("cx", u, v; like = o)); end; swaps += 1
                k = findfirst(==(b), pos); pos[q[1]+1] = b; k === nothing || (pos[k] = a)
            end
        end
        push!(out, (; o..., g = QcGate(o.g.name, [pos[x+1] for x in q], o.g.params)))
    end
    c2 = (; qregs = [("s", 0, sites(g))], cregs = c.cregs); (qasm = qo_write(out, c2), info = (swaps = swaps, two_qubit = qo_links(out), place = pos))
end
"Start places: the qubit with most partners in the middle, then each next qubit next to the partners it has most gates with."
function greedy_place(ops, n, g::Grid)
    w = zeros(Int, n, n); for o in ops; if o.kind == "gate" && length(o.g.qubits) == 2; a, b = o.g.qubits .+ 1; w[a, b] += 1; w[b, a] += 1; end; end
    pos = fill(-1, n); free = Set(0:sites(g)-1); mid = (g.rows ÷ 2) * g.cols + g.cols ÷ 2; dist(a, b) = (p = xy(g, a); q = xy(g, b); abs(p[1] - q[1]) + abs(p[2] - q[2]))
    for q in sortperm([-sum(w[i, :]) for i in 1:n]; alg = MergeSort)
        cost(s) = sum(w[q, j] * dist(s, pos[j]) for j in 1:n if pos[j] >= 0; init = 0) * 100 + dist(s, mid); s = argmin(cost, collect(free)); pos[q] = s; delete!(free, s)
    end
    pos
end
"Controlled signs of a plan that join sites that are not neighbours (must be empty after route_qasm)."
grid_violations(pl, g::Grid) = [(o.q - 1, o.r - 1) for o in pl.ops if o.kind === :cz && !adjacent(g, o.q - 1, o.r - 1)]
