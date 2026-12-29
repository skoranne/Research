# OneWay: a photonic processor of many qubits from three small tiles, run by measurements, programmed in OpenQASM 2.0.
# Add-on file: include qpu22.jl first (permanents);  using .OneWay
#
# Why not a larger copy of the 2 x 2 chip (qpu22.jl): its gates are known to have worked only when all photons are detected at the end, so N qubits work with probability 3^-N and gates cannot follow each other.
# Here entanglement is announced by detectors before it is used, a failed link is tried again, and the program is only a choice of measurement phases.
#
# Tiles (all are columns of directional couplers and phase sections, computed whole by chip2d.jl):
#   GHZ   6 single photons, 12 guides; three clicks announce |000> + |111> in the other three photons, probability 1/32 (heralding scheme of Varnava, Browne and Rudolph 2008)
#   LINK  one photon of each of two such states, 4 guides: 50:50 inside each qubit, phase, one full crossing, 50:50. Probability 1/2: controlled sign between the two states (up to known phases);
#         otherwise only known phases: the two states stay intact but for the photon spent, and the link is tried again with the next photon.
#   READ  phase and 50:50 on one photon.
# A state |0..0> + |1..1> with enough photons is one node: a computational qubit that carries spare photons for its links. A gate H Z(a) moves a qubit to a new node: link old and new, read the old one at phase a.
# Phases that the random outcomes leave behind are taken into later settings; bit flips are remembered per lane. So the program always gives the same answer, whatever the detectors say.
#
# Simulation: one amplitude per lane pattern, every link and every read is the 2 x 2 or diagonal operator that the FDTD amplitudes of its tile give (permanents for two photons). Outcomes are drawn from the ideal
# probabilities and the run is weighted by its norm, which keeps the statistics exact for lossless imperfect tiles.
module OneWay
using LinearAlgebra, Random
const HAS_KA = Base.find_package("KernelAbstractions") !== nothing        # only for run_oneway with a backend; the studio does without it
@static if HAS_KA; import KernelAbstractions as KA; end
import ..QPU22: permanent
export Tiles, ideal_tiles, tiles_from, ghz_columns, ghz_analysis, link_columns, link_outcomes, boosted_link_matrix, boosted_link_outcomes, boosted_link_outcomes_exact, boosted_tiles, boosted_tiles_exact, Program, compile, compile_grid, run_oneway, logical_vector, resources, resources_boosted, grid_round, coupler

coupler(k) = ComplexF64[sqrt(1-k) im*sqrt(k); im*sqrt(k) sqrt(1-k)]
embed(n, prs, k) = (M = Matrix{ComplexF64}(I, n, n); for (a, b) in prs; M[[a, b], [a, b]] = coupler(k); end; M)
# ------------------------------------------------------------------ GHZ tile
"Guides: h10 o10 o11 h11 | h20 o20 o21 h21 | h30 o30 o31 h31 (o = kept, h = announcing). The photons enter all o. The last coupler joins the two outermost guides, which are led round the sources."
ghz_columns() = [([(2, 3), (6, 7), (10, 11)], 0.5), ([(1, 2), (3, 4), (5, 6), (7, 8), (9, 10), (11, 12)], 0.5), ([(4, 5), (8, 9)], 0.5)]
const GIN = (2, 3, 6, 7, 10, 11); const GPAIR = ((4, 5), (8, 9), (12, 1))
ghz_matrix(C = ghz_columns()) = foldl((M, c) -> embed(12, c...) * M, C; init = Matrix{ComplexF64}(I, 12, 12))
"""ghz_analysis(S; last) -> (p, fidelity, amps, flip, leak): S 12 x 12 rail matrix (without the outer coupler `last`). p: probability that each announcing pair clicks once. Per click pattern the state is a|000> + b|111> with a phase
known from the ideal tile, which is removed. fidelity: mean overlap with (|000> + |111>)/sqrt 2; amps: mean (a, b); flip: probability that one photon is in the other rail than the other two; leak: photons in the wrong guides."""
function ghz_analysis(S; last = coupler(0.5))
    join_ends(S, l) = (L = Matrix{ComplexF64}(I, 12, 12); L[[12, 1], [12, 1]] = l; L * S); S = join_ends(S, last); S0 = join_ends(ghz_matrix(), coupler(0.5))
    on = [2, 3, 6, 7, 10, 11]; p = f = flip = leak = 0.0; amps = zeros(ComplexF64, 2); G = collect(GIN)
    for c in Iterators.product(1:2, 1:2, 1:2)
        h = [GPAIR[k][c[k]] for k in 1:3]; v = zeros(ComplexF64, 8); pt = 0.0; r = permanent(S0[vcat(h, [3, 7, 11]), G]) / permanent(S0[vcat(h, [2, 6, 10]), G])
        for i in 1:6, j in i:6, k in j:6
            o = on[[i, j, k]]; A = permanent(S[vcat(h, o), G]) / sqrt(prod(factorial(count(==(x), o)) for x in unique(o))); pt += abs2(A)
            (i <= 2 < j <= 4 < k) && (v[4((i-1)%2)+2((j-1)%2)+(k-1)%2+1] = A)
        end
        w = [v[1], v[8] / r]; p += pt; f += abs2(sum(w)) / 2; amps .+= w .* cis(-angle(v[1])) .* norm(w); flip += sum(abs2, v[2:7]); leak += pt - sum(abs2, v)
    end
    (p = p, fidelity = f / p, amps = amps ./ norm(amps), flip = flip / p, leak = leak / p)
end

# ------------------------------------------------------------------ link tile
"""Guides A0 A1 B0 B1: 50:50 on both qubits, a phase on B1, full crossing of A1 and B0, 50:50 on the pairs (A0 B0) and (A1 B1). Phase pi/2 makes a link; phase 0 merges two nodes into one. Either way a failure reads both
photons in the Y basis, which only leaves known phases on the nodes."""
link_columns() = [([(1, 2), (3, 4)], 0.5), ([(2, 3)], 1.0), ([(1, 2), (3, 4)], 0.5)]
"Rail matrix of the lossless link tile with phase t on B1."
link_matrix(t = π / 2; C = link_columns()) = embed(4, C[3]...) * embed(4, C[2]...) * Diagonal(ComplexF64[1, 1, 1, cis(t)]) * embed(4, C[1]...)
"Probability, mean over the inputs, of the click pairs that the ideal link tile never gives (counted directly: 1 - sum would carry the error of the power monitors)."
function link_odd(F; ideal = link_matrix())
    T(M, i, j) = sum(abs2(permanent(M[[i, j], [a, b]])) for a in 1:2, b in 3:4) / (i == j ? 2 : 1) / 4
    sum(T(F, i, j) for i in 1:4 for j in i:4 if T(ideal, i, j) < 1e-9)
end
"""link_outcomes(F) -> list over click patterns of (p, link, pa, pb, E): F the 4 x 4 rail matrix; E[a, b] the amplitude of the pattern when the two photons are in rails a and b. In the ideal tile E is c exp(i(pa a + pb b)),
times (-1)^(ab) when `link`: these labels are what the control electronics believes; the simulation applies E itself."""
function link_outcomes(F; ideal = link_matrix())
    out = NamedTuple[]
    for i in 1:4, j in i:4
        T(M) = [permanent(M[[i, j], [a, b]]) / (i == j ? sqrt(2) : 1.0) for a in 1:2, b in 3:4]; I0 = T(ideal); p = sum(abs2, I0) / 4; p < 1e-9 && continue
        r = I0 ./ I0[1, 1]; pa, pb = angle(r[2, 1]), angle(r[1, 2]); q = r[2, 2] * cis(-pa - pb); link = real(q) < 0; abs(q - (link ? -1 : 1)) < 1e-9 || error("link tile: pattern ($i, $j) is no Clifford outcome")
        x = F[i, 1:2] * transpose(F[j, 3:4]) ./ (i == j ? sqrt(2) : 1.0); y = F[j, 1:2] * transpose(F[i, 3:4]) ./ (i == j ? sqrt(2) : 1.0)
        push!(out, (p = p, link = link, pa = pa, pb = pb, E = T(F), X = x, Y = y))
    end
    out
end

# ------------------------------------------------------------------ boosted Type-II link tile (Grice 2011: 75 % success)
"""boosted_link_matrix(B = coupler(0.5)) -> 8 x 8 rail unitary of the Grice (2011) boosted Type-II CZ fusion tile.
Modes: 1=A0, 2=A1, 3=B0, 4=B1 (the two node photons), 5=C0, 6=C1, 7=D0, 8=D1 (ancilla Bell pair (|5,7> + |6,8>)/sqrt 2).
Uses only 50:50 couplers (built from `B` so FDTD coupler matrices plug straight in) plus static phases: input prep H on A and Rx(pi/2)=B on B, then 4-mode Hadamard/Butler networks on the 0-bank (1,3,5,7) and 1-bank (2,4,6,8).
By exact 4-photon permanents: 196 click patterns act as exact CZ (total probability 3/4), 22 patterns read both qubits on the equator without destroying entanglement (total probability 1/4)."""
function boosted_link_matrix(B = coupler(0.5))
    # Convert 2x2 directional coupler B = [c i s; i s c] into Hadamard-like H = diag(1,-i) * B * diag(1,-i) (exact H when B = coupler(0.5))
    Sdg = Diagonal(ComplexF64[1, -im]); H2 = Sdg * B * Sdg; H4 = kron(H2, H2)
    P8 = Matrix{ComplexF64}(I, 8, 8); P8[1:2, 1:2] = H2; P8[3:4, 3:4] = B
    M8 = zeros(ComplexF64, 8, 8); M8[[1, 3, 5, 7], [1, 3, 5, 7]] = H4; M8[[2, 4, 6, 8], [2, 4, 6, 8]] = H4
    M8 * P8
end
"""boosted_link_outcomes_exact(F8 = boosted_link_matrix()) -> all 218 individual 4-photon Fock click patterns (p, link, pa, pb, E, X, Y) by exact 4-photon permanents.
Preserves every orthogonal detector click pattern separately (zero coherent averaging of pattern-dependent FDTD errors across distinct clicks) and derives distinguishable click weights directly from F8."""
function boosted_link_outcomes_exact(F8 = boosted_link_matrix(); ideal = boosted_link_matrix())
    out_list = NamedTuple[]
    for i in 1:8, j in i:8, k in j:8, l in k:8
        out = [i, j, k, l]; nf = sqrt(prod(factorial(count(==(x), out)) for x in unique(out)))
        eval4(M) = [(permanent(M[out, [1 + a, 3 + b, 5, 7]]) + permanent(M[out, [1 + a, 3 + b, 6, 8]])) / (sqrt(2) * nf) for a in 0:1, b in 0:1]
        I0 = eval4(ideal); p0 = sum(abs2, I0) / 4; p0 < 1e-12 && continue
        r = I0 ./ I0[1, 1]; pa, pb = angle(r[2, 1]), angle(r[1, 2]); q = r[2, 2] * cis(-pa - pb); lk = real(q) < 0
        abs(q - (lk ? -1 : 1)) < 1e-9 || error("boosted link tile: pattern $out is no Clifford outcome")
        E = eval4(F8) .* (conj(I0[1, 1]) / abs(I0[1, 1]))
        # Exact F8-weighted separable dephasing amplitudes when signal photons are distinguishable (no HOM interference between A and B)
        p_meas = sum(abs2, E) / 4
        sep1 = [cis(pa * a + pb * b) for a in 0:1, b in 0:1] .* sqrt(0.375 * p_meas)
        sep2 = [cis((pa + π) * a + (pb + π) * b) for a in 0:1, b in 0:1] .* sqrt(0.375 * p_meas)
        push!(out_list, (p = p0, link = lk, pa = pa, pb = pb, E = E, X = sep1, Y = sep2, pattern = Tuple(out)))
    end
    out_list
end
"""boosted_link_outcomes(F8 = boosted_link_matrix()) -> 6 equivalence classes of (p, link, pa, pb, E, X, Y) by exact 4-photon permanents.
Grouping the 218 nonzero 4-photon click patterns by their Clifford label (link, pa, pb) gives 4 CZ classes summing to p = 3/4 and 2 separable failure classes summing to p = 1/4, keeping event records compact and fast.
Note: For imperfect FDTD matrices with pattern-dependent errors, use `boosted_link_outcomes_exact(F8)` so orthogonal detector click patterns are never coherently averaged. Requires PNR detection (at least 148 of 218 patterns have >=2 photons on one detector)."""
function boosted_link_outcomes(F8 = boosted_link_matrix(); ideal = boosted_link_matrix())
    raw = boosted_link_outcomes_exact(F8; ideal)
    cls = Dict{Tuple{Bool,Int,Int},Tuple{Float64,Float64,Matrix{ComplexF64},Float64,Float64}}()
    qturn(a) = mod(round(Int, a / (π / 2)), 4)
    for x in raw
        key = (x.link, qturn(x.pa), qturn(x.pb))
        pm = sum(abs2, x.E) / 4
        if haskey(cls, key)
            (pt, pmt, Ec, a0, b0) = cls[key]
            cls[key] = (pt + x.p, pmt + pm, Ec .+ sqrt(x.p) .* x.E, a0, b0)
        else
            cls[key] = (x.p, pm, sqrt(x.p) .* x.E, x.pa, x.pb)
        end
    end
    out = NamedTuple[]
    for key in sort(collect(keys(cls)))
        pt, pmt, Es, pa, pb = cls[key]; lk = key[1]
        E_avg = Es ./ sqrt(pt)
        sep1 = [cis(pa * a + pb * b) for a in 0:1, b in 0:1] .* sqrt(0.375 * pmt)
        sep2 = [cis((pa + π) * a + (pb + π) * b) for a in 0:1, b in 0:1] .* sqrt(0.375 * pmt)
        push!(out, (p = pt, link = lk, pa = pa, pb = pb, E = E_avg, X = sep1, Y = sep2))
    end
    out
end
"Tiles with Grice 75 %-success boosted Type-II fusion (6 grouped Clifford classes; built from FDTD or ideal 50:50 coupler B)."
boosted_tiles(; B = coupler(0.5), F8 = boosted_link_matrix(B), g = (amps = ComplexF64[1, 1] / sqrt(2), flip = 0.0), vis = 1.0) =
    Tiles(boosted_link_outcomes(F8), reader(B), g.amps .* sqrt(2), g.flip, vis)
"Tiles with Grice 75 %-success boosted Type-II fusion keeping all 218 exact individual 4-photon Fock patterns (zero coherent averaging across distinct clicks)."
boosted_tiles_exact(; B = coupler(0.5), F8 = boosted_link_matrix(B), g = (amps = ComplexF64[1, 1] / sqrt(2), flip = 0.0), vis = 1.0) =
    Tiles(boosted_link_outcomes_exact(F8), reader(B), g.amps .* sqrt(2), g.flip, vis)

# ------------------------------------------------------------------ tiles
struct Tiles; links::Vector; read::Any; amps::Vector{ComplexF64}; flip::Float64; vis::Float64; end      # read(theta) -> 2 x 2 amplitudes [detector, rail]
"Read tile from a 50:50 coupler matrix: the phase section is set to theta - pi/2, so that detector s sees (-1)^(s u) exp(i theta u)."
reader(B) = theta -> B * Diagonal(ComplexF64[1, cis(theta - π / 2)])
ideal_tiles(; vis = 1.0) = tiles_from(link_matrix(), coupler(0.5); vis)
"Tiles from measured rail matrices: link tile F (4 x 4), 50:50 coupler B (2 x 2), result g of `ghz_analysis`; vis = two-photon interference visibility of the photons that meet in a link."
tiles_from(F, B; g = (amps = ComplexF64[1, 1] / sqrt(2), flip = 0.0), vis = 1.0) = Tiles(link_outcomes(F), reader(B), g.amps .* sqrt(2), g.flip, vis)
"Phase rounded to the grid 2 pi / M (M = 0: none). A nonzero phase is never rounded to zero but to the smallest step, sign kept."
function grid_round(t, M)
    M == 0 && return t; x = rem2pi(t, RoundNearest); s = 2π / M; k = round(x / s); abs(x) > 1e-12 && k == 0 ? copysign(s, x) : k * s
end

# ------------------------------------------------------------------ compiler
"One-way program on n lanes: steps (:J, lane, 0, a) = H diag(1, exp(i a)) and (:CZ, lane, lane, 0); `tail` = phases left on the lanes at the end."
struct Program; n::Int; steps::Vector{Tuple{Symbol,Int,Int,Float64}}; tail::Vector{Float64}; end
"(a, b, c) with U ~ Z(a) H Z(b) H Z(c), Z(x) = diag(1, exp(i x)); b = 0 for a diagonal U."
function euler(U)
    abs(U[2, 1]) < 1e-12 && return (angle(U[2, 2] / U[1, 1]), 0.0, 0.0)                                           # H Z(b) H = exp(ib/2) [cos, -i sin; -i sin, cos](b/2)
    b = 2atan(abs(U[2, 1]), abs(U[1, 1])); abs(U[1, 1]) < 1e-12 && return (angle(U[2, 1] / U[1, 2]), Float64(π), 0.0)
    a = angle(U[2, 1] / U[1, 1]) + π / 2; c = angle(U[1, 2] / U[1, 1]) + π / 2; (a, b, c)
end
"""compile(n, gates) -> Program; gates = list of (U, (q,)) with a 2 x 2 matrix or (:cz, (q, r)), qubits 1-based. Phases move through controlled signs, so a one-qubit gate costs two steps, one when it is Z H Z, none when it is diagonal.
The program acts on |0..0>; a fresh node is |0> + |1>, so every lane begins with one H to absorb. After `maxcz` controlled signs on one node the lane moves on by two idle steps, so that no node needs more spare photons than that."""
function compile(n, gates; maxcz = 4)
    used = zeros(Int, n)                                                                                              # controlled signs on the present node of each lane
    steps = Tuple{Symbol,Int,Int,Float64}[]; H = ComplexF64[1 1; 1 -1] / sqrt(2); P = [copy(H) for _ in 1:n]; Z(x) = Diagonal(ComplexF64[1, cis(x)])
    function flush!(q)
        U = P[q]; a, b, c = euler(U)
        if abs(rem2pi(b, RoundNearest)) < 1e-12; P[q] = Z(a + c); return; end
        if abs(abs(U[1, 1]) - abs(U[2, 1])) < 1e-12                                                                 # Z(a) H Z(c)
            c = angle(U[1, 2] / U[1, 1]); a = angle(U[2, 1] / U[1, 1]); push!(steps, (:J, q, 0, c)); used[q] = 0; P[q] = Z(a); return
        end
        push!(steps, (:J, q, 0, c), (:J, q, 0, b)); used[q] = 0; P[q] = Z(a)
    end
    for (g, q) in gates
        if g === :cz; for r in q; flush!(r); used[r] == maxcz && (push!(steps, (:J, r, 0, 0.0), (:J, r, 0, 0.0)); used[r] = 0); used[r] += 1; end; push!(steps, (:CZ, q[1], q[2], 0.0)); else; P[q[1]] = g * P[q[1]]; end
    end
    foreach(flush!, 1:n); Program(n, steps, [angle(P[q][2, 2] / P[q][1, 1]) for q in 1:n])
end

"""compile_grid(n, gates, M) -> Program with every phase on the grid 2 pi/M (M a multiple of 4). The gates must be diagonal, H, X or controlled signs. Each phase of the program is rounded by itself, before phases are added and never
across an H, so that a nonzero phase of the program is never lost; the corrections made while it runs are quarter turns, so all settings of the read tiles are on the grid."""
function compile_grid(n, gates, M; maxcz = 4)
    M % 4 == 0 || throw(ArgumentError("M must be a multiple of 4")); steps = Tuple{Symbol,Int,Int,Float64}[]; own = [Int[] for _ in 1:n]; a = zeros(n); used = zeros(Int, n); s2 = 1 / sqrt(2)
    push(q, x) = (push!(steps, (:J, q, 0, x)); push!(own[q], length(steps)))
    function h!(q)                                                                                                  # two H in a row with nothing between cancel
        if a[q] == 0 && !isempty(own[q]) && steps[own[q][end]][1] === :J; k = pop!(own[q]); a[q] = steps[k][4]; steps[k] = (:none, q, 0, 0.0); else; push(q, a[q]); a[q] = 0.0; end
    end
    z!(q, x) = (a[q] = rem2pi(a[q] + grid_round(x, M), RoundNearest); abs(a[q]) < 1e-9 && (a[q] = 0.0))
    foreach(h!, 1:n)
    for (g, q) in gates
        if g === :cz
            for r in q; used[r] = 0; for k in Iterators.reverse(own[r]); steps[k][1] === :J && break; used[r] += 1; end; used[r] == maxcz && (push(r, 0.0); push(r, 0.0)); end
            push!(steps, (:CZ, q[1], q[2], 0.0)); push!(own[q[1]], length(steps)); push!(own[q[2]], length(steps))
        elseif abs(g[1, 2]) + abs(g[2, 1]) < 1e-14; z!(q[1], angle(g[2, 2] / g[1, 1]))
        elseif norm(g - [s2 s2; s2 -s2]) < 1e-12; h!(q[1])
        elseif norm(g - [0 1; 1 0]) < 1e-12; h!(q[1]); z!(q[1], Float64(π)); h!(q[1])
        else; throw(ArgumentError("compile_grid takes diagonal gates, H and X")); end
    end
    Program(n, filter(s -> s[1] !== :none, steps), a)
end

# ------------------------------------------------------------------ state (qubit 1 = lowest bit)
function apply1!(psi::Array, q, U)
    d = 1 << (q - 1); a, b, c, e = eltype(psi).((U[1, 1], U[1, 2], U[2, 1], U[2, 2]))
    N = length(psi) >> 1
    if Threads.nthreads() == 1 || length(psi) < 65536
        for k in 0:(N - 1); i = ((k >> (q - 1)) << q) | (k & (d - 1)); @inbounds x, y = psi[i+1], psi[i+d+1]; @inbounds psi[i+1] = a * x + b * y; @inbounds psi[i+d+1] = c * x + e * y; end
    else
        Threads.@threads for t in 0:Threads.nthreads()-1
            for k in (N*t÷Threads.nthreads()):(N*(t+1)÷Threads.nthreads()-1); i = ((k >> (q - 1)) << q) | (k & (d - 1)); @inbounds x, y = psi[i+1], psi[i+d+1]; @inbounds psi[i+1] = a * x + b * y; @inbounds psi[i+d+1] = c * x + e * y; end
        end
    end
    psi
end
function applyd!(psi::Array, q, r, E)
    e = ntuple(k -> eltype(psi)(E[(k-1)%2+1, (k-1)÷2+1]), 4)
    if Threads.nthreads() == 1 || length(psi) < 65536
        for i in eachindex(psi); @inbounds psi[i] *= e[((i-1)>>(q-1))&1+2*(((i-1)>>(r-1))&1)+1]; end
    else
        Threads.@threads for i in eachindex(psi); @inbounds psi[i] *= e[((i-1)>>(q-1))&1+2*(((i-1)>>(r-1))&1)+1]; end
    end
    psi
end
@static if HAS_KA
KA.@kernel function k1!(psi, q, a, b, c, e)
    k = KA.@index(Global, Linear) - 1; d = 1 << (q - 1); i = ((k >> (q - 1)) << q) | (k & (d - 1)); @inbounds x, y = psi[i+1], psi[i+d+1]; @inbounds psi[i+1] = a * x + b * y; @inbounds psi[i+d+1] = c * x + e * y
end
KA.@kernel function kd!(psi, q, r, e); i = KA.@index(Global, Linear); @inbounds psi[i] *= e[((i-1)>>(q-1))&1+2*(((i-1)>>(r-1))&1)+1]; end
function apply1!(psi, q, U); b = KA.get_backend(psi); k1!(b)(psi, q, eltype(psi).((U[1, 1], U[1, 2], U[2, 1], U[2, 2]))...; ndrange = length(psi) ÷ 2); KA.synchronize(b); psi; end
function applyd!(psi, q, r, E); b = KA.get_backend(psi); kd!(b)(psi, q, r, ntuple(k -> eltype(psi)(E[(k-1)%2+1, (k-1)÷2+1]), 4); ndrange = length(psi)); KA.synchronize(b); psi; end
end
"""run_oneway(prog, tiles; rng, T, backend) -> (psi, x, phi, weight, stats). The physical state is prod Z(phi) X^x times the logical one. stats: links, tries, reads, nodes."""
function run_oneway(pr::Program, t::Tiles; rng = Xoshiro(1), T = ComplexF64, backend = nothing)
    n = pr.n; psi = backend === nothing ? Vector{T}(undef, 1 << n) : KA.allocate(backend, T, 1 << n); fill!(psi, T(2.0^(-n / 2))); x = zeros(Int, n); phi = zeros(n); K = [Matrix{ComplexF64}(I, 2, 2) for _ in 1:n]; tries = reads = 0; cum = cumsum(l.p for l in t.links)
    flush!(q) = (apply1!(psi, q, K[q]); K[q] = Matrix{ComplexF64}(I, 2, 2))
    function link!()                                                                                                # -> list of operators E and the believed phases, up to and including the success
        pa = pb = 0.0; E = ones(ComplexF64, 2, 2)
        while true
            tries += 1; l = t.links[min(searchsortedfirst(cum, rand(rng) * cum[end]), length(cum))]; e = l.E / sqrt(l.p)
            t.vis < 1 && rand(rng) > t.vis && (e = (rand(rng, Bool) ? l.X : l.Y) .* sqrt(2 / l.p))
            t.flip > 0 && rand(rng) < 2t.flip / 3 && (e = rand(rng, Bool) ? e[[2, 1], :] : e[:, [2, 1]])
            E .*= e; pa += l.pa; pb += l.pb; l.link && return E, pa, pb
        end
    end
    node = Diagonal(t.amps)
    J!(q, a) = begin
        E, pa, pb = link!(); th = (-1)^x[q] * a - phi[q] - pa; s = rand(rng, 0:1); m = t.read(th)[s+1, :]; reads += 1
        # new amplitude(v) = sum_u m(u) E(u, v) old(u); factor sqrt 2 makes the ideal step unitary (outcome probability 1/2, new node norm)
        K[q] = node * transpose(E) * Diagonal(m) * K[q]; phi[q] = π * x[q] + pb; x[q] = s
    end
    for (k, q, r, a) in pr.steps
        if k === :J; J!(q, a)
        else
            flush!(q); flush!(r); E, pa, pb = link!(); applyd!(psi, q, r, E); xq, xr = x[q], x[r]; phi[q] += pa + π * xr; phi[r] += pb + π * xq
        end
    end
    foreach(flush!, 1:n); w = sum(abs2, psi); psi .*= real(T)(1 / sqrt(w)); (psi = psi, x = x, phi = phi, weight = Float64(w), stats = (links = count(s -> true, pr.steps), tries = tries, reads = reads + n))
end
"Logical state (known flips and phases removed, final phases of the program applied): what a verifier with full knowledge of the record holds. Readout in the 0/1 basis needs only the flips x. `inplace` overwrites r.psi (memory)."
function logical_vector(r, pr::Program; inplace = false)
    psi = inplace ? r.psi : copy(r.psi); for q in 1:pr.n; Z = ComplexF64[1 0; 0 cis(-r.phi[q])]; X = ComplexF64[0 1; 1 0]; U = (r.x[q] == 1 ? X : one(X)) * Z; apply1!(psi, q, Diagonal(ComplexF64[1, cis(pr.tail[q])]) * U); end; psi
end
"""resources(prog; k, leaf, eta) -> expected cost. Every node is a |0..0> + |1..1> state with one photon to be read and k spare photons per link (k tries; `short` = chance per run that some link uses them all up and the run is
repeated). Such a state of m photons is merged from three-photon states with success 1/2 per merge and each merge spends two photons, retried on fresh parts: expected number of three-photon states c(m) by the best split.
survive: chance that every photon that is read arrives (eta per photon)."""
function resources(pr::Program; k::Int = 10, eta = 0.99)
    deg = Dict{Int,Int}(); cur = collect(1:pr.n); nn = pr.n; for q in cur; deg[q] = 0; end; links = 0
    for (kind, q, r, _) in pr.steps
        links += 1; if kind === :J; nn += 1; deg[cur[q]] += 1; deg[nn] = 1; cur[q] = nn; else; deg[cur[q]] += 1; deg[cur[r]] += 1; end
    end
    mx = 1 + k * maximum(values(deg); init = 0); c = fill(Inf, max(mx, 3)); c[1] = 1; c[2] = 1; c[3] = 1        # a failed merge of X with Y reads one photon of each and leaves both one shorter: here both are thrown away
    for m in 4:mx; c[m] = minimum(2 * (c[a] + c[m+2-a]) for a in 3:m-1); end
    ghz = sum(c[1+k*d] for d in values(deg))
    (nodes = nn, links = links, three_photon_states = ghz, single_photons = 6 * 32 * ghz, photons = nn + 2k * links, short = 1 - (1 - 0.5^k)^links, survive = eta^(nn + 2k * links), max_links_per_node = maximum(values(deg); init = 0))
end
"Resource count with boosted 75 %-success guarded leaves (k leaves of m photons per link end + 2k ancilla Bell-pair photons per link; failure probability per try = 1 - 0.75 * eta^4)."
function resources_boosted(pr::Program; k::Int = 5, m::Int = 3, eta = 0.99)
    nn = pr.n + count(s -> s[1] === :J, pr.steps); links = length(pr.steps); eps = 1 - eta
    g = 0.75 * eta^4; p_link_ok = 1 - (1 - g)^k
    node_ph = nn + 2 * k * m * links; anc_pairs = k * links; tot_ph = node_ph + 2 * anc_pairs
    (nodes = nn, links = links, node_photons = node_ph, ancilla_pairs = anc_pairs, ancilla_photons = 2 * anc_pairs,
     photons = tot_ph, short = 1 - (1 - 0.25^k)^links, survive = eta^nn * (p_link_ok * eta^2 * (1 - eps^(m - 1))^(2k - 2))^links)
end
end # module
