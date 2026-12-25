# QPU22: four photonic qubits in a 2 x 2 array on one planar chip. Compiler, exact photon statistics (permanents), and the 2D FDTD model of the whole chip.
# Add-on file: include fdtd2d_te.jl and pic2d.jl, then this file;  using .QPU22
#
#     A - B        A qubit is one photon in two guides (rails 0 and 1). Links A-B, B-D, D-C; the fourth side of the square follows from local gates (see `graph_box`).
#         |
#     C - D        Rails in the order  vA A0 A1 | B1 B0 | D0 D1 | C1 C0 vC : every coupler joins neighbours, no crossings.
#
# Columns:  BS  theta  BS  phi  LINK  phi'  BS  theta'  BS.   BS: 50:50 couplers inside each qubit. LINK: five equal couplers (1/3 stays, 2/3 crosses) on (vA A0) (A1 B1) (B0 D0) (D1 C1) (C0 vC).
# Why one column is enough: two photons that meet in a link coupler keep one photon per qubit with amplitude 1/3 - 2/3 = -1/3, any other input with +1/3: a controlled sign, provided that the rails that do not
# meet are attenuated by 1/sqrt(3) as well. B and D have two links; both their rails pass exactly one coupler, so only A0 and C0 need an attenuator, a coupler to the empty rails vA, vC. The gate works when
# one photon is found in every qubit: probability 1/3 per photon, 1/81 for four. This is the known coincidence-basis gate (Ralph et al. 2002, Hofmann and Takeuchi 2002); no claim of novelty.
# The links form no closed loop, so no error of one link can be hidden by another; for the same reason the square cannot be closed by a fourth coupler of this kind.
module QPU22
using LinearAlgebra, Random
export RAILS, QUBITS, coupler_column, chip_matrix, permanent, logical_matrix, logical_state, density, gate_fidelity, compile_state, compile_gate, compile_measurement, GATES, link_target, graph_state, graph_box, fourfold, pair_counts

const QUBITS = ("A", "B", "D", "C")                                  # order along the chip
const RAILS = ((2, 3), (5, 4), (6, 7), (9, 8))                      # (rail of |0>, rail of |1>)
const LINKS = ((1, 2), (3, 4), (5, 6), (7, 8), (9, 10))
const NR = 10
# ------------------------------------------------------------------ circuit
"Lossless coupler column on the given pairs; k = power that crosses."
function coupler_column(pairs, k)
    M = Matrix{ComplexF64}(I, NR, NR); c, s = sqrt(1 - k), im * sqrt(k)
    for (a, b) in pairs; M[a, a] = M[b, b] = c; M[a, b] = M[b, a] = s; end
    M
end
phases(p) = (d = ones(ComplexF64, NR); for q in 1:4; d[RAILS[q][2]] = cis(p[q]); end; Diagonal(d))
"Rail matrix of the chip for the settings ph[section, qubit] (rad on rail 1; sections theta, phi, phi', theta'); kb, kl: power that crosses in the BS and LINK couplers."
function chip_matrix(ph; kb = 0.5, kl = 2 / 3)
    B = coupler_column(RAILS, kb); B * phases(ph[4, :]) * B * phases(ph[3, :]) * coupler_column(LINKS, kl) * phases(ph[2, :]) * B * phases(ph[1, :]) * B
end

# ------------------------------------------------------------------ photons
"Permanent by Glynn's formula."
function permanent(A::AbstractMatrix)
    n = size(A, 1); n == 0 && return one(eltype(A)); s = zero(eltype(A)); d = ones(Int, n)
    for m in 0:(1<<(n-1))-1
        sg = 1; for i in 2:n; d[i] = (m >> (i - 2)) & 1 == 1 ? -1 : 1; sg *= d[i]; end
        p = one(eltype(A)); for j in 1:n; c = zero(eltype(A)); for i in 1:n; c += d[i] * A[i, j]; end; p *= c; end; s += sg * p
    end
    s / 2^(n - 1)
end
rails(m, qs) = [RAILS[q][((m>>(length(qs)-i))&1)+1] for (i, q) in enumerate(qs)]       # basis state m of the qubits qs, first qubit = most significant bit
"Matrix between the logical states of the qubits `qs` (one photon each, no photon elsewhere) when exactly one photon is found in each: amplitudes are permanents of S."
logical_matrix(S, qs = 1:4) = [permanent(S[rails(i, qs), rails(j, qs)]) for i in 0:2^length(qs)-1, j in 0:2^length(qs)-1]
"Column j (0-based) of it."
logical_state(S, j = 0, qs = 1:4) = [permanent(S[rails(i, qs), rails(j, qs)]) for i in 0:2^length(qs)-1]
function perms(n); n == 1 && return [[1]]; [insert!(copy(p), k, n) for p in perms(n - 1) for k in 1:n]; end
const P4 = perms(4)
"""density(S, G; j) -> unnormalised 16 x 16 density matrix of the four qubits for photons that are not perfectly alike: G[a, b] = overlap of the internal states of photons a and b (ones = identical, I = classical particles).
Its trace is the probability of one photon per qubit."""
function density(S, G; j = 0)
    c = rails(j, 1:4); A = zeros(ComplexF64, 16, 24)
    for m in 0:15, (k, p) in enumerate(P4); r = rails(m, 1:4); A[m+1, k] = prod(S[r[i], c[p[i]]] for i in 1:4); end
    g = [prod(G[q[i], p[i]] for i in 1:4) for p in P4, q in P4]; A * g * A'
end
"Overlap |Tr(U' M)|^2/(Tr(M'M) d) between a post-selected operation M and the gate U: 1 for M proportional to U."
gate_fidelity(M, U) = abs2(tr(U' * M)) / (real(tr(M' * M)) * size(U, 1))

"""fourfold(S, n) -> 16 probabilities that every qubit clicks in exactly one of its rails (detectors that do not count photons), by the bits found, for n[q] photons in rail 0 of qubit q; identical photons, none lost."""
function fourfold(S, n)
    in_ = reduce(vcat, [fill(RAILS[q][1], n[q]) for q in 1:4]; init = Int[]); N = length(in_); P = zeros(16); N < 4 && return P; f = prod(factorial, n)
    function rec(r, left, occ)
        if r == NR
            occ[NR] = left; all(q -> (occ[RAILS[q][1]] > 0) != (occ[RAILS[q][2]] > 0), 1:4) || return
            out = reduce(vcat, [fill(x, occ[x]) for x in 1:NR]); m = sum((occ[RAILS[q][2]] > 0) << (4 - q) for q in 1:4)
            P[m+1] += abs2(permanent(S[out, in_])) / (f * prod(factorial, occ)); return
        end
        for k in 0:left; occ[r] = k; rec(r + 1, left - k, occ); end
    end
    rec(1, N, zeros(Int, NR)); P
end
"""pair_counts(S, mu, eta) -> 16 click probabilities per pulse for two pair sources, one feeding A and B, the other D and C, each making n pairs with probability (1-mu) mu^n; every photon survives with probability eta.
Up to three pairs in all (the next order is mu smaller). Equal loss on all rails may be moved to the front of the chip, which thins the photon numbers."""
function pair_counts(S, mu, eta; pairs = 3)
    P = zeros(16); C = Dict{NTuple{4,Int},Vector{Float64}}(); bin(m, n) = binomial(n, m) * eta^m * (1 - eta)^(n - m)
    for k in 0:pairs, l in 0:pairs-k, a in 0:k, b in 0:k, c in 0:l, d in 0:l
        a + b + c + d < 4 && continue
        P .+= ((1 - mu)^2 * mu^(k + l) * bin(a, k) * bin(b, k) * bin(c, l) * bin(d, l)) .* get!(() -> fourfold(S, (a, b, c, d)), C, (a, b, c, d))
    end
    P
end

# ------------------------------------------------------------------ compiler
const GATES = Dict{String,Matrix{ComplexF64}}("I" => [1 0; 0 1], "X" => [0 1; 1 0], "Y" => [0 -im; im 0], "Z" => [1 0; 0 -1], "H" => [1 1; 1 -1] / sqrt(2), "S" => [1 0; 0 im], "T" => [1 0; 0 cis(π / 4)])
const BS = ComplexF64[1 im; im 1] / sqrt(2); ps(x) = Diagonal([1, cis(x)])
"What the link column does to a logical state, times 1/9: signs on A1 B1, B0 D0, D1 C1."
link_target() = Diagonal([(b = [(m >> (4 - q)) & 1 for q in 1:4]; (-1)^(b[1] * b[2] + (1 - b[2]) * (1 - b[3]) + b[3] * b[4])) for m in 0:15])
"(theta, phi) that turn |0> into the state v up to a phase: P(phi) BS P(theta) BS |0>."
function compile_state(v)
    v = v / norm(v); th = 2acos(clamp(abs(v[2]), 0, 1)); w = BS * ps(th) * BS * [1, 0]                  # |amplitude of rail 1| = |cos(theta/2)|
    (mod2pi(th), abs(v[1]) < 1e-9 || abs(v[2]) < 1e-9 ? 0.0 : mod2pi(angle(v[2] / v[1]) - angle(w[2] / w[1])))
end
"(phi', theta') that send the states u0 and u1 (orthogonal) to rails 0 and 1: a measurement in that basis."
function compile_measurement(u0)
    u0 = u0 / norm(u0); (th, ph) = compile_state(conj.(u0)); (ph, th)                                    # transpose of the preparation
end
"(theta, phi, phi', theta') of one qubit whose product is U up to a phase, by Newton steps from random starts."
function compile_gate(U; tol = 1e-10)
    W(x) = BS * ps(x[3]) * BS * ps(x[2]) * BS * ps(x[1]) * BS; cost(x) = 1 - abs2(tr(U' * W(x))) / 4; rng = Xoshiro(7)
    for _ in 1:200
        x = 2π * rand(rng, 3); s = 0.5
        while s > 1e-9; moved = false
            for i in 1:3, d in (s, -s); y = copy(x); y[i] += d; cost(y) < cost(x) && (x = y; moved = true); end
            moved || (s /= 2)
        end
        cost(x) < tol && return (mod2pi(x[1]), mod2pi(x[2]), 0.0, mod2pi(x[3]))
    end
    error("compile_gate: no solution")
end

# ------------------------------------------------------------------ graph states
"Graph state of the edges (pairs of qubit numbers) on n qubits."
graph_state(E, n = 4) = [(-1)^sum(((m >> (n - a)) & 1) * ((m >> (n - b)) & 1) for (a, b) in E; init = 0) / sqrt(2^n) for m in 0:2^n-1] .+ 0im
kron4(us) = reduce(kron, us)
"""graph_box() -> (edges, V): the square graph state from the state that the link column makes of four |+> photons (an open chain, up to signs) by one gate V[q] per qubit; found by search over the 24 Clifford gates.
The square A-B-D-C as drawn is tried first. Chain and square are one class only when two qubits trade places, so the neighbours in the square that is found need not be neighbours on the chip."""
function graph_box()
    c = reshape(diag(link_target()) ./ 4, 4, 4); H, S = GATES["H"], GATES["S"]; C = [Matrix{ComplexF64}(I, 2, 2)]     # c[qubits 3 4, qubits 1 2]
    i = 1; while i <= length(C); for g in (H, S); u = g * C[i]; any(c -> abs(tr(c' * u)) > 2 - 1e-9, C) || push!(C, u); end; i += 1; end
    K = [kron(u, v) for u in C for v in C]
    for E in ([(1, 2), (2, 3), (3, 4), (4, 1)], [(1, 2), (2, 4), (4, 3), (3, 1)], [(1, 3), (3, 2), (2, 4), (4, 1)])
        b = reshape(graph_state(E), 4, 4)
        for (n, k) in enumerate(K); R = c * transpose(k); for (m, l) in enumerate(K); abs(dot(b, l * R)) > 1 - 1e-9 &&
            return E, [C[(n-1)÷24+1], C[(n-1)%24+1], C[(m-1)÷24+1], C[(m-1)%24+1]]; end; end
    end
    error("graph_box: not found")
end
end # module
