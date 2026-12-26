# QPUProof: is the light that the field solvers describe entangled? Add-on: include qpu22.jl and oneway.jl first;  using .QPUProof
#
# Why a classical field solver can answer this. The pump is a strong classical wave, and Maxwell's equations are linear in everything else. The quantum field operators obey the same linear equations as the
# classical amplitudes, so the matrices that FDTD gives are the matrices of the Heisenberg picture:
#   nonlinear guide:  a_s(out) = U a_s + V a_i^+      (|U|^2 from the seeded signal, |V|^2 from the idler; |U|^2 - |V|^2 = 1 is the commutator and a check on the solver)
#   linear chip:      a_j(out) = sum_k S[j, k] a_k    (S from the FDTD run of the tile)
# What is quantum enters only through the input: vacuum for the source, single photons for the chip. FDTD itself does not "show" entanglement, and no field simulation can; the tests below apply to the state that follows.
#   source   Peres-Horodecki/Simon test of the two-mode Gaussian state: smallest symplectic eigenvalue of the partly transposed covariance below 1 (vacuum = 1). Necessary and sufficient.
#   Bell     the three-photon state that the GHZ tile announces, one photon read, the other two against the CHSH bound 2
#   GHZ      Mermin's inequality: at most 2 without entanglement of any kind, at most 2 sqrt 2 with entanglement of only two of the three; 4 is the quantum limit
# All settings lie on the equator, so they are settings of the read tile. Photons may differ from each other: G[a, b] = overlap of the internal states.
module QPUProof
using LinearAlgebra
import ..QPU22: permanent, perms
import ..OneWay: OneWay, coupler, GIN, GPAIR
export symplectic_ppt, log_negativity, source_state, ClickModel, click_probability, ghz_clicks, mermin, chsh, schmidt_purity, sigma_runs, concurrence, pt_negativity

# ---------------------------------------------------------------- Gaussian state of a pair source
"Covariance matrix (x_s, p_s, x_i, p_i; vacuum = identity) of the light made from vacuum with |V|^2 = nbar, each arm keeping the share eta of its light; dark noise adds `noise` photons per arm."
function source_state(nbar; eta = 1.0, noise = 0.0)
    c = eta * (2nbar) + 1 + 2noise; s = 2eta * sqrt(nbar * (1 + nbar)); [c 0 s 0; 0 c 0 -s; s 0 c 0; 0 -s 0 c]
end
"Smallest symplectic eigenvalue after partial transposition (p_i -> -p_i). Below 1: entangled; at or above 1: separable (two modes, Gaussian)."
function symplectic_ppt(C)
    F = Diagonal([1, 1, 1, -1]); O = [0 1 0 0; -1 0 0 0; 0 0 0 1; 0 0 -1 0]; minimum(abs.(eigvals(im * O * (F * C * F))))
end
log_negativity(C) = max(0.0, -log2(symplectic_ppt(C)))
"Purity of one photon of a pair with the joint amplitude J[signal, idler]: sum of the fourth powers of the Schmidt coefficients. It is also the two-photon visibility between two equal sources of this kind."
schmidt_purity(J) = (s = svdvals(J); p = abs2.(s) ./ sum(abs2, s); sum(abs2, p))

# ---------------------------------------------------------------- photons that are not perfectly alike
const PERMS6 = perms(6)
"""click_probability(S, out, G): probability that photons entering guides `in` are counted in the guides `out` (list with repetitions), S the complex amplitudes [out, in], G the overlaps of the photons' internal states.
P = sum over permutations r of prod_j G[j, r(j)] perm(A .* conj(A[:, r])) / prod(counts!)."""
function click_probability(S, in, out, G)
    A = S[out, in]; n = length(in); P = 0.0im; R = n == 6 ? PERMS6 : perms(n)
    for r in R
        g = prod(G[j, r[j]] for j in 1:n); abs(g) < 1e-15 && continue; P += g * permanent(A .* conj.(A[:, r]))
    end
    real(P) / prod(factorial(count(==(x), out)) for x in unique(out))
end
alike(n, v) = [i == j ? 1.0 : sqrt(v) for i in 1:n, j in 1:n]          # v = visibility of two photons from different sources

"""ghz_clicks(S, theta; last, reads, vis) -> P[herald, s1, s2, s3] for the settings theta of the three read tiles: S = 12 x 12 rails of the GHZ tile, last = its outer coupler, reads(theta) = 2 x 2 read tile [detector, rail].
Herald patterns 1..8. Only events with exactly one click per announcing pair and one photon in each kept qubit count; `other` = probability that the herald is right but the photons are not one per qubit."""
function ghz_clicks(S, theta; last = coupler(0.5), reads = OneWay.reader(coupler(0.5)), vis = 1.0)
    T = ComplexF64.(S); L = Matrix{ComplexF64}(I, 12, 12); L[[12, 1], [12, 1]] = last; T = L * T; K = ((2, 3), (6, 7), (10, 11))
    for q in 1:3; r = collect(K[q]); T[r, :] = reads(theta[q]) * T[r, :]; end
    in = collect(GIN); G = alike(6, vis); P = zeros(8, 2, 2, 2); hs = vec([[GPAIR[k][c[k]] for k in 1:3] for c in Iterators.product(1:2, 1:2, 1:2)])
    Threads.@threads for k in 1:64; h, s = fldmd1(k, 8); P[h, ((s-1)>>2)+1, ((s-1)>>1&1)+1, ((s-1)&1)+1] = click_probability(T, in, vcat(hs[h], [K[q][(((s-1)>>(3-q))&1)+1] for q in 1:3]), G); end
    P
end
"Correlation <s1 s2 s3> of a click table, conditioned on herald h."
corr(P, h) = sum((-1)^(a + b + c) * P[h, a+1, b+1, c+1] for a in 0:1, b in 0:1, c in 0:1) / sum(P[h, :, :, :])
"Phase of |111> against |000> for each herald pattern of the lossless tile (the controller knows it)."
function herald_phase()
    S = Matrix{ComplexF64}(I, 12, 12); L = copy(S); L[[12, 1], [12, 1]] = coupler(0.5); S = L * OneWay.ghz_matrix(); G = collect(GIN)
    [(h = [GPAIR[k][c[k]] for k in 1:3]; angle(permanent(S[vcat(h, [3, 7, 11]), G]) / permanent(S[vcat(h, [2, 6, 10]), G]))) for c in vec(collect(Iterators.product(1:2, 1:2, 1:2)))]
end
"""mermin(S; kw...) -> (M, per herald, settings): E(XXX) - E(XYY) - E(YXY) - E(YYX) of the announced state, mean over the herald patterns weighted by their probability. The known phase of the pattern is taken into the first setting."""
function mermin(S; kw...)
    ph = herald_phase(); sets = [(0.0, 0.0, 0.0, 1), (0.0, π / 2, π / 2, -1), (π / 2, 0.0, π / 2, -1), (π / 2, π / 2, 0.0, -1)]; M = zeros(8); w = zeros(8); groups = unique(round.(mod.(ph, 2π) .% 2π; digits = 9))
    for g in groups, (a, b, c, s) in sets
        P = ghz_clicks(S, (a - g, b, c); kw...); for h in 1:8; round(mod(ph[h], 2π); digits = 9) == g || continue; M[h] += s * corr(P, h); w[h] += sum(P[h, :, :, :]) / 4; end
    end
    (M = sum(M .* w) / sum(w), each = M, p = sum(w))
end
"""chsh(S; kw...) -> CHSH value of photons 2 and 3 after photon 1 was read at phase 0 (its click only turns the sign of the known phase); settings 0, pi/2 against +-pi/4. Bound 2 without entanglement, 2 sqrt 2 in quantum mechanics."""
function chsh(S; kw...)
    ph = herald_phase(); v = 0.0; w = 0.0; groups = unique(round.(mod.(ph, 2π); digits = 9))
    for g in groups
        T = [(ghz_clicks(S, (-g, a, b); kw...), s) for (a, b, s) in ((0.0, π / 4, 1), (0.0, -π / 4, 1), (π / 2, π / 4, -1), (π / 2, -π / 4, 1))]
        for h in 1:8, s1 in 0:1
            round(mod(ph[h], 2π); digits = 9) == g || continue; x = 0.0; p = 0.0
            for (P, s) in T; Q = P[h, s1+1, :, :]; x += s * (-1)^s1 * (Q[1, 1] + Q[2, 2] - Q[1, 2] - Q[2, 1]) / sum(Q); p += sum(Q) / 4; end
            v += p * x; w += p
        end
    end
    v / w
end
"Clicks per setting after which a mean of +-1 products beats the bound by k standard deviations: value = sum of m correlations, bound = largest value without entanglement."
sigma_runs(value, bound, m; k = 5) = (e = value / m; ceil(Int, m * (1 - e^2) * k^2 / (value - bound)^2))

# ---------------------------------------------------------------- two qubits
"Sum of the negative eigenvalues of the partial transpose of a two-qubit density matrix, as a positive number."
function pt_negativity(r); R = reshape(r, 2, 2, 2, 2); T = reshape(permutedims(R, (3, 2, 1, 4)), 4, 4); -sum(x -> min(x, 0.0), eigvals(Hermitian(T / tr(r)))); end
function concurrence(r); r = r / tr(r); Y = kron([0 -im; im 0], [0 -im; im 0]); l = sort(sqrt.(max.(real.(eigvals(r * Y * conj(r) * Y)), 0)); rev = true); max(0.0, l[1] - l[2] - l[3] - l[4]); end
fldmd1(k, n) = (fld1(k, n), mod1(k, n))
end
