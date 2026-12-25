# Error-correcting codes for the one-way photonic processor under photon loss (src/qpuqec.jl): surface codes, bicycle codes, codes of the projective plane, and lifted Fano planes.
#   julia -t auto --project=. scripts/100_qpuqec.jl        -> results/qpuqec/summary.txt, loss.csv (about a minute)
# Loss is the only error in this model and the decoder is the best possible: the numbers are upper limits on what the machine could do.
include(joinpath(@__DIR__, "..", "src", "qpuqec.jl")); using .QPUQEC, Printf
const RES100 = mkpath(joinpath(@__DIR__, "..", "results", "qpuqec")); const EPS = [0.002, 0.003, 0.004, 0.005, 0.006, 0.008, 0.01]; const T = 8; const NS = 1000
io = open(joinpath(RES100, "summary.txt"), "w"); say(x...) = (println(x...); println(io, x...); flush(io)); csv = open(joinpath(RES100, "loss.csv"), "w"); println(csv, "code,n,k,d,photons_per_logical_round,", join(EPS, ","))
C = [surface(5), surface(9), surface(13), bicycle(6, 6, 6), bicycle(12, 6, 12), projective_even(2), projective(4), projective(8), hypergraph(2), (fano_search(N; count = 60) for N in (21, 28, 42, 49))...]
say("Chance that a block of $T rounds of checks loses a logical operator of one kind (upper line: loss per photon), $NS samples; 7 spare photons per link. d of the lifted Fano planes is an upper bound found by search.")
say(rpad("code", 28), lpad("[[n,k,d]]", 15), "  photons*  ", join(lpad.(EPS, 7)))
for c in C
    k = k_logical(c); r = [logical_failure(c, e; T, N = NS, spare = 7)[1] for e in EPS]; ph = round(Int, photons_per_round(c; spare = 7) / k)
    say(rpad(c.name, 28), lpad("[[$(length(c)),$k,$(startswith(c.name, "Fano") ? "<=" : "")$(c.d)]]", 15), lpad(ph, 9), "   ", join(lpad.(r, 7))); println(csv, join((replace(c.name, "," => ""), length(c), k, c.d, ph, r...), ","))
end
say("* photons read per logical qubit and round of checks, both kinds of checks, spare photons included")
say("Best number of spare photons per link for a data node of a code with 3 checks per qubit (5 links):"); for e in (0.0001, 0.001, 0.003, 0.01); k = argmin(s -> erased_node(e, 5; spare = s), 1:20); say(@sprintf("  loss %.4f: %2d spare, %3d photons, node erased with probability %.4f", e, k, 1 + 5k, erased_node(e, 5; spare = k))); end
for q in (2, 4, 8, 16); c = projective(q); say(@sprintf("PG(2,%d): [[%d,%d,%d]], checks of %d qubits; the qubit common to all checks needs a node with %d links", q, length(c), k_logical(c), c.d, q + 2, 2 + q^2 + q + 1)); end
close(io); close(csv)
