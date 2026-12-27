# Capstone: Shor's algorithm for 15 and 21 on PRAMATRA (compiled small demonstrators, see the header of each QASM file: the multiplications are written for the values the register can reach).
#   julia -t 4 --project=. scripts/105_shor.jl [shots]      -> results/pramatra/shor.txt, shor.json
# Steps: transpile (src/qpuopt.jl), run on the clocked machine with guarded leaves and FDTD tiles, photon loss, photons that are not quite alike and unseen sign errors; exact readout probabilities from an independent
# simulator in this file; continued fractions turn readouts into periods and factors.
include(joinpath(@__DIR__, "99_qpuclock.jl")); include(joinpath(@__DIR__, "..", "src", "qpuopt.jl")); include(joinpath(@__DIR__, "..", "src", "tiletune.jl")); using .TileTune
const EX = joinpath(@__DIR__, "..", "..", "examples", "pramatra"); const PRA = joinpath(@__DIR__, "..", "results", "pramatra"); mkpath(PRA)
"Exact probabilities of the classical registers (all branches of measurements, resets and if)."
function exact(src)
    raw = Any[]; c = qc_parse(src; maxq = 14, ops = raw); n = c.n; v = zeros(ComplexF64, 2^n); v[1] = 1; S = [(zeros(Int, sum(Int[r[2] for r in c.cregs]; init = 0)), v)]
    act(U, q, v) = (w = zeros(ComplexF64, length(v)); m = length(q); for i in 0:length(v)-1; v[i+1] == 0 && continue; a = foldl((x, b) -> 2x + ((i >> b) & 1), q; init = 0); r = i & ~sum(1 << b for b in q); for o in 0:2^m-1; U[o+1, a+1] == 0 && continue; j = r; for (k, b) in enumerate(q); (o >> (m - k)) & 1 == 1 && (j |= 1 << b); end; w[j+1] += U[o+1, a+1] * v[i+1]; end; end; w)
    for o in raw; cond, val = o[end-1], o[end]; T = empty(S)
        for (b, v) in S
            if cond !== nothing && sum(b[cond[1]+k] << (k - 1) for k in 1:cond[2]) != val; push!(T, (b, v)); continue; end
            if o[1] == "gate"; g = c.gates[o[2]]; push!(T, (b, act(qc_matrix(g.name, g.params), g.qubits, v))); continue; end
            for x in 0:1; w = [((i - 1) >> o[2]) & 1 == x ? v[i] : 0.0im for i in eachindex(v)]; sum(abs2, w) < 1e-13 && continue; d = copy(b); o[1] == "measure" ? (d[o[3]+1] = x) : x == 1 && (w = act([0 1; 1 0], [o[2]], w)); push!(T, (d, w)); end
        end; S = T; end
    d = Dict{Vector{Int},Float64}(); for (b, v) in S; d[b] = get(d, b, 0.0) + sum(abs2, v); end; d
end
value(b) = b[1] + 2b[2] + 4b[3]                                                                     # c0 is the last bit of the phase: y = c2 c1 c0 in binary, phase y / 8
"Period from a readout y/8 by continued fractions (denominator < N), checked by a^r = 1 mod N; 0 when it fails."
function period(y, a, N); y == 0 && return 0; x = y // 8; for d in 1:N-1; r = denominator(rationalize(Float64(x); tol = 1 / 16)); r = d * r; r < N && powermod(a, r, N) == 1 && return r; end; 0; end
"Factors from the period r of a; an odd period of a square a = b^2 gives the period 2r of b (as for 4 = 2^2 modulo 21, Martin-Lopez et al. 2012)."
function factors(a, r, N)
    r == 0 && return nothing; if isodd(r); b = findfirst(b -> powermod(b, 2, N) == a && powermod(b, 2r, N) == 1, 2:N-1); b === nothing && return nothing; a = b + 1; r *= 2; end
    x = powermod(a, r ÷ 2, N); f = (gcd(x - 1, N), gcd(x + 1, N)); x == N - 1 || any(==(N), f) || any(==(1), f) ? nothing : f
end
"""Link tile from the run on the finer grid (h = 0.02, lengths fitted on that grid, scripts/103_tiles2.jl tile): the trim phase is solved from its two runs (the matrix is linear in exp(i trim)), as a calibration on the chip would set it."""
function fine_link(; f = 2, h = 0.02)
    t = first(x for x in OCSCAD.json_parse(read(joinpath(PRA, h == 0.016 ? "tile_link_0.016.json" : "tile_link.json"), String))["tiles"] if x["h"] == h && length(x["runs"]) == 8); M(k) = (S = zeros(ComplexF64, 4, 4); for q in t["runs"][4k-3:4k]; S[:, Int(q["guide"])] = q["re"][f] .+ im .* q["im"][f]; end; S)
    TileTune.trim_solve(M(1), M(2), t["runs"][5]["phases"][2][1])
end
function main(N0)
    io = IOBuffer(); say(x) = (println(x); println(io, x); flush(stdout)); J = Any[]; L = fine_link(); B = read_coupler(); g = ghz_analysis(tile_matrix("ghz"); last = B)
    say(@sprintf("link tile on the grid h = 0.02 (lengths fitted there), trim %.3f rad: fidelity %.6f; GHZ and read tiles on h = 0.032 (lengths fitted there)", L.trim, L.fidelity))
    T(v) = tiles_from(L.F, B; g, vis = v)
    TB(v) = boosted_tiles(; B, g, vis = v)
    # Compare: (1) ideal, (2) v1 unboosted guarded leaves (k=9, m=4, 12 merges/end),
    # (3) v2 boosted 75% fusion + linear-optical GHZ-3 leaves (k=5, m=3, 5 merges/end),
    # (4) v2 boosted 75% fusion + deterministic spin-photon emitter resource states (k=5, m=3, 1 merge/end),
    # (5) first unguarded design.
    C15 = [
        ("ideal tiles, no loss", ideal_tiles(), Noise(), guarded(spare = 9, leaf = 4)),
        ("v1 FDTD, loss  1 %, merge 0.0025", T(0.995), Noise(loss = 0.01, storage = 1e-5, merge = 0.0025), guarded(spare = 9, leaf = 4)),
        ("v1 FDTD, loss  3 %, merge 0.0025", T(0.995), Noise(loss = 0.03, storage = 1e-5, merge = 0.0025), guarded(spare = 9, leaf = 4)),
        ("v1 FDTD, loss  5 %, merge 0.0025", T(0.995), Noise(loss = 0.05, storage = 1e-5, merge = 0.0025), guarded(spare = 9, leaf = 4)),
        ("v1 FDTD, loss 10 %, merge 0.0025", T(0.995), Noise(loss = 0.10, storage = 1e-5, merge = 0.0025), guarded(spare = 9, leaf = 4)),
        ("v2 boosted+GHZ3, loss 1 %, m 0.0025", TB(0.995), Noise(loss = 0.01, storage = 1e-5, merge = 0.0025), boosted_guarded(spare = 5, leaf = 3, merges = 5)),
        ("v2 boosted+emit, loss 1 %, m 0.0025", TB(0.995), Noise(loss = 0.01, storage = 1e-5, merge = 0.0025), boosted_guarded(spare = 5, leaf = 3, merges = 1)),
        ("v2 boosted+emit, loss 3 %, m 0.0025", TB(0.995), Noise(loss = 0.03, storage = 1e-5, merge = 0.0025), boosted_guarded(spare = 5, leaf = 3, merges = 1)),
        ("v2 boosted+emit, loss 5 %, m 0.0025", TB(0.995), Noise(loss = 0.05, storage = 1e-5, merge = 0.0025), boosted_guarded(spare = 5, leaf = 3, merges = 1)),
        ("first design, loss  1 %, merge 0.0025", T(0.995), Noise(loss = 0.01, storage = 1e-5, merge = 0.0025), Clock(spare = 10)),
    ]
    C21 = [
        ("ideal tiles, no loss", ideal_tiles(), Noise(), guarded(spare = 9, leaf = 4)),
        ("v1 FDTD, loss  1 %, merge 0.0025", T(0.995), Noise(loss = 0.01, storage = 1e-5, merge = 0.0025), guarded(spare = 9, leaf = 4)),
        ("v1 FDTD, loss  1 %, merge 0.0078", T(0.995), Noise(loss = 0.01, storage = 1e-5, merge = 0.0078), guarded(spare = 9, leaf = 4)),
        ("v1 FDTD, loss  3 %, merge 0.0025", T(0.995), Noise(loss = 0.03, storage = 1e-5, merge = 0.0025), guarded(spare = 9, leaf = 4)),
        ("v2 boosted+GHZ3, loss 1 %, m 0.0025", TB(0.995), Noise(loss = 0.01, storage = 1e-5, merge = 0.0025), boosted_guarded(spare = 5, leaf = 3, merges = 5)),
        ("v2 boosted+GHZ3, loss 1 %, m 0.0003", TB(0.9994), Noise(loss = 0.01, storage = 1e-5, merge = 0.0003), boosted_guarded(spare = 5, leaf = 3, merges = 5)),
        ("v2 boosted+emit, loss 1 %, m 0.0025", TB(0.995), Noise(loss = 0.01, storage = 1e-5, merge = 0.0025), boosted_guarded(spare = 5, leaf = 3, merges = 1)),
        ("v2 boosted+emit, loss 2 %, m 0.0025", TB(0.995), Noise(loss = 0.02, storage = 1e-5, merge = 0.0025), boosted_guarded(spare = 5, leaf = 3, merges = 1)),
        ("v2 boosted+emit, loss 3 %, m 0.0025", TB(0.995), Noise(loss = 0.03, storage = 1e-5, merge = 0.0025), boosted_guarded(spare = 5, leaf = 3, merges = 1)),
        ("v2 boosted+emit, loss 2 %, m 0.0003", TB(0.9994), Noise(loss = 0.02, storage = 1e-5, merge = 0.0003), boosted_guarded(spare = 5, leaf = 3, merges = 1)),
        ("first design, loss  1 %, merge 0.0025", T(0.995), Noise(loss = 0.01, storage = 1e-5, merge = 0.0025), Clock(spare = 10)),
    ]
    for (file, N, a) in (("shor15.qasm", 15, 7), ("shor21.qasm", 21, 4))
        src = read(joinpath(EX, file), String); o = qasm_optimize(src); P = exact(src); Po = exact(o.qasm); gap = maximum(abs(get(P, k, 0.0) - get(Po, k, 0.0)) for k in union(keys(P), keys(Po)))
        say("== $file: N = $N, a = $a; two-qubit gates $(o.info.two_qubit_before) -> $(o.info.two_qubit_after) after transpiling, largest change of a readout probability $(round(gap; sigdigits = 2))")
        pl = qasm_plan(o.qasm); pl0 = qasm_plan(src); s0 = run_clocked(pl0; seed = 1).stats; s1 = run_clocked(pl; seed = 1).stats; say("   links $(s0.links) -> $(s1.links), clock cycles $(s0.cycles) -> $(s1.cycles)")
        for (name, t, z, c) in (file == "shor15.qasm" ? C15 : C21)
            h = Dict{Int,Int}(); good = 0; ph = 0; ph_tot = 0; ph_anc = 0
            for s in 1:N0; r = run_clocked(pl, t; clock = c, noise = z, seed = s, cut = CUT, M = 65536); r.stats.ok || continue; good += 1; y = value(r.cbits); h[y] = get(h, y, 0) + 1; ph = r.stats.photons; ph_anc = r.stats.ancilla_photons; ph_tot = r.stats.total_photons; end
            ex = Dict(value(k) => v for (k, v) in P); tv = good == 0 ? 1.0 : sum(abs(get(h, y, 0) / good - get(ex, y, 0.0)) for y in 0:7) / 2
            rs = Dict{Int,Int}(); for (y, k) in h; r = period(y, a, N); rs[r] = get(rs, r, 0) + k; end; best = good == 0 ? 0 : argmax(r -> r == 0 ? -1 : rs[r], collect(keys(rs))); f = factors(a, best, N)
            say(@sprintf("   %-38s: %4d of %d runs kept (%.1f %%), %d node (+%d anc = %d tot) ph; TVD %.3f; r=%d (%.0f%%) -> %s", name, good, N0, 100good / N0, ph, ph_anc, ph_tot, tv, best, good == 0 ? 0 : 100get(rs, best, 0) / good, good < 30 ? "too few runs to say" : f === nothing ? "no factors" : "$N = $(f[1]) x $(f[2])"))
            say("      readout y (phase y/8): " * join(["$y: $(get(h, y, 0)) ($(round(get(ex, y, 0.0) * good; digits = 1)))" for y in 0:7], ", ") * "   (expected counts in brackets)")
            push!(J, OCSCAD.obj("file" => file, "case" => strip(name), "kept" => good, "runs" => N0, "photons" => ph, "ancilla_photons" => ph_anc, "total_photons" => ph_tot, "tv" => tv, "period" => best, "factors" => (good >= 30 && f !== nothing ? "$(f[1])x$(f[2])" : ""), "counts" => [get(h, y, 0) for y in 0:7], "exact" => [get(ex, y, 0.0) for y in 0:7]))
        end
    end
    say("Shor for 15 with a = 7 is a weak test (uniform over 0,2,4,6); Shor for 21 (a = 4, uneven readout peaking at 0,3,5) is the real test: linear-optical GHZ-3 leaves (merges=5/link) still require visibility >0.9994 (m<=3e-4) to recover 21=3x7 cleanly, whereas deterministic spin-photon emitter resource states (merges=1/link) + Grice 75% PNR boosted fusion recover r = 3 -> 21 = 3 x 7 even at V = 0.995 (at the cost of 2k ancilla Bell-pair photons per boosted link).")
    say("This is a compiled demonstrator: the circuits use what is known about the answer (Smolin, Smith and Vargo 2013), so they show that the machine runs such programs, not that it factors."); write(joinpath(PRA, "shor.txt"), String(take!(io))); write(joinpath(PRA, "shor.json"), OCSCAD.json_string(J))
end
abspath(PROGRAM_FILE) == (@__FILE__) && main(something(tryparse(Int, ARGS99[1]), 1000))
