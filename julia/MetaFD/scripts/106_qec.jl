# Error correction: v1 guarded leaves (50% fusion, k=10, m=4, 13 merges/link) vs v2 boosted 75% PNR fusion:
#   (a) linear-optical GHZ-3 guarded leaves (k=5, m=3, 5 merges/link; offline heralding does NOT erase HOM sign errors!)
#   (b) deterministic spin-photon / quantum-emitter resource states (k=5, m=3, 1 live merge/link).
# Surface codes d = 3, 5, 7 under photon loss (with exact (1-eps)^2 final-photon loss) and unseen sign errors, bitvector BP+OSD-2, 95 % Wilson intervals.
#   julia -t 4 --project=. scripts/106_qec.jl [blocks]      -> results/pramatra/qec.txt, qec.json
using Printf, Random
include(joinpath(@__DIR__, "..", "src", "pgocs.jl")); include(joinpath(@__DIR__, "..", "src", "ocs_cad.jl")); include(joinpath(@__DIR__, "..", "src", "qpuqec.jl")); using .QPUQEC
const PRA = joinpath(@__DIR__, "..", "results", "pramatra"); mkpath(PRA)
wilson(k, n; z = 1.96) = (p = k / n; c = (p + z^2 / 2n) / (1 + z^2 / n); h = z * sqrt(p * (1 - p) / n + z^2 / 4n^2) / (1 + z^2 / n); (max(c - h, 0.0), c + h))
function main(N)
    io = IOBuffer(); say(x) = (println(x); println(io, x); flush(stdout)); S = [surface(d) for d in (3, 5, 7)]; J = Any[]
    suites = [
        ("v1 photon loss (50% fusion, k=10, m=4), no sign errors", [(e, 0.0) for e in (0.01, 0.02, 0.025, 0.03, 0.035, 0.04)], (k = 10, m = 4, p_succ = 0.5, fusion_photons = 2, merges_per_link = 13, osd = 2)),
        ("v1 sign errors per merge (13 merges/link), 1 % loss", [(0.01, g) for g in (5e-5, 1e-4, 2e-4, 3e-4, 5e-4, 1e-3)], (k = 10, m = 4, p_succ = 0.5, fusion_photons = 2, merges_per_link = 13, osd = 2)),
        ("v2 boosted photon loss (75% PNR fusion, k=5, m=3), no sign errors", [(e, 0.0) for e in (0.01, 0.02, 0.025, 0.03, 0.035, 0.04)], (k = 5, m = 3, p_succ = 0.75, fusion_photons = 4, merges_per_link = 5, osd = 2)),
        ("v2 boosted+GHZ3 sign errors (linear-optical, 5 merges/link), 1 % loss", [(0.01, g) for g in (2e-4, 5e-4, 1e-3, 1.5e-3, 2.5e-3)], (k = 5, m = 3, p_succ = 0.75, fusion_photons = 4, merges_per_link = 5, osd = 2)),
        ("v2 boosted+emitter sign errors (deterministic source, 1 merge/link), 1 % loss", [(0.01, g) for g in (5e-4, 1e-3, 2e-3, 2.5e-3, 3.5e-3, 5e-3, 7.8e-3)], (k = 5, m = 3, p_succ = 0.75, fusion_photons = 4, merges_per_link = 1, osd = 2)),
    ]
    for (title, pts, kw) in suites
        say("== $title: failure of a block of d rounds (95 % interval), d = 3 | 5 | 7")
        for (e, g) in pts
            r = [(f = logical_failure_noisy(c, e, g; N, kw...); (f, wilson(round(Int, f * N), N))) for c in S]; lo = [x[2][1] for x in r]; hi = [x[2][2] for x in r]
            order = hi[2] < lo[1] && hi[3] < lo[2] ? "larger d better" : lo[2] > hi[1] && lo[3] > hi[2] ? "larger d worse" : "not resolved"
            say(@sprintf("   loss %.3f merge %.1e: ", e, g) * join([@sprintf("%.4f [%.4f, %.4f]", x[1], x[2]...) for x in r], " | ") * "  " * order)
            push!(J, OCSCAD.obj("suite" => title, "loss" => e, "merge" => g, "fail" => [x[1] for x in r], "lo" => lo, "hi" => hi, "order" => order))
        end
    end
    say("Model: independent erasures (with exact (1-eps)^2 final-photon survival) and sign errors per node, bitvector BP+OSD-2. Linear-optical GHZ-3 guarded leaves (5 merges/link) require merge error ~1e-3 (V ~ 0.998); deterministic spin-photon/quantum-emitter resource states (1 live fusion/link) + Grice 75% PNR boosted fusion push the sign-error threshold above V = 0.995 (merge = 2.5e-3).")
    write(joinpath(PRA, "qec.txt"), String(take!(io))); write(joinpath(PRA, "qec.json"), OCSCAD.json_string(J))
end
main(isempty(ARGS) ? 4000 : parse(Int, ARGS[1]))
