# Error correction with guarded leaves: surface codes d = 3, 5, 7 under photon loss and unseen sign errors, BP+OSD decoder, 10^4 blocks per point with 95 % Wilson intervals.
#   julia -t 8 --project=. scripts/106_qec.jl [blocks]      -> results/pramatra/qec.txt, qec.json   (about 5 min)
# A threshold is claimed only where the intervals of d = 3, 5, 7 are in the right order and do not overlap.
using Printf, Random
include(joinpath(@__DIR__, "..", "src", "pgocs.jl")); include(joinpath(@__DIR__, "..", "src", "ocs_cad.jl")); include(joinpath(@__DIR__, "..", "src", "qpuqec.jl")); using .QPUQEC
const PRA = joinpath(@__DIR__, "..", "results", "pramatra"); mkpath(PRA)
wilson(k, n; z = 1.96) = (p = k / n; c = (p + z^2 / 2n) / (1 + z^2 / n); h = z * sqrt(p * (1 - p) / n + z^2 / 4n^2) / (1 + z^2 / n); (max(c - h, 0.0), c + h))
function main(N)
    io = IOBuffer(); say(x) = (println(x); println(io, x); flush(stdout)); S = [surface(d) for d in (3, 5, 7)]; J = Any[]
    for (title, pts) in (("photon loss, no sign errors", [(e, 0.0) for e in (0.01, 0.02, 0.025, 0.03, 0.035, 0.04, 0.045, 0.05)]),
                         ("sign errors per merge, 1 % loss", [(0.01, g) for g in (2e-5, 5e-5, 1e-4, 2e-4, 3e-4, 5e-4, 1e-3)]))
        say("== $title: failure of a block of d rounds (95 % interval), d = 3 | 5 | 7")
        for (e, g) in pts
            r = [(f = logical_failure_noisy(c, e, g; N, k = 10, m = 4); (f, wilson(round(Int, f * N), N))) for c in S]; lo = [x[2][1] for x in r]; hi = [x[2][2] for x in r]
            order = hi[2] < lo[1] && hi[3] < lo[2] ? "larger d better" : lo[2] > hi[1] && lo[3] > hi[2] ? "larger d worse" : "not resolved"
            say(@sprintf("   loss %.3f merge %.0e: ", e, g) * join([@sprintf("%.4f [%.4f, %.4f]", x[1], x[2]...) for x in r], " | ") * "  " * order)
            push!(J, OCSCAD.obj("loss" => e, "merge" => g, "fail" => [x[1] for x in r], "lo" => lo, "hi" => hi, "order" => order))
        end
    end
    say("Model: independent erasures and sign errors per node, one kind of error, an erased node is a random sign; leaves k = 10, m = 4. Not in it: failures of making the photon states, correlated errors, loss while waiting.")
    write(joinpath(PRA, "qec.txt"), String(take!(io))); write(joinpath(PRA, "qec.json"), OCSCAD.json_string(J))
end
main(isempty(ARGS) ? 10_000 : parse(Int, ARGS[1]))
