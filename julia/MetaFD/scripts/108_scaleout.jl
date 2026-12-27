# Scale-out: 4x4 chips (16 lanes each) joined by fibre into one code. Surface codes against algebraic codes (bivariate bicycle, lifted Fano plane, projective plane), with guarded leaves, photon loss, unseen sign errors,
# the extra loss and sign error of links between chips, and the share of sign errors that the machine flags. BP+OSD decoder, 95 % Wilson intervals.
#   julia -t 8 --project=. scripts/108_scaleout.jl [blocks]      -> results/pramatra/scaleout.txt, scaleout.json
using Printf, Random
include(joinpath(@__DIR__, "..", "src", "pgocs.jl")); include(joinpath(@__DIR__, "..", "src", "ocs_cad.jl")); include(joinpath(@__DIR__, "..", "src", "qpuqec.jl")); using .QPUQEC
const PRA = joinpath(@__DIR__, "..", "results", "pramatra"); mkpath(PRA)
wilson(k, n; z = 1.96) = (p = k / n; c = (p + z^2 / 2n) / (1 + z^2 / n); h = z * sqrt(p * (1 - p) / n + z^2 / 4n^2) / (1 + z^2 / n); (max(c - h, 0.0), c + h))
fmt(f, N) = (w = wilson(round(Int, f * N), N); @sprintf("%.4f [%.4f, %.4f]", f, w...))
lanes(c) = length(c) + size(c.HX, 1) + size(c.HZ, 1)
function main(N)
    io = IOBuffer(); say(x) = (println(x); println(io, x); flush(stdout)); J = Dict{String,Any}(); K = 10
    say("== A. share of sign errors that must be flagged (they become erasures); surface codes d = 3 | 5 | 7, loss 1 %, one chip"); A = Any[]
    for mg in (0.0025, 0.0078), f in (0.0, 0.5, 0.8, 0.9, 0.95, 0.98)
        r = [logical_failure_noisy(surface(d), 0.01, mg; N, k = K, flag = f) for d in (3, 5, 7)]; say(@sprintf("   merge %.4f flagged %.2f: ", mg, f) * join(fmt.(r, N), " | ")); push!(A, OCSCAD.obj("merge" => mg, "flag" => f, "fail" => r))
    end; J["flag"] = A
    say("== B. seams between 4x4 chips; surface codes d = 3 | 5 | 7, loss 1 %, merge 1e-4 on the chip"); B = Any[]
    for (sl, ss) in ((0.0, 0.0), (0.054, 0.0), (0.054, 0.0028), (0.10, 0.0028), (0.054, 0.01))
        r = [(c = surface(d); logical_failure_noisy(c, 0.01, 1e-4; N, k = K, part = chip_partition(c), seam_loss = sl, seam_sign = ss)) for d in (3, 5, 7)]
        say(@sprintf("   seam loss %.3f, seam sign %.4f: ", sl, ss) * join(fmt.(r, N), " | ")); push!(B, OCSCAD.obj("seam_loss" => sl, "seam_sign" => ss, "fail" => r))
    end; J["seam"] = B
    say("== C. codes across 4x4 chips, loss 1 %, merge 1e-4, seams 5.4 % loss and 0.0028 sign (chip-to-chip fidelity 99.72 %, arXiv 2404.17570); T = d rounds")
    say("   code                     n   k   d  lanes chips  seam share   block failure (95 %)        per logical qubit and round   lanes per logical"); C = Any[]
    codes = [("surface d=5", surface(5)), ("surface d=7", surface(7)), ("surface d=9", surface(9)), ("bicycle [[72,12,6]]", bicycle(6, 6, 6)), ("bicycle [[144,12,12]]", bicycle(12, 6, 12)),
             ("PG(2,4) [[22,2,6]]", projective(4)), ("PG(2,8) [[74,?,10]]", projective(8)), ("lifted Fano N=49", fano_search(49; count = 40))]
    for (nm, c) in codes, seam in (false, true)
        p = chip_partition(c); s = seam_links(c, p); d = max(c.d, 2); n0 = c isa Code && length(c) > 100 ? N ÷ 4 : N
        f = logical_failure_noisy(c, 0.01, 1e-4; N = n0, k = K, T = d, part = seam ? p : nothing, seam_loss = seam ? 0.054 : 0.0, seam_sign = seam ? 0.0028 : 0.0); k = k_logical(c); sh = (sum(s.data) + sum(s.xcheck)) / (sum(c.HZ) + sum(c.HX))
        say(@sprintf("   %-22s %4d %3d %3d %5d %4d   %s %4.2f   %-28s %.2e   %6.1f", nm, length(c), k, c.d, lanes(c), maximum(p), seam ? "seams" : "one  ", sh, fmt(f, n0), f / (k * d), lanes(c) / k))
        write(joinpath(PRA, "scaleout.txt"), String(copy(io.data[1:io.size])))      # saved after every row: a large code can run out of memory
        push!(C, OCSCAD.obj("code" => nm, "n" => length(c), "k" => k, "d" => c.d, "lanes" => lanes(c), "chips" => maximum(p), "seams" => seam, "share" => sh, "fail" => f, "N" => n0))
    end; J["codes"] = C
    say("Model: independent erasures and sign errors per node, one kind of error, an erased node is a random sign, leaves k = 10, m = 4; chips filled along the Tanner graph. Not in it: making the photon states, correlated errors, loss while waiting.")
    write(joinpath(PRA, "scaleout.txt"), String(take!(io))); write(joinpath(PRA, "scaleout.json"), OCSCAD.json_string(J))
end
main(isempty(ARGS) ? 4000 : parse(Int, ARGS[1]))
