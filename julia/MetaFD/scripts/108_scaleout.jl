# Scale-out: 4x4 chips (16 lanes each) joined by optical links (direct fibre vs heralded PG-OCS Bell pairs vs 2-to-1 distilled Bell pairs).
# Surface codes vs Steane vs Bivariate Bicycle ([[72,12,6]], [[90,8,10]], [[108,8,10]], [[144,12,12]]) vs Lifted Fano ([[42,6,6]], [[98,6,<=12]]) vs PG(2,4).
# Uses the fixed O(1)-memory bitvector BP+OSD-CS decoder (osd=2; [[144,12,12]] now runs in milliseconds instead of OOM!) and Kernighan-Lin min-cut chip partitioning.
#   julia -t 4 --project=. scripts/108_scaleout.jl [blocks]      -> results/pramatra/scaleout.txt, scaleout.json
using Printf, Random
include(joinpath(@__DIR__, "..", "src", "pgocs.jl")); include(joinpath(@__DIR__, "..", "src", "ocs_cad.jl")); include(joinpath(@__DIR__, "..", "src", "qpuqec.jl")); using .QPUQEC
const PRA = joinpath(@__DIR__, "..", "results", "pramatra"); mkpath(PRA)
wilson(k, n; z = 1.96) = (p = k / n; c = (p + z^2 / 2n) / (1 + z^2 / n); h = z * sqrt(p * (1 - p) / n + z^2 / 4n^2) / (1 + z^2 / n); (max(c - h, 0.0), c + h))
fmt(f, N) = (w = wilson(round(Int, f * N), N); @sprintf("%.4f [%.4f, %.4f]", f, w...))
lanes(c) = length(c) + size(c.HX, 1) + size(c.HZ, 1)
function main(N)
    io = IOBuffer(); say(x) = (println(x); println(io, x); flush(stdout)); J = Dict{String,Any}(); K = 10
    say("== A. share of sign errors that must be flagged (v1, 13 merges/link) vs v2 boosted+emitter (1 merge/link); surface d = 3 | 5 | 7, loss 1 %, OSD-2")
    A = Any[]
    for mg in (0.0025, 0.0078), f in (0.0, 0.5, 0.8, 0.95)
        r1 = [logical_failure_noisy(surface(d), 0.01, mg; N = N ÷ 2, k = K, flag = f, osd = 2) for d in (3, 5, 7)]
        r2 = [logical_failure_noisy(surface(d), 0.01, mg; N = N ÷ 2, k = 5, m = 3, p_succ = 0.75, fusion_photons = 4, merges_per_link = 1, flag = f, osd = 2) for d in (3, 5, 7)]
        say(@sprintf("   merge %.4f flag %.2f | v1: ", mg, f) * join(fmt.(r1, N ÷ 2), " | "))
        say(@sprintf("                       | v2: ") * join(fmt.(r2, N ÷ 2), " | "))
        push!(A, OCSCAD.obj("merge" => mg, "flag" => f, "fail_v1" => r1, "fail_v2" => r2))
    end; J["flag"] = A

    say("== B. seams between 4x4 chips (direct fibre vs heralded PG-OCS vs 2-to-1 distilled); surface d = 3 | 5 | 7, loss 1 %, merge 1e-4, OSD-2")
    B = Any[]
    for (mode, sl, ss) in ((:direct, 0.0, 0.0), (:direct, 0.054, 0.0028), (:direct, 0.10, 0.0028), (:heralded, 0.054, 0.0028), (:distilled, 0.054, 0.0028), (:distilled, 0.37, 0.0028))
        r = [(c = surface(d); logical_failure_noisy(c, 0.01, 1e-4; N = N ÷ 2, k = K, part = chip_partition_mincut(c), seam_loss = sl, seam_sign = ss, seam_mode = mode, osd = 2)) for d in (3, 5, 7)]
        say(@sprintf("   %-9s seam_loss %.3f seam_sign %.4f: ", mode, sl, ss) * join(fmt.(r, N ÷ 2), " | "))
        push!(B, OCSCAD.obj("mode" => string(mode), "seam_loss" => sl, "seam_sign" => ss, "fail" => r))
    end; J["seam"] = B

    say("== C. codes across 4x4 chips (16 lanes/chip), loss 1 %, merge 1e-4 (on-chip), seams 5.4 % loss & 0.28 % sign (arXiv 2404.17570); T = d rounds, bitvector BP+OSD-2")
    say("   code                     n   k   d  lanes chips  seam(BFS->MC)  one-chip     direct-seam  heralded-OCS distilled-OCS  lanes/k")
    C = Any[]
    codes = [
        ("Steane [[7,1,3]]", steane()),
        ("surface d=5", surface(5)),
        ("surface d=7", surface(7)),
        ("surface d=9", surface(9)),
        ("PG(2,4) [[22,2,6]]", projective(4)),
        ("Fano [[42,6,6]]", fano_bicycle(21, (8, 17), (16, 6); d = 6)),
        ("Fano [[98,6,<=12]]", fano_search(49; count = 40)),
        ("bicycle [[72,12,6]]", bicycle(6, 6, 6)),
        ("bicycle [[90,8,10]]", bicycle_90()),
        ("bicycle [[108,8,10]]", bicycle_108()),
        ("bicycle [[144,12,12]]", bicycle(12, 6, 12)),
    ]
    for (nm, c) in codes
        p0 = chip_partition(c); s0 = seam_links(c, p0); sh0 = (sum(s0.data) + sum(s0.xcheck)) / (sum(c.HZ) + sum(c.HX))
        p1 = chip_partition_mincut(c); s1 = seam_links(c, p1); sh1 = (sum(s1.data) + sum(s1.xcheck)) / (sum(c.HZ) + sum(c.HX))
        d = max(c.d, 2); n0 = length(c) > 100 ? max(N ÷ 4, 400) : N ÷ 2; k = k_logical(c)
        f_one  = logical_failure_noisy(c, 0.01, 1e-4; N = n0, k = K, T = d, osd = 2)
        f_dir  = logical_failure_noisy(c, 0.01, 1e-4; N = n0, k = K, T = d, part = p1, seam_loss = 0.054, seam_sign = 0.0028, seam_mode = :direct, osd = 2)
        f_her  = logical_failure_noisy(c, 0.01, 1e-4; N = n0, k = K, T = d, part = p1, seam_loss = 0.054, seam_sign = 0.0028, seam_mode = :heralded, osd = 2)
        f_dist = logical_failure_noisy(c, 0.01, 1e-4; N = n0, k = K, T = d, part = p1, seam_loss = 0.054, seam_sign = 0.0028, seam_mode = :distilled, osd = 2)
        say(@sprintf("   %-22s %3d %3d %3d %5d %4d   %2.0f%% -> %2.0f%%     %-12s %-12s %-12s %-12s   %5.1f",
            nm, length(c), k, c.d, lanes(c), maximum(p1), 100sh0, 100sh1, @sprintf("%.4f", f_one), @sprintf("%.4f", f_dir), @sprintf("%.4f", f_her), @sprintf("%.4f", f_dist), lanes(c) / k))
        push!(C, OCSCAD.obj("code" => nm, "n" => length(c), "k" => k, "d" => c.d, "lanes" => lanes(c), "chips" => maximum(p1),
            "share_bfs" => sh0, "share" => sh1, "fail_one" => f_one, "fail_direct" => f_dir, "fail_heralded" => f_her, "fail_distilled" => f_dist, "N" => n0))
    end; J["codes"] = C

    say("== D. v2 Boosted 75% PNR Fusion + Deterministic Emitter (k=5, m=3, merges=1) at V=0.995 (merge=0.0025), loss 1 %: Heralded PG-OCS vs 2-to-1 Distilled (note: distillation is local-gate-limited at V=0.995!)")
    D = Any[]
    for (nm, c) in [("surface d=5", surface(5)), ("surface d=7", surface(7)), ("surface d=9", surface(9)),
                    ("Fano [[42,6,6]]", fano_bicycle(21, (8, 17), (16, 6); d = 6)),
                    ("bicycle [[72,12,6]]", bicycle(6, 6, 6)), ("bicycle [[144,12,12]]", bicycle(12, 6, 12))]
        p1 = chip_partition_mincut(c); d = max(c.d, 2); n0 = length(c) > 100 ? max(N ÷ 4, 400) : N ÷ 2; k = k_logical(c)
        f_her = logical_failure_noisy(c, 0.01, 0.0025; N = n0, k = 5, m = 3, p_succ = 0.75, fusion_photons = 4, merges_per_link = 1,
                                      T = d, part = p1, seam_loss = 0.054, seam_sign = 0.0028, seam_mode = :heralded, osd = 2)
        f_dis = logical_failure_noisy(c, 0.01, 0.0025; N = n0, k = 5, m = 3, p_succ = 0.75, fusion_photons = 4, merges_per_link = 1,
                                      T = d, part = p1, seam_loss = 0.054, seam_sign = 0.0028, seam_mode = :distilled, osd = 2)
        say(@sprintf("   %-22s (chips=%2d, V=0.995): heralded=%s (%.2e/lr) | distilled=%s (%.2e/lr)",
            nm, maximum(p1), fmt(f_her, n0), f_her / (k * d), fmt(f_dis, n0), f_dis / (k * d)))
        push!(D, OCSCAD.obj("code" => nm, "n" => length(c), "k" => k, "d" => c.d, "chips" => maximum(p1),
            "fail_v2_heralded" => f_her, "fail_v2_distilled" => f_dis, "N" => n0))
    end; J["v2_today_vis"] = D

    write(joinpath(PRA, "scaleout.txt"), String(take!(io))); write(joinpath(PRA, "scaleout.json"), OCSCAD.json_string(J))
    println("Wrote results/pramatra/scaleout.{txt,json}")
end
main(isempty(ARGS) ? 2000 : parse(Int, ARGS[1]))
