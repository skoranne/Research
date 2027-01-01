#!/usr/bin/env julia
# Script 129: "LEGO" scale-out of PRAMATRA — identical 16-lane modules tiled over the translation group of BB / lifted-Fano / GB codes,
# fixed (patch-panel) inter-module wiring, OCS seam model, BP+OSD threshold maps with Wilson 95 % intervals, and a Shor viability table.
#
# Run:  julia -t auto --project=. scripts/129_lego_scaleout.jl [section] [N]
#   section = tiling | maps | shor | all (default all); N = BP+OSD blocks per map point (default 2000).
# Writes results/pramatra/lego_<section>.txt and lego_scaleout.toml. Everything here is simulation.
using Printf, Random, TOML
include(joinpath(@__DIR__, "..", "src", "qpulego.jl")); using .QPULEGO; const QE = QPUQEC
const OUT = joinpath(@__DIR__, "..", "results", "pramatra"); mkpath(OUT)
sec = get(ARGS, 1, "all"); NB = parse(Int, get(ARGS, 2, "2000"))
out = Ref{IO}(stdout); say(a...) = (s = string(a...); println(s); out[] === stdout || println(out[], s); flush(out[]))
JS = isfile(joinpath(OUT, "lego_scaleout.toml")) ? TOML.parsefile(joinpath(OUT, "lego_scaleout.toml")) : Dict{String,Any}()

"Random GB code on Z_N with weight-3 polynomials {0,a1,a2}, {0,b1,b2}: the k > 0 one with the largest distance bound."
function gb_search(N; count = 300, seed = 1, tries = 20)
    rng = Xoshiro(seed); best = nothing; bd = 0
    for _ in 1:count
        a = (0, rand(rng, 1:N-1), rand(rng, 1:N-1)); b = (0, rand(rng, 1:N-1), rand(rng, 1:N-1)); length(unique(a)) == 3 && length(unique(b)) == 3 || continue
        c = gb_code(N, a, b); QE.k_logical(c) > 0 || continue; d = QE.distance_bound(c; tries); d > bd && (bd = d; best = c)
    end
    best === nothing ? nothing : QE.Code(best.name, best.HX, best.HZ, QE.distance_bound(best; tries = 10tries))
end

CODES() = [("BB [[72,12,6]]", QE.bicycle(6, 6, 6), Group(6, 6)), ("BB [[144,12,12]]", QE.bicycle(12, 6, 12), Group(12, 6))]
function growth_codes()
    L = Any[]; for (P, q) in ((7, 2), (31, 5), (91, 9))
        N = 4P; c = N % 7 == 0 ? QE.fano_search(N; count = 30, tries = 10) : gb_search(N; count = 400, tries = 10)
        c === nothing || push!(L, ("PG(2,$q) lift N=$N", c, Group(N, 1), P, q))
    end; L
end

if sec in ("tiling", "all")
    out[] = open(joinpath(OUT, "lego_tiling.txt"), "w")
    say("# LEGO tiling: modules = translates T + k of one 16-lane prototile (4 node types x 4 coset representatives), k in a subgroup K of index 4")
    say("# cut = share of Tanner bonds between modules; BFS / mincut = today's chip_partition / chip_partition_mincut with 16-lane chips (NOT identical modules)")
    say(@sprintf("%-26s %5s %3s %3s | %7s %6s %7s %6s | %4s %5s %6s | %s", "code", "n", "k", "d", "modules", "cut", "BFS", "mincut", "same", "ports", "fib/m", "fixed translations (delta => bonds per module)"))
    rows = Any[]
    for (name, c, G, P, q) in vcat([(a..., 0, 0) for a in CODES()], growth_codes())
        T = lego_tiling(c, G; restarts = 12); p = lego_partition(T); w = wiring(c, T); id = modules_identical(c, T)
        b = cut_share(c, QE.chip_partition(c)); mc = cut_share(c, QE.chip_partition_mincut(c; sweeps = 10, restarts = 2))
        say(@sprintf("%-26s %5d %3d %3d | %7d %5.1f%% %6.1f%% %5.1f%% | %4s %5d %6d | %s", name, length(c), QE.k_logical(c), c.d, length(T.K), 100cut_share(c, p), 100b, 100mc, id ? "yes" : "NO", w.ports, w.fibres, join(sort(["$k=>$v" for (k, v) in w.translations]), " ")))
        push!(rows, Dict("code" => name, "n" => length(c), "k" => QE.k_logical(c), "d" => c.d, "modules" => length(T.K), "cut" => cut_share(c, p), "bfs" => b, "mincut" => mc, "identical" => id, "ports" => w.ports, "fibres" => w.fibres, "translations" => Dict(string(k) => v for (k, v) in w.translations), "pg_points" => P, "q" => q))
    end
    say("# Singer/PG growth path: module count = |K| = q^2+q+1 points (7 -> 31 -> 91) when |G| = 4(q^2+q+1); the code on Z_{4P} is a lifted Fano (7 | N) or random GB code; d = distance upper bound by random information sets")
    JS["tiling"] = rows; close(out[]); out[] = stdout
end

if sec in ("maps", "all")
    out[] = open(joinpath(OUT, "lego_maps.txt"), "w")
    say("# BP+OSD-2 threshold maps, N = $NB blocks of T = d rounds per point, one CSS sector; failure p with Wilson 95 % interval; per logical = p/k")
    say("# on-chip: photon loss eps, sign error per merge (1-V)/2; seam = OCS/patch link of ocs_link(): facets 2 x 0.51 dB + stages x 0.025 dB (+ extra dB), heralded Bell pair with fibre storage 1e-5/ns")
    say("# seam_sign = 1 - F_seam (chip-to-chip Bell fidelity; 0.9972 measured target in this repo, 0.9999 hypothetical)")
    T72 = lego_tiling(QE.bicycle(6, 6, 6), Group(6, 6)); T144 = lego_tiling(QE.bicycle(12, 6, 12), Group(12, 6)); F28 = QE.fano_search(28; count = 30, tries = 10); TF = lego_tiling(F28, Group(28, 1))
    cs = [("BB72 LEGO", QE.bicycle(6, 6, 6), lego_partition(T72)), ("BB144 LEGO", QE.bicycle(12, 6, 12), lego_partition(T144)), ("Fano28 LEGO", F28, lego_partition(TF)),
          ("surface d=5", QE.surface(5), QE.chip_partition(QE.surface(5))), ("surface d=7", QE.surface(7), QE.chip_partition(QE.surface(7)))]
    say(@sprintf("%-12s %4s %3s %6s | %-9s %6s %7s %6s %6s | %8s [%8s,%8s] %9s", "code", "lanes", "k", "lane/k", "mode", "eps", "V", "F_seam", "dB", "p_block", "lo", "hi", "p/k"))
    pts = Any[]
    for (name, c, part) in cs, mode in (:direct, :heralded), eps in (0.01, 0.065), V in (0.995, 0.999, 0.9995, 0.9999), F in (0.9972, 0.9999), extra in (0.0, 1.0, 3.0)
        eps == 0.065 && (V != 0.9999 || F != 0.9999) && continue                      # today's loss: only the most optimistic sign point
        o = ocs_link(; fidelity = F, connector_dB = extra); k = QE.k_logical(c); Nn = occursin("144", name) ? max(NB ÷ 4, 200) : NB
        f = QE.logical_failure_noisy(c, eps, (1 - V) / 2; N = Nn, part, seam_loss = o.loss, seam_sign = o.sign, seam_mode = mode, seam_storage = o.storage, osd = 2)
        p, lo, hi = wilson(round(Int, f * Nn), Nn)
        say(@sprintf("%-12s %4d %3d %6.1f | %-9s %6.3f %7.4f %6.4f %6.2f | %8.4f [%8.4f,%8.4f] %9.2e", name, lanes(c), k, lanes(c) / k, mode, eps, V, F, o.dB, p, lo, hi, p / k))
        push!(pts, Dict("code" => name, "lanes" => lanes(c), "k" => k, "mode" => string(mode), "eps" => eps, "V" => V, "F" => F, "dB" => o.dB, "N" => Nn, "p" => p, "lo" => lo, "hi" => hi))
    end
    JS["maps"] = pts; close(out[]); out[] = stdout
end

if sec in ("shor", "all")
    out[] = open(joinpath(OUT, "lego_shor.txt"), "w")
    say("# LEGO table for Shor: BB [[144,12,12]] blocks on 18 identical 16-lane modules each (index-4 tiling of Z12 x Z6), fixed wiring")
    say("# Logical qubits Q and Toffolis from results/pramatra/shor_pg_flow_asic.txt (script 127). Assumptions: 2x blocks for routing + magic-state factories,")
    say("# code cycles = 10 x Toffolis, success budget 10 % -> needed p_L per block per cycle = 0.1 / (blocks x cycles). Simulated p_L: best measured point of lego_maps")
    rsa = [("RSA-16", 51, 1.24e3), ("RSA-64", 196, 7.94e4), ("RSA-128", 389, 6.36e5), ("RSA-256", 775, 5.10e6), ("RSA-512", 1548, 4.09e7), ("RSA-1024", 3095, 3.27e8), ("RSA-2048", 6192, 2.62e9)]
    maps = get(JS, "maps", Any[]); best(f) = (r = filter(f, maps); isempty(r) ? nothing : r[argmin([x["hi"] for x in r])])
    say("# best measured BB144 points (upper 95 % bound used, a zero-failure point is only bounded by ~3/N):")
    sel = Any[]
    for (lab, f) in (("today: eps=0.065", x -> x["code"] == "BB144 LEGO" && x["eps"] == 0.065), ("eps=0.01 V=0.999 F=0.9972", x -> x["code"] == "BB144 LEGO" && x["eps"] == 0.01 && x["V"] == 0.999 && x["F"] == 0.9972),
                     ("eps=0.01 V=0.9999 F=0.9972", x -> x["code"] == "BB144 LEGO" && x["eps"] == 0.01 && x["V"] == 0.9999 && x["F"] == 0.9972), ("eps=0.01 V=0.9999 F=0.9999", x -> x["code"] == "BB144 LEGO" && x["eps"] == 0.01 && x["V"] == 0.9999 && x["F"] == 0.9999))
        b = best(f); b === nothing && continue; push!(sel, (lab, b["hi"])); say(@sprintf("  %-28s mode=%-9s dB=%.2f  p=%.4f [%.4f, %.4f] (N=%d)", lab, b["mode"], b["dB"], b["p"], b["lo"], b["hi"], b["N"]))
    end
    say(@sprintf("\n%-9s %5s %7s %8s %8s %9s %10s | %s", "target", "Q", "blocks", "modules", "lanes", "fibres", "need p_L", join([l for (l, _) in sel], " | ")))
    rows = Any[]
    for (t, Q, tof) in rsa
        bl = 2cld(Q, 12); mods = 18bl; need = 0.1 / (bl * 10tof)
        v = [h <= need ? "ok" : @sprintf("x%.0e", h / need) for (_, h) in sel]
        say(@sprintf("%-9s %5d %7d %8d %8d %9d %10.1e | %s", t, Q, bl, mods, 288bl, 48mods ÷ 2, need, join(v, " | ")))
        push!(rows, Dict("target" => t, "Q" => Q, "blocks" => bl, "modules" => mods, "lanes" => 288bl, "need" => need))
    end
    say("# xF = measured upper bound exceeds the need by factor F. No row is demonstrated: the required 1e-7..1e-15 per block-cycle lies far below what")
    say("# 1e3-1e4 Monte Carlo blocks can resolve, and every measured point with F_seam = 0.9972 (today's chip-to-chip target) fails at the 1e-2..1e-1 level.")
    say("# Module growth: 18 modules per BB144 block; PG growth 7 -> 31 -> 91 modules per lifted block (lego_tiling.txt); ports per module = distinct translations.")
    JS["shor"] = rows; close(out[]); out[] = stdout
end
open(joinpath(OUT, "lego_scaleout.toml"), "w") do io; TOML.print(io, JS); end
